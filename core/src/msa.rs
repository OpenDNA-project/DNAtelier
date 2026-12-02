//! Multiple alignment anchored on a reference: every other sequence is aligned to the reference with the
//! quick aligner (`align.rs`: both strands, any distance, through the origin of a circle), and its pieces
//! are laid out under the reference's bases.
//!
//!   1. A circular sequence is turned to start where the reference starts (aligned once to find where,
//!      then again turned), so its own origin does not cut a piece in two.
//!   2. The pieces are placed best first. Each puts its bases under the reference bases it matches (an
//!      inverted piece as its reverse complement); its own insertions go between reference columns.
//!      A piece whose reference stretch is already taken is a duplicate; one whose bases are already
//!      placed is another place of a repeat and is not used.
//!   3. Placed pieces in the order of the reference are "in place"; the others are "moved" (or "inverted").
//!   4. Bases no piece placed (an insert, the copy of a duplicate) go between columns right after the base
//!      before them in the sequence: nothing of a sequence is left out of its row.
//!   5. Insertions of several rows between the same two reference bases are aligned with each other.
//!
//! Every column of every row keeps the position (in the sequence as given) of its base, and the block it
//! belongs to, so a click on a moved or inverted block still lands on the right base.

use crate::align::{align, Hit};
use crate::primers::{clean, revcomp};

/// Pieces asked of the quick aligner per sequence (a patchwork plasmid has a handful).
const MAX_HITS: usize = 1000;
/// Insertions longer than this (cells of the table) are put side by side instead of aligned with each other.
const MAX_SLOT_CELLS: usize = 50_000_000;
/// A stretch matched twice that is shorter than this is not called a duplicate (pieces meeting by a chance match).
const MIN_COPY: usize = 12;
/// Scores of the alignment of insertions with each other (linear gaps).
const MATCH: f32 = 2.0;
const MISMATCH: f32 = -1.0;
const GAP: f32 = -3.0;

/// One stretch of a row. `qstart..qend` is in the sequence as given (0-based; qend < qstart: it runs through
/// the origin of a circle). `rstart..rend` is the reference stretch it matches (none for "unmatched").
#[derive(Clone, Debug, PartialEq)]
pub struct Block {
    pub kind: &'static str, // "in place", "moved", "inverted", "duplicate", "unmatched"
    pub qstart: usize,
    pub qend: usize,
    pub rstart: Option<usize>,
    pub rend: Option<usize>,
    pub forward: bool,
    pub identity: f32,
}

/// The alignment: rows (with '-' for gaps), per column the position of the row's base in its sequence (-1 for
/// a gap) and the block it belongs to (-1: none, the reference row), the blocks and notes of each row.
pub struct Msa {
    pub rows: Vec<Vec<u8>>,
    pub positions: Vec<Vec<i32>>,
    pub block_of: Vec<Vec<i32>>,
    pub blocks: Vec<Vec<Block>>,
    pub notes: Vec<Vec<String>>,
}

type Cell = (u8, i32, i32); // base, position in the sequence as given, block

/// One sequence laid out on the reference: a base under each reference base, and the bases between
/// reference bases (`slots[s]`: before reference base s; slot n is after the last).
struct Row {
    at: Vec<Option<Cell>>,
    slots: Vec<Vec<Cell>>,
    blocks: Vec<Block>,
    notes: Vec<String>,
}

enum Col {
    Pair(usize, usize, u8), // reference position, position in the strand aligned, its base
    Del(usize),             // reference position the sequence lacks
    Ins(usize, usize, u8),  // slot, position in the strand, base
}

/// The columns of `hit`, walked along the reference (`strand`: the sequence, or its reverse complement for an
/// inverted hit). Reference positions past `n` (a hit through the origin) are brought back round the circle.
fn columns(hit: &Hit, strand: &[u8], n: usize) -> Vec<Col> {
    let slot = |t: usize| if t > n { t - n } else { t };
    let mut q = if hit.forward { hit.qstart } else { strand.len() - hit.qend };
    let (mut ins, mut del, mut out) = (0, 0, Vec::new());
    for t in hit.start..=hit.end {
        while ins < hit.insertions.len() && hit.insertions[ins].0 == t {
            for _ in 0..hit.insertions[ins].1 {
                out.push(Col::Ins(slot(t), q, strand[q]));
                q += 1;
            }
            ins += 1;
        }
        if t == hit.end {
            break;
        }
        while del < hit.deletions.len() && hit.deletions[del].1 <= t {
            del += 1;
        }
        if del < hit.deletions.len() && hit.deletions[del].0 <= t {
            out.push(Col::Del(t % n));
        } else {
            out.push(Col::Pair(t % n, q, strand[q]));
            q += 1;
        }
    }
    out
}

/// The heaviest chain of blocks (in sequence order) whose reference starts go up: those are in place.
fn in_order(chain: &[(usize, usize)]) -> Vec<bool> {
    // (reference start, weight) per block, in sequence order; O(k²), k is a handful of pieces.
    let k = chain.len();
    let (mut best, mut from) = (vec![0usize; k], vec![usize::MAX; k]);
    for i in 0..k {
        best[i] = chain[i].1;
        for j in 0..i {
            if chain[j].0 < chain[i].0 && best[j] + chain[i].1 > best[i] {
                best[i] = best[j] + chain[i].1;
                from[i] = j;
            }
        }
    }
    let mut keep = vec![false; k];
    let mut i = (0..k).max_by_key(|&i| best[i]);
    while let Some(j) = i {
        keep[j] = true;
        i = (from[j] != usize::MAX).then(|| from[j]);
    }
    keep
}

/// `query` laid out on `reference`.
fn place(reference: &[u8], circular: bool, query: &[u8], q_circular: bool) -> Row {
    let (n, m) = (reference.len(), query.len());
    let mut row = Row { at: vec![None; n], slots: vec![Vec::new(); n + 1], blocks: Vec::new(), notes: Vec::new() };
    let (mut hits, mut notes) = align(reference, query, circular, MAX_HITS, 0.0, 0);
    let mut rot = 0;
    if let Some(h) = hits.iter().max_by_key(|h| h.qend - h.qstart).filter(|_| q_circular && m > 0) {
        // The base that lines up with the reference's first base comes first (inverted: comes last).
        rot = if h.forward { (h.qstart as i64 - h.start as i64).rem_euclid(m as i64) as usize } else { (h.qend + h.start) % m };
    }
    let mut seq = query.to_vec();
    if rot != 0 {
        seq.rotate_left(rot);
        (hits, notes) = align(reference, &seq, circular, MAX_HITS, 0.0, 0);
        row.notes.push(format!("circular: read from its base {}, the one that lines up with the reference's start", rot + 1));
    }
    row.notes.extend(notes);
    if hits.is_empty() {
        row.notes.push("matches nothing in the reference: shown as gaps".into());
        return row;
    }
    let orig = |q: usize| ((q + rot) % m) as i32;
    let strands = [seq.clone(), revcomp(&seq)];
    let mut owned = vec![false; n];
    // Per base of `seq`: the slot for unplaced bases right after it / right before it (None: not placed yet),
    // and the duplicate block it belongs to (-1: none).
    let (mut next_slot, mut prev_slot, mut dup) = (vec![None; m], vec![None; m], vec![-1i32; m]);
    let mut placed = Vec::new(); // (block, query start, weight)
    for h in &hits {
        let fwd = h.forward;
        let cols = columns(h, &strands[!fwd as usize], n);
        let qo = |p: usize| if fwd { p } else { m - 1 - p };
        let (mut q_all, mut q_free, mut t_all, mut t_free) = (0, 0, 0, 0);
        for c in &cols {
            if let Col::Pair(_, p, _) | Col::Ins(_, p, _) = *c {
                q_all += 1;
                q_free += (next_slot[qo(p)].is_none() && dup[qo(p)] < 0) as usize;
            }
            if let Col::Pair(t, ..) | Col::Del(t) = *c {
                t_all += 1;
                t_free += !owned[t] as usize;
            }
        }
        if q_free * 2 < q_all {
            continue; // another place of the reference for bases placed already: a repeat
        }
        let id = row.blocks.len() as i32;
        row.blocks.push(Block { kind: "in place", qstart: h.qstart, qend: h.qend, rstart: Some(h.start % n), rend: Some((h.end - 1) % n + 1), forward: fwd, identity: h.identity });
        if t_free * 2 < t_all {
            row.blocks[id as usize].kind = "duplicate";
            for c in &cols {
                if let Col::Pair(_, p, _) | Col::Ins(_, p, _) = *c {
                    if next_slot[qo(p)].is_none() && dup[qo(p)] < 0 {
                        dup[qo(p)] = id;
                    }
                }
            }
            continue;
        }
        placed.push((id as usize, h.qstart, h.qend - h.qstart));
        let mut copy: Option<usize> = None; // the duplicate block of the bases whose reference base another piece took
        for c in &cols {
            match *c {
                Col::Pair(t, p, base) if next_slot[qo(p)].is_none() => {
                    let q = qo(p);
                    if owned[t] {
                        // A second copy of that reference stretch: placed with the unplaced bases, after the base before it.
                        let d = *copy.get_or_insert_with(|| {
                            row.blocks.push(Block { kind: "duplicate", qstart: q, qend: q + 1, rstart: Some(t), rend: Some(t + 1), forward: true, identity: h.identity });
                            row.blocks.len() - 1
                        });
                        let b = &mut row.blocks[d];
                        (b.qstart, b.qend) = (b.qstart.min(q), b.qend.max(q + 1));
                        (b.rstart, b.rend) = (b.rstart.min(Some(t)), b.rend.max(Some(t + 1)));
                        dup[q] = d as i32;
                    } else {
                        owned[t] = true;
                        row.at[t] = Some((base, orig(q), id));
                        (next_slot[q], prev_slot[q]) = if fwd { (Some(t + 1), Some(t)) } else { (Some(t), Some(t + 1)) };
                        dup[q] = -1;
                    }
                }
                Col::Del(t) => owned[t] = true,
                Col::Ins(s, p, b) if next_slot[qo(p)].is_none() => {
                    let q = qo(p);
                    row.slots[s].push((b, orig(q), id));
                    (next_slot[q], prev_slot[q], dup[q]) = (Some(s), Some(s), -1);
                }
                _ => {} // a base placed by a better piece already
            }
        }
        // A few bases matching at the meeting point of two pieces are a chance match, not a copy: they stay in this
        // piece, beside the other piece's bases.
        if let Some(d) = copy.filter(|&d| row.blocks[d].qend - row.blocks[d].qstart < MIN_COPY) {
            row.blocks.pop(); // the copy is the last block pushed
            dup.iter_mut().filter(|x| **x == d as i32).for_each(|x| *x = id);
        }
    }
    placed.sort_by_key(|p| p.1);
    let chain: Vec<(usize, usize)> = placed.iter().map(|&(id, _, w)| (row.blocks[id].rstart.unwrap(), w)).collect();
    for (&(id, ..), keep) in placed.iter().zip(in_order(&chain)) {
        let b = &mut row.blocks[id];
        b.kind = if !b.forward { "inverted" } else if keep { "in place" } else { "moved" };
    }
    // Every base not placed goes between columns, after the base before it in the sequence.
    let mut slot = (0..m).find_map(|q| prev_slot[q]).unwrap_or(0);
    let mut open: Option<i32> = None; // the unmatched block being extended
    for q in 0..m {
        if let Some(s) = next_slot[q] {
            slot = s;
            open = None;
            continue;
        }
        let id = if dup[q] >= 0 {
            open = None;
            dup[q]
        } else {
            *open.get_or_insert_with(|| {
                row.blocks.push(Block { kind: "unmatched", qstart: q, qend: q, rstart: None, rend: None, forward: true, identity: 0.0 });
                row.blocks.len() as i32 - 1
            })
        };
        if row.blocks[id as usize].kind == "unmatched" {
            row.blocks[id as usize].qend = q + 1;
        }
        row.slots[slot].push((seq[q], orig(q), id));
    }
    for b in &mut row.blocks {
        // Back to the sequence as given (it was turned when circular).
        (b.qstart, b.qend) = ((b.qstart + rot) % m, (b.qend + m - 1 + rot) % m + 1);
    }
    row
}

/// Each `rows` string (equal lengths, gaps '-') and `seq` with gaps put in so they line up: Needleman-Wunsch of `seq`
/// against the base counts of each column. Returns, per column of the result, (column of `rows`, base of `seq`).
fn merge(rows: &[Vec<u8>], seq: &[u8]) -> Vec<(Option<usize>, Option<usize>)> {
    let (w, l) = (rows[0].len(), seq.len());
    let profile: Vec<[f32; 4]> = (0..w)
        .map(|c| {
            let mut n = [0f32; 4];
            let mut k = 0f32;
            for r in rows {
                if let Some(i) = b"ACGT".iter().position(|&b| b == r[c]) {
                    n[i] += 1.0;
                }
                k += (r[c] != b'-') as u8 as f32;
            }
            n.map(|x| if k > 0.0 { x / k } else { 0.0 })
        })
        .collect();
    let step = |c: usize, j: usize| match b"ACGT".iter().position(|&b| b == seq[j]) {
        Some(i) => profile[c][i] * MATCH + (1.0 - profile[c][i]) * MISMATCH,
        None => 0.0,
    };
    // trace: 0 diagonal, 1 column of rows against a gap, 2 base of seq against gaps
    let mut trace = vec![0u8; (w + 1) * (l + 1)];
    let mut prev: Vec<f32> = (0..=l).map(|j| j as f32 * GAP).collect();
    for j in 1..=l {
        trace[j] = 2;
    }
    for i in 1..=w {
        let mut cur = vec![i as f32 * GAP; l + 1];
        trace[i * (l + 1)] = 1;
        for j in 1..=l {
            let (d, up, left) = (prev[j - 1] + step(i - 1, j - 1), prev[j] + GAP, cur[j - 1] + GAP);
            (cur[j], trace[i * (l + 1) + j]) = if d >= up && d >= left { (d, 0) } else if up >= left { (up, 1) } else { (left, 2) };
        }
        prev = cur;
    }
    let (mut i, mut j, mut out) = (w, l, Vec::new());
    while i > 0 || j > 0 {
        match trace[i * (l + 1) + j] {
            0 => { out.push((Some(i - 1), Some(j - 1))); i -= 1; j -= 1; }
            1 => { out.push((Some(i - 1), None)); i -= 1; }
            _ => { out.push((None, Some(j - 1))); j -= 1; }
        }
    }
    out.reverse();
    out
}

/// The alignment of `seqs` ((bases, circular) each) anchored on `seqs[reference]`.
pub fn msa(seqs: &[(&[u8], bool)], reference: usize) -> Msa {
    let reference_seq = clean(seqs[reference].0);
    let n = reference_seq.len();
    let rows: Vec<Row> = seqs
        .iter()
        .enumerate()
        .map(|(i, &(s, circ))| {
            if i == reference {
                let at = reference_seq.iter().enumerate().map(|(t, &b)| Some((b, t as i32, -1))).collect();
                Row { at, slots: vec![Vec::new(); n + 1], blocks: Vec::new(), notes: Vec::new() }
            } else {
                place(&reference_seq, seqs[reference].1, &clean(s), circ)
            }
        })
        .collect();
    let mut notes: Vec<Vec<String>> = rows.iter().map(|r| r.notes.clone()).collect();
    let mut out: Vec<Vec<Cell>> = vec![Vec::new(); rows.len()];
    const GAP_CELL: Cell = (b'-', -1, -1);
    for s in 0..=n {
        let members: Vec<usize> = (0..rows.len()).filter(|&r| !rows[r].slots[s].is_empty()).collect();
        if let Some(&first) = members.first() {
            // The insertions of this slot, aligned with each other: grid[k] is member k's row of cells.
            let mut grid: Vec<Vec<Cell>> = vec![rows[first].slots[s].clone()];
            for &r in &members[1..] {
                let cells = &rows[r].slots[s];
                let bases: Vec<u8> = cells.iter().map(|c| c.0).collect();
                let path: Vec<(Option<usize>, Option<usize>)> = if grid[0].len() * bases.len() > MAX_SLOT_CELLS {
                    notes[r].push(format!("its insertion before reference base {} is too long to align with the other rows' there: put beside them", s + 1));
                    (0..grid[0].len()).map(|c| (Some(c), None)).chain((0..bases.len()).map(|j| (None, Some(j)))).collect()
                } else {
                    merge(&grid.iter().map(|g| g.iter().map(|c| c.0).collect()).collect::<Vec<_>>(), &bases)
                };
                grid = grid.iter().map(|g| path.iter().map(|&(c, _)| c.map_or(GAP_CELL, |c| g[c])).collect()).collect();
                grid.push(path.iter().map(|&(_, j)| j.map_or(GAP_CELL, |j| cells[j])).collect());
            }
            let width = grid[0].len();
            let mut members = members.iter().zip(grid).peekable();
            for (r, o) in out.iter_mut().enumerate() {
                match members.next_if(|(&m, _)| m == r) {
                    Some((_, g)) => o.extend(g),
                    None => o.extend(std::iter::repeat(GAP_CELL).take(width)),
                }
            }
        }
        if s < n {
            for (o, row) in out.iter_mut().zip(&rows) {
                o.push(row.at[s].unwrap_or(GAP_CELL));
            }
        }
    }
    Msa {
        rows: out.iter().map(|o| o.iter().map(|c| c.0).collect()).collect(),
        positions: out.iter().map(|o| o.iter().map(|c| c.1).collect()).collect(),
        block_of: out.iter().map(|o| o.iter().map(|c| c.2).collect()).collect(),
        blocks: rows.into_iter().map(|r| r.blocks).collect(),
        notes,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn random_dna(len: usize, mut seed: u64) -> Vec<u8> {
        (0..len)
            .map(|_| {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                b"ACGT"[(seed >> 33) as usize % 4]
            })
            .collect()
    }

    fn cat(parts: &[&[u8]]) -> Vec<u8> {
        parts.concat()
    }

    /// The kinds of a row's blocks with their 1-based sequence and reference ranges, in sequence order.
    fn blocks(a: &Msa, row: usize) -> Vec<(&'static str, usize, usize, Option<usize>)> {
        let mut b: Vec<_> = a.blocks[row].iter().map(|b| (b.kind, b.qstart + 1, b.qend, b.rstart.map(|r| r + 1))).collect();
        b.sort_by_key(|b| b.1);
        b
    }

    #[test]
    fn t07_22_every_kind_of_block_and_every_base_kept_once() {
        let (x, mid, y, foreign) = (random_dna(400, 1), random_dna(100, 2), random_dna(400, 3), random_dna(60, 4));
        let reference = cat(&[&x, &mid, &y]);
        let mut snp = reference.clone();
        snp[200] = if snp[200] == b'A' { b'C' } else { b'A' };
        let cases: Vec<(&str, Vec<u8>, bool)> = vec![
            ("reference", reference.clone(), false),
            ("snp and 5 bp deletion", cat(&[&snp[..600], &snp[605..]]), false),
            ("moved", cat(&[&x, &y, &mid]), false),
            ("inverted", cat(&[&x, &revcomp(&mid), &y]), false),
            ("rotated circle", cat(&[&reference[300..], &reference[..300]]), true),
            ("duplicate", cat(&[&x, &mid, &mid, &y]), false),
            ("insert", cat(&[&x, &foreign, &mid, &y]), false),
            ("same insert", cat(&[&x, &foreign, &mid, &y]), false),
            ("unrelated", random_dna(300, 9), false),
        ];
        let seqs: Vec<(&[u8], bool)> = cases.iter().map(|(_, s, c)| (s.as_slice(), *c)).collect();
        let a = msa(&seqs, 0);
        let width = a.rows[0].len();
        // every row has every base of its sequence exactly once, at the position it says
        for (r, (name, s, _)) in cases.iter().enumerate() {
            assert_eq!(a.rows[r].len(), width);
            let mut seen: Vec<i32> = a.positions[r].iter().copied().filter(|&p| p >= 0).collect();
            seen.sort();
            if *name != "unrelated" {
                assert_eq!(seen, (0..s.len() as i32).collect::<Vec<_>>(), "{name}");
            }
            for (c, &p) in a.positions[r].iter().enumerate() {
                if p >= 0 && a.block_of[r][c] >= 0 && a.blocks[r][a.block_of[r][c] as usize].forward {
                    assert_eq!(a.rows[r][c], s[p as usize], "{name} column {c}");
                }
            }
        }
        // the reference row is the reference, with gaps only where others carry insertions (60 foreign + 100 duplicated)
        assert_eq!(a.rows[0].iter().filter(|&&b| b != b'-').copied().collect::<Vec<_>>(), reference);
        // 60 inserted and 100 duplicated bases, plus the few bases where two pieces of a row meet by a chance match
        assert!((1060..1066).contains(&width), "{width}");
        // block ranges as planted, give or take the 2 bases a chance match can add where two pieces meet
        let near = |row: usize, want: &[(&str, usize, usize, Option<usize>)]| {
            let got = blocks(&a, row);
            let close = |x: usize, y: usize| x.abs_diff(y) <= 2;
            assert!(got.len() == want.len() && got.iter().zip(want).all(|(g, w)| g.0 == w.0 && close(g.1, w.1) && close(g.2, w.2)
                && g.3.zip(w.3).map_or(g.3 == w.3, |(x, y)| close(x, y))), "row {row}: {got:?}");
        };
        near(1, &[("in place", 1, 895, Some(1))]);
        assert_eq!(a.rows[1].iter().filter(|&&b| b == b'-').count(), width - 895);
        near(2, &[("in place", 1, 400, Some(1)), ("in place", 401, 800, Some(501)), ("moved", 801, 900, Some(401))]);
        near(3, &[("in place", 1, 400, Some(1)), ("inverted", 401, 500, Some(401)), ("in place", 501, 900, Some(501))]);
        // the inverted block is shown as its reverse complement, under the reference's own bases
        let col = (0..width).find(|&c| a.positions[3][c] == 450).unwrap();
        assert_eq!(a.rows[3][col], a.rows[0][col]);
        // the circle is read from its base 601 (the reference's first) and matches end to end
        assert_eq!(blocks(&a, 4), vec![("in place", 601, 600, Some(1))]);
        assert!(a.notes[4][0].contains("base 601"));
        assert_eq!((0..width).filter(|&c| a.rows[4][c] == a.rows[0][c] && a.rows[0][c] != b'-').count(), 900);
        near(5, &[("in place", 1, 500, Some(1)), ("duplicate", 401, 500, Some(401)), ("in place", 501, 1000, Some(401))]);
        near(6, &[("in place", 1, 400, Some(1)), ("unmatched", 401, 460, None), ("in place", 461, 960, Some(401))]);
        // the same insert in two rows is aligned with itself: one set of 60 columns, not two
        assert_eq!((0..width).filter(|&c| a.rows[6][c] != b'-' && a.rows[6][c] == a.rows[7][c] && a.rows[0][c] == b'-').count(), 60);
        assert!(a.rows[8].iter().all(|&b| b == b'-') && a.notes[8].iter().any(|n| n.contains("matches nothing")));
    }
}
