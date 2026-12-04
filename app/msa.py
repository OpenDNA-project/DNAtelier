"""Multiple sequence alignment without Qt: the Alignment class the Multiple alignment tab shows, the built-in aligner (Rust `msa`,
core/src/msa.rs) so the view works on a machine with nothing installed, and a reader for the aligned FASTA that MAFFT and Clustal
Omega write.

The built-in aligner anchors every sequence on the reference (the first one): each is aligned to it on both strands at any distance
(through the origin of a circle), and its pieces are laid out under the reference's bases. A row is made of blocks: in place, moved,
inverted, duplicate (a second copy of a reference stretch) or unmatched (no match in the reference). Every column keeps the position
of each row's base, so a click on a moved or inverted block still lands on the right base.
"""
from array import array
from collections import Counter, namedtuple

from dnatelier_core import msa as core_msa
from user_error import UserError

GAP = "-"
MAX_BUILTIN = 200_000   # bp: as much as Quick Align takes as a query; a longer sequence is left to MAFFT / Clustal Omega
BLOCK_KINDS = ("in place", "moved", "inverted", "duplicate", "unmatched")

# A stretch of a row: kind (BLOCK_KINDS), start..end in the sequence (0-based, end exclusive; end < start: through the origin),
# rstart..rend the reference stretch it matches (-1: none), strand (1 / -1) and identity (0..1).
Block = namedtuple("Block", "kind start end rstart rend strand identity")


class Alignment:
    """Aligned rows (equal length, '-' for a gap) with the names they are shown under; row `reference` is what identity is measured
    against, or None for the consensus. From the built-in aligner also, per row: `positions` (per column the 0-based position of its
    base in the sequence, -1 for a gap), `block_of` (per column the index of its block, -1 for none), `blocks` and the `notes`
    (one text per thing a user should know, the row's name first). Rows read from MAFFT / Clustal Omega have none of them."""

    def __init__(self, names, rows, reference=0, positions=None, block_of=None, blocks=None, notes=()):
        if not rows or len(set(map(len, rows))) != 1 or len(names) != len(rows):
            raise ValueError("an alignment needs one name per row and rows of one length")
        self.names, self.rows, self.reference = list(names), [r.upper() for r in rows], reference
        self.positions, self.block_of, self.notes = positions, block_of, list(notes)
        self.blocks = blocks or [[] for _ in rows]
        self.anchor = reference if positions is not None else None   # the row the built-in aligner laid the others on

    def length(self, row):
        """The length of sequence `row` (every base of a sequence is in its row once)."""
        return sum(ch != GAP for ch in self.rows[row])

    def cuts(self):
        """The anchor's positions where some block starts or ends, with 0 and its length, sorted: they cut it into the segments
        the synteny plot colours. Ends closer than 0.5 % of the anchor (at least 10 bp) count as one: where two pieces meet, a chance
        match moves an end by a base or two, which would leave slivers."""
        n = self.length(self.anchor)
        ends = sorted({p % n for row in self.blocks for b in row if b.rstart >= 0 for p in (b.rstart, b.rend)} - {0})
        near, out = max(10, n // 200), [0]
        for e in ends:
            if e - out[-1] >= near and n - e >= near:
                out.append(e)
        return out + [n]

    @property
    def width(self):
        return len(self.rows[0])

    def column(self, c):
        return [r[c] for r in self.rows]

    def consensus(self):
        """The most frequent residue of each column; a gap where gaps are more than half the rows (ties go to the first seen)."""
        out = []
        for c in range(self.width):
            counts = Counter(self.column(c))
            gaps = counts.pop(GAP, 0)
            out.append(GAP if not counts or gaps * 2 > len(self.rows) else counts.most_common(1)[0][0])
        return "".join(out)

    def conservation(self):
        """Per column, the share of the rows that carry its most frequent residue (gaps count against), 0..1."""
        n = len(self.rows)
        return [max((v for k, v in Counter(self.column(c)).items() if k != GAP), default=0) / n for c in range(self.width)]

    def identity(self, row, against=None):
        """Percentage identity of `row` to `against` (a row, the consensus string, or by default the reference / consensus): the
        columns where both hold the same residue, over the columns where either holds a residue (so a gap counts as a difference)."""
        if against is None:
            against = self.rows[self.reference] if self.reference is not None else self.consensus()
        elif isinstance(against, int):
            against = self.rows[against]
        mine = self.rows[row]
        same = sum(a == b != GAP for a, b in zip(mine, against))
        used = sum(a != GAP or b != GAP for a, b in zip(mine, against))
        return 100.0 * same / used if used else 0.0

    def identities(self):
        return [self.identity(i) for i in range(len(self.rows))]

    def position(self, row, col):
        """The 0-based place in sequence `row` of the residue at column `col` (in a gap: of the next residue, so a click lands
        where an insertion would go)."""
        if self.positions is None:
            return sum(ch != GAP for ch in self.rows[row][:col])
        ps = self.positions[row]
        return next((p for p in ps[col:] if p >= 0), max(ps, default=-1) + 1)

    def block(self, row, col):
        """The Block column `col` of `row` belongs to, or None (a gap, the reference, an alignment read from a file)."""
        b = self.block_of[row][col] if self.block_of is not None else -1
        return self.blocks[row][b] if b >= 0 else None

    def column_of(self, row, pos):
        """The column holding residue `pos` of sequence `row`."""
        if self.positions is not None:
            ps = self.positions[row]
            return ps.index(pos) if pos in ps else self.width - 1
        seen = 0
        for c, ch in enumerate(self.rows[row]):
            if ch != GAP:
                if seen == pos:
                    return c
                seen += 1
        return self.width - 1


def parse_aligned_fasta(text):
    """(names, rows) of an aligned FASTA text, as MAFFT (--auto) and Clustal Omega (--outfmt=fa) write it."""
    names, rows = [], []
    for line in text.splitlines():
        line = line.strip()
        if line.startswith(">"):
            names.append(line[1:].strip())
            rows.append([])
        elif line and rows:
            rows[-1].append(line)
    return names, ["".join(r) for r in rows]


def is_alignment(lines):
    """An aligned FASTA, from its lines (bytes, read by the rules of `parse_aligned_fasta`; a file's are streamed, and stop as soon
    as it knows): at least two records, with gaps (rows of different widths too: `read_aligned` pads them and says so)."""
    records, gapped = 0, False
    for line in lines:
        line = line.strip()
        if line.startswith(b">"):
            records += 1
        elif records and b"-" in line:
            gapped = True
        if records >= 2 and gapped:
            return True
    return False


def read_aligned(text):
    """The Alignment of an aligned FASTA text. Rows shorter than the widest are padded with gaps at their end, as alignment viewers
    do, and a note says how many (the file may not be aligned at all). ValueError when the text holds no sequence."""
    names, rows = parse_aligned_fasta(text)
    if not rows:
        raise UserError("There is no sequence in this file.")
    width = max(map(len, rows))
    short = sum(len(r) < width for r in rows)
    notes = [f"{short} of the {len(rows)} rows {'was' if short == 1 else 'were'} shorter than the others and {'was' if short == 1 else 'were'} "
             "padded with gaps at the end: this file may not be aligned."] if short else []
    return Alignment(names, [r.ljust(width, GAP) for r in rows], notes=notes)


def to_fasta(names, seqs):
    return "".join(f">{n}\n{s}\n" for n, s in zip(names, seqs))


def unique_names(names):
    """`names` with a number added to the ones that repeat (two files with one name stay two rows)."""
    return names if len(set(names)) == len(names) else [f"{n}_{i}" if names.count(n) > 1 else n for i, n in enumerate(names, 1)]


def pieces(block, length, ref_length, cuts):
    """[(q0, q1, r0, r1, segment)] of a matched `block` of a sequence of `length` on an anchor of `ref_length`, cut at the anchor
    positions `cuts` (Alignment.cuts) and at both origins: each piece lies in one segment, 0 <= q0 < q1 <= length and
    0 <= r0 < r1 <= ref_length. An inverted piece's q0 lines up with r1. Inside a block, positions are spread evenly (indels ignored)."""
    qlen = (block.end - block.start) % length or length
    rlen = (block.rend - block.rstart) % ref_length or ref_length
    to_q = lambda r: (r - block.rstart) * qlen / rlen if block.strand > 0 else qlen - (r - block.rstart) * qlen / rlen
    edges = {c + k * ref_length for c in cuts for k in (0, 1)}
    if block.start + qlen > length:   # the sequence's origin falls inside the block: cut there too
        off = length - block.start
        edges.add(block.rstart + (off if block.strand > 0 else qlen - off) * rlen / qlen)
    out, r = [], block.rstart
    for e in sorted(x for x in edges if block.rstart < x < block.rstart + rlen) + [block.rstart + rlen]:
        q0, q1 = sorted((to_q(r), to_q(e)))
        shift = length if block.start + q0 >= length - 1e-9 else 0
        lap = ref_length if r >= ref_length else 0
        seg = max(0, next(i for i, c in enumerate(cuts) if c > r - lap) - 1) if r - lap < cuts[-1] else len(cuts) - 2
        out.append((block.start + q0 - shift, block.start + q1 - shift, r - lap, e - lap, seg))
        r = e
    return out


def describe(block):
    """One line about a block, 1-based: "inverted 401-500 = reference 401-500, 100 %"."""
    where = f"{block.start + 1:,}-{block.end:,}"
    if block.kind == "unmatched":
        return f"unmatched {where} (no match in the reference)"
    return f"{block.kind} {where} = reference {block.rstart + 1:,}-{block.rend:,}, {100 * block.identity:.0f} %"


def enough(seqs):
    """Refuse (UserError) fewer than two sequences: nothing to align."""
    if len(seqs) < 2:
        raise UserError("Pick at least two sequences to align.")


def align(names, seqs, reference=0, circular=None):
    """The Alignment of `seqs` (DNA strings) anchored on `seqs[reference]` (Rust `msa`). `circular`: one flag per sequence (default
    all linear); a circular sequence is read from the base that lines up with the reference's start. Rows come back in the order given."""
    enough(seqs)
    if any(len(s) > MAX_BUILTIN for s in seqs):
        raise UserError(f"The built-in aligner takes sequences up to {MAX_BUILTIN:,} bp: use MAFFT or Clustal Omega for longer ones.")
    rows, positions, block_of, blocks, notes = core_msa(list(seqs), list(circular or [False] * len(seqs)), reference)
    unpack = lambda packed: [array("i", b) for b in packed]
    return Alignment(names, rows, reference, unpack(positions), unpack(block_of), [[Block(*b) for b in r] for r in blocks],
                     [f"{names[i]}: {n}" for i, row in enumerate(notes) for n in row])
