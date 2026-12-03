"""Repeats and multiple sequence alignment: the repeat finder on planted repeats (and nothing in random DNA), the shared
stretches of two sequences, and the built-in multiple aligner with its consensus, identity, column mapping and aligned-FASTA
reader."""

import random


from types import SimpleNamespace

import pytest
import msa
import msa_view
import repeats

COMP = str.maketrans("ACGTacgt", "TGCAtgca")
rng = random.Random(11)
base_rng = random.Random(3)
BASE = "".join(base_rng.choice("ACGT") for _ in range(200))   # (the same bases as ever: the planted 3-base deletion must not be able to slide)


@pytest.fixture(autouse=True)
def own_sequences():
    rng.seed(11)   # (the random sequences a test draws do not depend on the tests that ran before it)


def rc(s):
    return s.translate(COMP)[::-1]


def dna(n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def planted():
    """Four copies of BASE: one identical, one with the base at 50 changed, one with the base at 120 changed, one missing 3 bases at 80."""
    swap = lambda s, i: s[:i] + ("A" if s[i] != "A" else "C") + s[i + 1:]
    return ["ref", "sub50", "sub120", "del80"], [BASE, swap(BASE, 50), swap(BASE, 120), BASE[:80] + BASE[83:]]


def test_07_05_the_stretches_two_sequences_share_and_their_dots():
    """The stretches two sequences share come back at their places, in both orientations; random DNA shares none; a sequence
    against itself lists a repeat once; the dots of the plot are those of a brute-force comparison."""
    # --- two sequences ---
    d, e = dna(40), dna(30)
    a = dna(50) + d + dna(60) + e + dna(50)
    b = dna(30) + rc(e) + dna(40) + d + dna(20)
    found = {r[0]: r for r in repeats.pair_repeats(a, b, 20).repeats}
    near = lambda got, want: all(abs(g - w) <= 2 for g, w in zip(got, want))   # (a random flank base may extend a stretch)
    assert near(found["direct"][1:], (50, 100, 40)) and near(found["inverted"][1:], (150, 30, 30))
    assert not repeats.pair_repeats(dna(3000), dna(3000), 20).repeats
    seq = dna(100) + d + dna(100) + d + dna(100)
    (r,) = repeats.pair_repeats(seq, seq, 30).repeats   # itself: the pair once, not the main diagonal
    assert r[0] == "direct" and near(r[1:4], (100, 240, 40))
    direct, inverted, _ = repeats.pair_dots(a, b)
    # the dots are the middles of equal 12-base windows: d (a[50:90] = b[100:140]) is the diagonal y - x = 50, window middles
    # 56..84; e (a[150:180], its reverse complement at b[30:60]) the anti-diagonal x + y = 156 + 54 = 210, middles 156..174.
    # A random flank base that happens to agree lengthens a stretch: count those bases on each side.
    agree = lambda pairs: next((i for i, (u, v) in enumerate(pairs) if u != v), len(pairs))
    d_left, d_right = agree(list(zip(a[49::-1], b[99::-1]))), agree(list(zip(a[90:], b[140:])))
    e_left, e_right = agree(list(zip(a[149::-1], rc(b[60:])[::-1]))), agree(list(zip(a[180:], rc(b[:30]))))
    assert {y - x for x, y in direct} == {50.0}
    assert sorted(x for x, _ in direct) == [56.0 + i for i in range(-d_left, 29 + d_right)]
    assert {x + y for x, y in inverted} == {210.0}
    assert sorted(x for x, _ in inverted) == [156.0 + i for i in range(-e_left, 19 + e_right)]
    # and exactly the dots of a brute-force comparison of every window pair
    windows = lambda s: [(i + 6.0, s[i:i + 12]) for i in range(len(s) - 11)]
    assert sorted(direct) == sorted((x, y) for x, u in windows(a) for y, v in windows(b) if u == v)
    assert sorted(inverted) == sorted((x, y) for x, u in windows(a) for y, v in windows(b) if u == rc(v))


def test_07_06_multiple_alignment_consensus_identity_and_parsing():
    """The built-in aligner on planted substitutions and one indel (rows keep their sequences, the deletion is a 3-column gap,
    consensus and identity); columns and positions map both ways through gaps; aligned FASTA is read by name; rearranged
    sequences (moved, inverted, circular, inserted, unrelated) are laid out on the reference with named blocks, and the
    synteny plot's cut points and pieces are computed; one sequence or too long a sequence is refused."""
    names, seqs = planted()
    a = msa.align(names, seqs)
    assert [r.replace("-", "") for r in a.rows] == seqs
    assert a.width == 200 and a.rows[3][80:83] == "---" and a.rows[0] == BASE
    assert a.consensus() == BASE            # every variant is outvoted 3 to 1 or 2 to 2 (gaps count only when most rows have one)
    assert a.identity(0) == 100.0
    assert a.identity(1) == pytest.approx(100 * 199 / 200)
    assert a.identity(3) == pytest.approx(100 * 197 / 200)   # 3 gap columns where the reference has bases
    a.reference = None                                         # against the consensus, which here is the reference
    assert a.identities() == [a.identity(i, 0) for i in range(4)]
    cons = a.conservation()
    assert cons[0] == 1.0 and cons[50] == 0.75 and cons[81] == 0.75   # the substituted base, and a base the deletion lacks
    # --- columns and positions through gaps ---
    a = msa.Alignment(["x", "y"], ["AC--GT", "ACTTGT"])
    assert [a.position(0, c) for c in range(6)] == [0, 1, 2, 2, 2, 3]
    assert a.column_of(0, 2) == 4 and a.column_of(1, 2) == 2
    # --- aligned FASTA ---
    # rows of different widths: the short ones are padded at the end and a note says how many; rows of one width: no note
    ragged = msa.read_aligned(">a\nAC-GT\n>b\nACC\n>c\nA\n")
    assert ragged.rows == ["AC-GT", "ACC--", "A----"] and ragged.names == ["a", "b", "c"]
    assert ragged.notes == ["2 of the 3 rows were shorter than the others and were padded with gaps at the end: this file may not be aligned."]
    assert msa.read_aligned(">a\nAC-GT\n>b\nACCGT\n").notes == [] and msa.read_aligned(">a\nACGT\n>b\nAC\n").notes[0].startswith("1 of the 2 rows was")
    with pytest.raises(ValueError, match="no sequence"):
        msa.read_aligned("not a FASTA\n")
    names, rows = msa.parse_aligned_fasta(">a\nAC-\nGT\n>b desc\nACTG\nT-\n")
    assert names == ["a", "b desc"] and rows == ["AC-GT", "ACTGT-"]
    # --- rearrangements at any distance: each row laid out on the reference, its blocks named, every base clickable ---
    x, mid, y, foreign = dna(400), dna(100), dna(400), dna(60)
    ref = x + mid + y
    names = ["ref", "moved", "inverted", "circle", "insert", "unrelated"]
    a = msa.align(names, [ref, x + y + mid, x + rc(mid) + y, ref[300:] + ref[:300], x + foreign + mid + y, dna(300)],
                  circular=[False, False, False, True, False, False])
    kinds_of = lambda r: [b.kind for b in sorted(a.blocks[r], key=lambda b: b.start)]
    assert kinds_of(1) == ["in place", "in place", "moved"] and kinds_of(2) == ["in place", "inverted", "in place"]
    assert kinds_of(3) == ["in place"] and kinds_of(4) == ["in place", "unmatched", "in place"] and kinds_of(5) == []
    # every base sits under the base it matches: identity stays ~100 % (only the bases where two pieces meet by chance stand apart)
    assert a.identity(3) == 100.0 and a.identity(1) > 99 and a.identity(2) > 99
    col = a.column_of(1, 850)                     # a base of the moved block sits under the reference base it matches
    assert a.position(1, col) == 850 and a.block(1, col).kind == "moved" and a.rows[0][col] == a.rows[1][col] == (x + y + mid)[850]
    assert a.block(0, col) is None and msa.describe(a.block(1, col)).startswith("moved 80") and " = reference 40" in msa.describe(a.block(1, col))
    col = a.column_of(2, 450)                     # the inverted block reads backwards, as the reference's own strand
    assert a.position(2, col) == 450 and a.position(2, col + 1) == 449 and a.rows[2][col] == a.rows[0][col]
    picked = []   # dragging over columns selects the bases under them: an inverted block's run backwards, both ends included
    editor = SimpleNamespace(select=lambda s, e: picked.append((s, e)))
    drag = lambda r, c0, c1: (picked.clear(), msa_view.MsaView._columns_dragged(
        SimpleNamespace(alignment=a, open_row=lambda: r, own=False, editor=editor), c0, c1), picked[0])[2]
    assert drag(2, col, col + 1) == (449, 451) and drag(2, col, col) == (450, 451)
    fwd = a.column_of(1, 850)
    assert drag(1, fwd, fwd + 1) == (850, 852)   # a forward block: as before
    assert any(n.startswith("circle: circular: read from its base 601") for n in a.notes)
    assert any(n.startswith("unrelated: matches nothing") for n in a.notes) and set(a.rows[5]) == {"-"}
    # the synteny plot's geometry: the anchor cut where blocks start or end (ends a base or two apart are one cut), each block
    # cut into pieces inside one segment and one lap of each origin; an inverted piece's start lines up with the segment's end
    cuts = a.cuts()
    assert len(cuts) == 4 and cuts[0] == 0 and cuts[-1] == 900 and abs(cuts[1] - 400) <= 2 and abs(cuts[2] - 500) <= 2
    B, cut = msa.Block, [0, 400, 500, 900]
    assert msa.pieces(B("in place", 600, 600, 0, 900, 1, 1.0), 900, 900, cut) == [(600, 900, 0, 300, 0), (0, 100, 300, 400, 0),
                                                                                    (100, 200, 400, 500, 1), (200, 600, 500, 900, 2)]
    assert msa.pieces(B("inverted", 400, 500, 350, 550, -1, 1.0), 900, 900, cut) == [(475, 500, 350, 400, 0), (425, 475, 400, 500, 1),
                                                                                       (400, 425, 500, 550, 2)]
    # --- refusals ---
    with pytest.raises(ValueError):
        msa.align(["a"], ["ACGT"])
    with pytest.raises(ValueError):
        msa.align(["a", "b"], ["A" * (msa.MAX_BUILTIN + 1), "A"])
