"""GC bins, ORF finding and known-part detection against exact counts and brute-force scans."""

import math
import random
from pathlib import Path
import pytest
from Bio.Data import CodonTable
from Bio.Seq import Seq

ROOT = Path(__file__).resolve().parents[2]

import dnatelier_core as core
from dnatelier_core import Document

COMP = str.maketrans("ACGTacgt", "TGCAtgca")


def rc(s):
    return s.translate(COMP)[::-1]


def rand_dna(rng, n, alphabet="ACGT"):
    return "".join(rng.choice(alphabet) for _ in range(n))

# ---- ORFs ----------------------------------------------------------------------------------------------------------------

STOPS = {"TAA", "TAG", "TGA"}


def orfs_by_hand(seq, min_codons):
    """ORFs the way the docs describe them: ATG to stop, six frames, the first ATG after the previous stop; (start, end, strand)."""
    out = []
    n = len(seq)
    for strand, s in ((1, seq), (-1, rc(seq))):
        for frame in range(3):
            start = None
            for i in range(frame, n - 2, 3):
                codon = s[i:i + 3]
                if start is None and codon == "ATG":
                    start = i
                elif codon in STOPS:
                    if start is not None and (i + 3 - start) // 3 >= min_codons:
                        out.append((start, i + 3, 1) if strand == 1 else (n - i - 3, n - start, -1))
                    start = None
    return sorted(out, key=lambda o: o[0])


def circ_orfs_by_hand(seq, min_codons):
    """ORFs of a ring: from every stop, walk back codon by codon round the ring to the furthest ATG before the previous
    in-frame stop (an ORF is at most one lap). Start in [0, n), end past n when it crosses the origin; (start, end, strand)."""
    n, out = len(seq), set()
    for strand, s in ((1, seq), (-1, rc(seq))):
        ring = s + s
        codon = lambda i: ring[i % n:i % n + 3]
        for p in range(n):
            if codon(p) not in STOPS:
                continue
            best = None
            for k in range(1, n // 3 + 1):
                c = codon(p - 3 * k)
                if c in STOPS:
                    break
                if c == "ATG" and 3 * k + 3 <= n:
                    best = k
            if best is not None and best + 1 >= min_codons:
                a, size = (p - 3 * best) % n, 3 * best + 3
                b = (-(a + size)) % n   # bottom strand: the same bases counted from the top-strand start
                out.add((a, a + size, 1) if strand == 1 else (b, b + size, -1))
    return sorted(out)


# ---- find_parts ----------------------------------------------------------------------------------------------------------


def mutate(seq, positions):
    out = list(seq)
    for p in positions:
        out[p] = {"A": "C", "C": "G", "G": "T", "T": "A"}[out[p]]
    return "".join(out)


def test_03_01_gc_bins_match_an_exact_count():
    """GC bins: all G / all A / case / N, also zoomed out on blocks; block counts match the exact count up to block rounding;
    windows past the end of a circle, empty bins and more bins than bases."""
    # --- gc bins all g all a and case ---
    assert Document.new_sequence("g", "G" * 100).gc_bins(0, 100, 4) == [1.0] * 4
    assert Document.new_sequence("a", "A" * 100).gc_bins(0, 100, 4) == [0.0] * 4
    assert Document.new_sequence("c", "gcgcgcgc").gc_bins(0, 8, 2) == [1.0, 1.0], "lower case counts"
    assert Document.new_sequence("n", "NNGC").gc_bins(0, 4, 1) == [0.5], "N is not G or C, but it is in the denominator"
    # Zoomed out the blocks are used (bins wider than 4 * 1024 bases): same exact answers for the uniform cases, also when the
    # last block is not full.
    assert Document.new_sequence("g", "G" * 10_000).gc_bins(0, 10_000, 1) == [1.0]
    assert Document.new_sequence("a", "A" * 10_001).gc_bins(0, 10_001, 2) == [0.0, 0.0]
    # Mixed: half-and-half halves
    half = Document.new_sequence("h", "A" * 5120 + "G" * 5120)       # the halves meet on a block edge (5 * 1024)
    assert half.gc_bins(0, 10_240, 2) == [0.0, 1.0]
    # --- gc bins from blocks match the exact count up to block rounding ---
    rng = random.Random(9)
    seq = rand_dna(rng, 100_000)
    doc = Document.new_sequence("r", seq)
    exact = [sum(c in "GC" for c in seq[i * 25_000:(i + 1) * 25_000]) / 25_000 for i in range(4)]
    from_blocks = doc.gc_bins(0, 100_000, 4)             # bins of 25 000 > 4 blocks: cached block sums, edges rounded to 1024
    assert from_blocks == pytest.approx(exact, abs=0.02)
    narrow = doc.gc_bins(0, 100_000, 100)               # bins of 1000 < 4 blocks: read base by base, exact
    assert narrow == pytest.approx([sum(c in "GC" for c in seq[i * 1000:(i + 1) * 1000]) / 1000 for i in range(100)], abs=1e-6)
    # --- edges: an end past the sequence, empty bins, more bins than bases ---
    circ = Document.new_sequence("c", "G" * 10 + "A" * 10, True)
    # Several bins never wrap round the origin of a circular sequence: an end past the length is cut to the length.
    assert circ.gc_bins(0, 1000, 2) == circ.gc_bins(0, 20, 2) == [1.0, 0.0]
    assert circ.gc_bins(5, 15, 1) == [0.5]
    # More bins than bases: the bins that hold no base are NaN, the others are the base itself.
    tiny = Document.new_sequence("t", "GA").gc_bins(0, 2, 6)
    assert len(tiny) == 6
    assert [x for x in tiny if not math.isnan(x)] == [1.0, 0.0] and sum(math.isnan(x) for x in tiny) == 4
    # An empty or inverted window, or no bins at all
    assert all(math.isnan(x) for x in circ.gc_bins(7, 7, 3)) and len(circ.gc_bins(7, 7, 3)) == 3
    assert all(math.isnan(x) for x in circ.gc_bins(15, 5, 2))
    assert circ.gc_bins(0, 20, 0) == []


def test_03_02_orfs_match_a_brute_force_scan():
    """ORFs: minimum length, stop coordinates, both strands, every stop codon; nested, back-to-back, open, missing start or
    stop; agreement with a brute-force scan on random sequences; ORFs across the origin of a circle, on both strands and
    on random rings."""
    # --- orfs minimum length stop coordinates and strands ---
    #            0  3   6   9   12
    seq = "CC" + "ATG" + "AAA" + "AAA" + "TAA" + "CC"   # 4 codons (ATG AAA AAA TAA) at 2..14
    doc = Document.new_sequence("o", seq)
    assert doc.orfs(4) == [(2, 14, 1)]
    assert doc.orfs(5) == [], "minimum length counts the stop codon: 4 codons are not enough for 5"
    assert doc.orfs(1) == [(2, 14, 1)]
    # The end includes the stop codon, the start is the ATG
    s, e, strand = doc.orfs(4)[0]
    assert seq[s:s + 3] == "ATG" and seq[e - 3:e] in STOPS
    # The same ORF on the bottom strand has the same coordinates on the top strand
    assert Document.new_sequence("o", rc(seq)).orfs(4) == [(2, 14, -1)]
    # Each of the three stop codons ends an ORF; lower case is read
    for stop in STOPS:
        d = Document.new_sequence("o", ("ccatgaaa" + stop.lower() + "cc"))
        assert d.orfs(3) == [(2, 11, 1)], stop
    # --- orfs nested back to back open and missing start or stop ---
    # ATG ATG AAA TAA: the longest ORF (first ATG) is reported once, not the inner one too
    assert Document.new_sequence("n", "ATGATGAAATAA").orfs(1) == [(0, 12, 1)]
    # Two ORFs in the same frame, separated by a stop
    two = "ATGAAATAA" + "ATGCCCTGA"
    assert Document.new_sequence("n", two).orfs(1) == [(0, 9, 1), (9, 18, 1)]
    # No ATG: nothing, even with stops and many codons
    assert Document.new_sequence("n", "AAA" * 30 + "TAA").orfs(1) == []
    # ATG but no stop to the end of the sequence: not an ORF
    assert Document.new_sequence("n", "ATG" + "AAA" * 30).orfs(1) == []
    # A stop before any ATG does not make an ORF
    assert Document.new_sequence("n", "TAATAGTGA").orfs(1) == []
    # --- orfs agree with a brute force scan on random sequences ---
    rng = random.Random(21)
    for n in (500, 3001):
        seq = rand_dna(rng, n)
        for min_codons in (1, 10, 30):
            assert Document.new_sequence("r", seq).orfs(min_codons) == orfs_by_hand(seq, min_codons)
    # And each ORF is a real one: codons from ATG to the first in-frame stop, on its own strand
    seq = rand_dna(rng, 6000)
    found = Document.new_sequence("r", seq).orfs(40)
    assert found
    for s, e, strand in found:
        orf = seq[s:e] if strand == 1 else rc(seq[s:e])
        codons = [orf[i:i + 3] for i in range(0, len(orf), 3)]
        assert len(orf) % 3 == 0 and codons[0] == "ATG" and codons[-1] in STOPS and not STOPS & set(codons[:-1])
    # --- orf across the origin of a circular sequence ---
    # ATG AAA AAA TAA read through the origin (the last 6 bases of the ORF are at the start of the file):
    # the filler is all C, which holds no ATG and no stop
    seq = "AAATAA" + "C" * 30 + "ATGAAA"       # circular: ...ATG AAA | AAA TAA...
    # ATG at 36, n = 42: the ORF ends 6 bases past the origin, at 42 + 6 = 48 (end past the length, like a wrapping feature)
    assert Document.new_sequence("c", seq, True).orfs(4) == [(36, 48, 1)]
    # The same ring written the other way round: the same bases, now on the bottom strand
    assert Document.new_sequence("c", rc(seq), True).orfs(4) == [(36, 48, -1)]
    # An ATG just after the origin, inside an ORF that started before it, is not a second ORF: one stop, one ORF, the longest
    # (this ring used to give [(0, 9, 1), (39, 54, 1)])
    nested = "ATGAAATAA" + "C" * 30 + "ATGAAA"
    assert Document.new_sequence("c", nested, True).orfs(3) == [(39, 54, 1)]
    assert Document.new_sequence("c", rc(nested), True).orfs(3) == [(36, 51, -1)]
    # Random rings (n not a multiple of 3, so the frame changes at the origin): exactly the ORFs of circ_orfs_by_hand, and
    # each is a real ORF read round the ring.
    for _ in range(3):
        seq = rand_dna(rng, 3001)
        ring = seq + seq
        for min_codons in (1, 10, 30):
            found = Document.new_sequence("r", seq, True).orfs(min_codons)
            assert sorted(circ_orfs_by_hand(seq, min_codons)) == sorted(found), min_codons
            for s, e, strand in found:
                assert 0 <= s < 3001 and e - s < 3001 and (e - s) // 3 >= min_codons
                orf = ring[s:e] if strand == 1 else rc(ring[s:e])
                codons = [orf[i:i + 3] for i in range(0, len(orf), 3)]
                assert len(orf) % 3 == 0 and codons[0] == "ATG" and codons[-1] in STOPS and not STOPS & set(codons[:-1])


def test_03_03_find_parts_identity_coding_and_repeated_parts():
    """find_parts: forward and reverse hits and the identity thresholds; short parts need an exact match; a circle wraps;
    the coding flag and min_protein; overlapping, repeated and tandem parts."""
    # --- find parts forward reverse and the identity thresholds ---
    rng = random.Random(41)
    part = rand_dna(rng, 100)
    left, right = rand_dna(rng, 300), rand_dna(rng, 300)
    # mismatches 16 bases apart so that exact 12-mers remain for the seeds
    spaced = [8, 24, 40, 56, 72, 88]
    for strand, make in ((1, lambda s: s), (-1, rc)):
        assert core.find_parts(left + make(part) + right, False, [part], [False]) == [(0, 300, 400, strand, 1.0, False)]
        # 4 mismatches: identity 0.96 >= 0.95 found; 6: 0.94 is below 0.95 so no hit...
        four = core.find_parts(left + make(mutate(part, spaced[:4])) + right, False, [part], [False])
        assert len(four) == 1 and four[0][1:4] == (300, 400, strand) and four[0][4] == pytest.approx(0.96)
        six_seq = left + make(mutate(part, spaced)) + right
        assert core.find_parts(six_seq, False, [part], [False]) == []
        # ... until the threshold is lowered
        six = core.find_parts(six_seq, False, [part], [False], min_dna=0.9)
        assert len(six) == 1 and six[0][4] == pytest.approx(0.94) and six[0][1:4] == (300, 400, strand)
        # and a very strict threshold drops the imperfect one
        assert core.find_parts(left + make(mutate(part, spaced[:1])) + right, False, [part], [False], min_dna=0.995) == []
    # --- find parts short parts need an exact match and circular wraps ---
    rng = random.Random(42)
    short = "GAATTCAC"          # shorter than the 12-letter index words: exact search only
    host = rand_dna(rng, 200, "AC") + short + rand_dna(rng, 200, "AC")
    assert [h[1:4] for h in core.find_parts(host, False, [short], [False])] == [(200, 208, 1)]
    assert core.find_parts(host.replace(short, mutate(short, [3])), False, [short], [False], min_dna=0.5) == []
    # Across the origin of a circle: found with a start near the end and an end past the length; on a line, not
    part = rand_dna(rng, 60)
    circ = part[20:] + rand_dna(rng, 500) + part[:20]
    n = len(circ)
    assert core.find_parts(circ, True, [part], [False]) == [(0, n - 20, n + 40, 1, 1.0, False)]
    assert core.find_parts(circ, False, [part], [False]) == []
    # --- find parts coding flag and min protein ---
    table = CodonTable.unambiguous_dna_by_id[1].forward_table
    by_aa = {}
    for codon, aa in table.items():
        by_aa.setdefault(aa, []).append(codon)
    rng = random.Random(43)
    protein = "M" + "".join(rng.choice([a for a in by_aa if len(by_aa[a]) > 1 and a != "M"]) for _ in range(59))
    original = "".join(rng.choice(by_aa[a]) for a in protein) + "TAA"
    # Recoded: every codon replaced by a different synonymous one
    recoded = "".join(rng.choice([c for c in by_aa[a] if c != original[3 * i:3 * i + 3]] or by_aa[a]) for i, a in enumerate(protein)) + "TAG"
    identity_dna = sum(a == b for a, b in zip(original, recoded)) / len(original)
    assert identity_dna < 0.9, "the recoded copy must be far apart as DNA for this test to mean anything"
    assert str(Seq(recoded).translate()) == str(Seq(original).translate())
    host = rand_dna(rng, 400, "AT") + recoded + rand_dna(rng, 400, "AT")
    # coding: found as a protein, identity 1.0, the whole part length including the stop
    hits = core.find_parts(host, False, [original], [True])
    assert [(h[1], h[2], h[3], h[4], h[5]) for h in hits] == [(400, 400 + len(original), 1, 1.0, True)]
    # not coding: it is a DNA search only and the recoded copy is not found
    assert core.find_parts(host, False, [original], [False]) == []
    # on the other strand
    rev = core.find_parts(rc(host), False, [original], [True])
    assert [(h[3], h[4], h[5]) for h in rev] == [(-1, 1.0, True)] and rev[0][1] == len(host) - 400 - len(original)
    # min_protein: change 3 of 59 amino acids (5 %) -> found at 0.9 and with the identity reported, not at 0.97
    codons = [recoded[i:i + 3] for i in range(0, len(recoded), 3)]
    for i in (10, 30, 50):     # spread out so that 5-letter words survive
        other = next(a for a in by_aa if a != protein[i] and a != "M")
        codons[i] = by_aa[other][0]
    changed = rand_dna(rng, 400, "AT") + "".join(codons) + rand_dna(rng, 400, "AT")
    found = core.find_parts(changed, False, [original], [True])
    assert len(found) == 1 and found[0][5] is True
    prot_len = len(protein)           # the stop is dropped from the protein before comparing
    assert found[0][4] == pytest.approx(1 - 3 / prot_len)
    assert core.find_parts(changed, False, [original], [True], min_protein=0.97) == []
    assert len(core.find_parts(changed, False, [original], [True], min_protein=0.9)) == 1
    # --- find parts overlapping and repeated parts ---
    rng = random.Random(44)
    a = rand_dna(rng, 120)
    b = a[60:] + rand_dna(rng, 60)               # b starts half way through a: they overlap on the template
    host = rand_dna(rng, 100) + a + rand_dna(rng, 60) + rand_dna(rng, 100)
    hits = core.find_parts(host, False, [a, b[:60]], [False, False])
    # two different parts that overlap are both reported (only the same part on the same strand competes with itself)
    assert sorted((h[0], h[1], h[2]) for h in hits) == [(0, 100, 220), (1, 160, 220)]
    # The same part twice, apart: two hits, sorted by position; and once on each strand
    host = rand_dna(rng, 50) + a + rand_dna(rng, 50) + rc(a) + rand_dna(rng, 50) + a + rand_dna(rng, 50)
    hits = core.find_parts(host, False, [a], [False])
    assert [(h[1], h[3]) for h in hits] == [(50, 1), (220, -1), (390, 1)]
    # Tandem copies with an offset overlap a good alignment: only the best of overlapping ones of the same strand is kept
    unit = rand_dna(rng, 40)
    tandem = rand_dna(rng, 30) + unit * 3 + rand_dna(rng, 30)
    spans = [(h[1], h[2]) for h in core.find_parts(tandem, False, [unit], [False])]
    assert spans == [(30, 70), (70, 110), (110, 150)]
