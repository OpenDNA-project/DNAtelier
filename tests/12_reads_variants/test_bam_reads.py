"""BAM reads: pileup, coverage and variants against a plain model, and the ends of the sequence."""

import random
from pathlib import Path
import pytest

ROOT = Path(__file__).resolve().parents[2]

import dnatelier_core as core
from bam_files import read, write_bam


def rand_dna(rng, n, alphabet="ACGT"):
    return "".join(rng.choice(alphabet) for _ in range(n))


def build_read(name, pos, ops, ref, subs=None, ins="", clip="T", **kw):
    """A read made from the reference along `ops` ("5S20M3D10M2I15M" as a list of (n, op)): substituted bases `subs`
    {reference position: base}, inserted bases `ins` (split over the I operations), soft-clipped bases `clip`."""
    subs, seq, r, ins_at = subs or {}, "", pos, 0
    for n, op in ops:
        if op == "M":
            seq += "".join(subs.get(r + k, ref[r + k]) for k in range(n))
            r += n
        elif op == "D":
            r += n
        elif op == "I":
            seq += ins[ins_at:ins_at + n]
            ins_at += n
        elif op == "S":
            seq += clip * n
    return read(name, pos, ops, seq, **kw)


def model_walk(r):
    """('M', ref position, base, quality) / ('I', ref position it goes before, bases) / ('D', ref position) for a read."""
    pos, q, events = r["pos"], 0, []
    for n, op in r["cigar"]:
        if op in "M=X":
            for k in range(n):
                qual = 255 if r["qual"] is None else r["qual"][q + k]
                events.append(("M", pos + k, r["seq"][q + k], qual))
            pos, q = pos + n, q + n
        elif op == "I":
            events.append(("I", pos, r["seq"][q:q + n]))
            q += n
        elif op in "DN":
            events += [("D", pos + k) for k in range(n)]
            pos += n
        elif op == "S":
            q += n
    return events


def usable(r):
    return not r["flag"] & (0x4 | 0x400 | 0x200)           # unmapped, duplicate, failed QC: ignored


def model_pileup(reads, ref_id, start, end, min_baseq=0, min_mapq=0):
    """Hand-counted pileup: per position [A, C, G, T, N, deleted, insertion before]."""
    counts = [[0] * 7 for _ in range(end - start)]
    for r in reads:
        if r["ref_id"] != ref_id or not usable(r) or r["mapq"] < min_mapq:
            continue
        for ev in model_walk(r):
            if not start <= ev[1] < end:
                continue
            slot = counts[ev[1] - start]
            if ev[0] == "M" and (ev[3] == 255 or ev[3] >= min_baseq):
                slot["ACGT".index(ev[2]) if ev[2] in "ACGT" else 4] += 1
            elif ev[0] == "D":
                slot[5] += 1
            elif ev[0] == "I":
                slot[6] += 1
    return counts


def model_depth(reads, ref_id, length):
    depth = [0] * length
    for r in reads:
        if r["ref_id"] == ref_id and usable(r):
            for ev in model_walk(r):
                if ev[0] == "M" and ev[1] < length:
                    depth[ev[1]] += 1
    return depth


@pytest.fixture(scope="module")
def ref_a():
    return rand_dna(random.Random(61), 2000)


@pytest.fixture(scope="module")
def hand_bam(tmp_path_factory, ref_a):
    """One read of every kind on chrA (2000 bp) and chrB (500 bp)."""
    ref = ref_a
    swap = lambda p, avoid=(): next(b for b in "ACGT" if b != ref[p] and b not in avoid)
    reads = [
        build_read("perfect", 10, [(50, "M")], ref, qual=[40] * 50),
        build_read("reverse", 30, [(50, "M")], ref, subs={45: swap(45)}, flag=0x10, qual=[40] * 50),
        build_read("softclip", 100, [(5, "S"), (45, "M")], ref, clip="T", qual=[30] * 50),
        build_read("deletion", 200, [(20, "M"), (5, "D"), (25, "M")], ref, qual=[30] * 45),
        build_read("insertion", 300, [(20, "M"), (3, "I"), (27, "M")], ref, ins="GGG", qual=[30] * 50),
        read("unmapped", 310, [], "ACGTACGTAC", flag=0x4, mapq=0, qual=[30] * 10),
        build_read("duplicate", 100, [(50, "M")], ref, flag=0x400, qual=[40] * 50),
        build_read("qcfail", 100, [(50, "M")], ref, flag=0x200, qual=[40] * 50),
        build_read("lowmapq", 500, [(50, "M")], ref, subs={510: swap(510)}, mapq=5, qual=[40] * 50),
        build_read("lowbq", 500, [(50, "M")], ref, subs={520: swap(520)}, qual=[40] * 20 + [10] + [40] * 29),
        build_read("hardclip", 700, [(10, "H"), (40, "M"), (10, "H")], ref, qual=[40] * 40),
        build_read("pair1", 900, [(50, "M")], ref, flag=0x1 | 0x40 | 0x20, mate_ref=1, mate_pos=100, tlen=0, qual=[40] * 50),
        build_read("pair2", 1000, [(50, "M")], ref, flag=0x1 | 0x40 | 0x20, mate_ref=0, mate_pos=1150, tlen=200, qual=[40] * 50),
        read("chrB_read", 10, [(30, "M")], "ACGT" * 7 + "AC", ref_id=1, qual=[40] * 30),
    ]
    path = tmp_path_factory.mktemp("bam") / "hand.bam"
    write_bam(path, [("chrA", 2000), ("chrB", 500)], reads)
    return core.Bam(str(path)), reads, path


@pytest.fixture(scope="module")
def random_bam(tmp_path_factory, ref_a):
    """300 reads of random position, length, strand, mapping quality, base qualities and CIGAR (with soft clips, deletions
    and insertions), with sequencing errors; plus a few that are ignored."""
    rng = random.Random(62)
    reads = []
    for i in range(300):
        pos = rng.randrange(0, 1900)
        ops = [(rng.randint(15, 60), "M")]
        if rng.random() < .15:
            ops += [(rng.randint(1, 6), "D"), (rng.randint(10, 30), "M")]
        if rng.random() < .15:
            ops += [(rng.randint(1, 4), "I"), (rng.randint(10, 30), "M")]
        if rng.random() < .3:
            ops = [(rng.randint(1, 8), "S")] + ops
        if rng.random() < .3:
            ops += [(rng.randint(1, 8), "S")]
        subs = {pos + rng.randrange(0, 60): rng.choice("ACGTN") for _ in range(rng.randint(0, 3))}
        ref_len = sum(n for n, op in ops if op in "MD")
        if pos + ref_len > 2000:
            continue
        n_bases = sum(n for n, op in ops if op in "MIS")
        flag = rng.choice([0, 0, 0x10, 0x10, 0x4, 0x400, 0x200]) if i % 10 == 0 else rng.choice([0, 0x10])
        if flag == 0x4:
            reads.append(read(f"r{i}", pos, [], rand_dna(rng, 20), flag=flag, mapq=0, qual=[30] * 20))
            continue
        r = build_read(f"r{i}", pos, ops, ref_a, subs={p: b for p, b in subs.items()}, ins=rand_dna(rng, 10), clip="C",
                       flag=flag, mapq=rng.choice([0, 10, 30, 60, 60, 60]),
                       qual=[rng.choice([2, 10, 20, 30, 40]) for _ in range(n_bases)])
        reads.append(r)
    path = tmp_path_factory.mktemp("bam") / "random.bam"
    write_bam(path, [("chrA", 2000)], reads)
    return core.Bam(str(path)), reads


def model_snps(reads, ref, min_depth, min_fraction, min_baseq=0, min_mapq=0):
    counts = model_pileup(reads, 0, 0, len(ref), min_baseq, min_mapq)
    out = []
    for pos, c in enumerate(counts):
        depth = sum(c[:6])
        if depth < max(min_depth, 1):
            continue
        want = "ACGT".index(ref[pos])
        n = max(c[s] for s in range(4) if s != want)
        if n > 0 and n >= min_fraction * depth:
            out.append((pos, ref[pos], n, depth))
    return out


@pytest.fixture(scope="module")
def snp_bam(tmp_path_factory, ref_a):
    """Ten reads over 100..175; at 120 five of them carry a SNP (50 %), at 125 one (10 %), at 130 three (30 %)."""
    reads = []
    alt = lambda p: next(b for b in "ACGT" if b != ref_a[p])
    for i in range(10):
        subs = {}
        if i < 5:
            subs[120] = alt(120)
        if i == 5:
            subs[125] = alt(125)
        if i in (6, 7, 8):
            subs[130] = alt(130)
        reads.append(build_read(f"s{i}", 100 + i // 2, [(70, "M")], ref_a, subs=subs, qual=[40] * 70, flag=0x10 if i % 2 else 0))
    path = tmp_path_factory.mktemp("bam") / "snp.bam"
    write_bam(path, [("chrA", 2000)], reads)
    return core.Bam(str(path)), reads, alt


def test_12_01_bam_reads_pileup_coverage_and_variants_match_a_model(hand_bam, random_bam, snp_bam, ref_a):
    """BAM with one read of every kind: sequences and the .bai; reads (soft clips, deletions, insertions, strand, ignored
    reads, pairing, windows); pileup and coverage against a hand count and a model on random reads; variant calling: a
    planted SNP and the thresholds, the reference base, deletions and insertions, random reads against the model."""
    # --- bam sequences and index written next to the file ---
    bam, _, path = hand_bam
    assert bam.sequences() == [("chrA", 2000), ("chrB", 500)]
    assert path.with_name(path.name + ".bai").exists(), "an unindexed sorted BAM gets its .bai written"
    with pytest.raises(OSError):
        bam.reads("chrZ", 0, 10, "", 10)
    # --- bam reads soft clips deletions insertions strand and ignored reads ---
    bam, _, _ = hand_bam
    got, more = bam.reads("chrA", 0, 2000, ref_a, 1000)
    assert not more
    by_name = {r[4]: r for r in got}
    # unmapped, duplicate and QC-failed reads are not listed; hard-clipped one is (it reads the aligned part)
    assert set(by_name) == {"perfect", "reverse", "softclip", "deletion", "insertion", "lowmapq", "lowbq", "hardclip", "pair1", "pair2"}
    p = by_name["perfect"]
    assert (p[0], p[1], p[2], p[3], p[5], p[6], p[7]) == (10, 60, 1, 60, [], [], [])
    r = by_name["reverse"]
    assert (r[0], r[1], r[2]) == (30, 80, -1) and r[8] & 0x10
    assert len(r[5]) == 1 and r[5][0][0] == 45 and r[5][0][1] != ref_a[45]
    s = by_name["softclip"]
    assert (s[0], s[1], s[5]) == (100, 145, []), "the 5 clipped T are not aligned: the read starts at 100 and has no mismatch"
    d = by_name["deletion"]
    assert (d[0], d[1], d[7]) == (200, 250, [(220, 225)]), "20 + 5 deleted + 25 = 50 reference bases"
    i = by_name["insertion"]
    assert (i[0], i[1], i[6], i[5]) == (300, 347, [(320, 3)], []), "inserted bases are not mismatches"
    h = by_name["hardclip"]
    assert (h[0], h[1]) == (700, 740)
    # the clipped bases are counted for the view, left and right, with the mark of a hard clip (its bases are not in the file)
    assert (s[12], h[12], p[12]) == ((5, 0, False), (10, 10, True), (0, 0, False))
    # pairing: flags, the mate position (0-based), the mate on another sequence, the insert size
    a, b = by_name["pair1"], by_name["pair2"]
    assert (a[9], a[10], a[11]) == (100, True, 0)
    assert (b[9], b[10], b[11]) == (1150, False, 200)
    assert by_name["perfect"][9:] == (None, False, 0, (0, 0, False))
    # a window gets only the reads that overlap it; limit sets the flag
    assert [r[4] for r in bam.reads("chrA", 100, 130, ref_a[100:130], 100)[0]] == ["softclip"]
    assert [r[4] for r in bam.reads("chrA", 0, 200, ref_a[:200], 2)[0]] == ["perfect", "reverse"]
    assert bam.reads("chrA", 0, 200, ref_a[:200], 2)[1] is True
    assert len(bam.reads("chrA", 0, 200, ref_a[:200], 100)[0]) == 3, "the window holds 3 reads"
    assert bam.reads("chrA", 0, 200, ref_a[:200], 3)[1] is False, "exactly `limit` reads: nothing more"
    assert bam.reads("chrA", 0, 200, ref_a[:200], 4)[1] is False, "fewer reads than the limit: nothing more"
    assert [r[4] for r in bam.reads("chrB", 0, 100, "A" * 100, 10)[0]] == ["chrB_read"]
    # the reference is compared case-insensitively
    assert bam.reads("chrA", 0, 200, ref_a[:200].lower(), 100)[0][1][5] == bam.reads("chrA", 0, 200, ref_a[:200], 100)[0][1][5]
    # --- bam pileup hand count on the designed reads ---
    bam, reads, _ = hand_bam
    # 100..150: the soft-clipped read (45 aligned bases from 100) only; duplicate and QC-failed reads at the same place are ignored
    pile = bam.pileup("chrA", 100, 150)
    assert [sum(c[:4]) for c in pile] == [1] * 45 + [0] * 5
    assert all(c[4:] == [0, 0, 0] for c in pile)
    for i in range(45):
        assert pile[i]["ACGT".index(ref_a[100 + i])] == 1
    # deletion: 220..225 counted as deleted (and in the depth), insertion counted before 320
    d = bam.pileup("chrA", 215, 230)
    assert [c[5] for c in d] == [0] * 5 + [1] * 5 + [0] * 5
    assert [sum(c[:6]) for c in d] == [1] * 15
    ins = bam.pileup("chrA", 315, 325)
    assert [c[6] for c in ins] == [0, 0, 0, 0, 0, 1, 0, 0, 0, 0]
    # everything, against the hand count
    assert bam.pileup("chrA", 0, 2000) == model_pileup(reads, 0, 0, 2000)
    # a window that runs past the end of the sequence is cut to it
    assert len(bam.pileup("chrA", 1990, 3000)) == 10
    # filters: the base with quality 10 is dropped at min_baseq 20, a mapq 5 read at min_mapq 20; the reads with no
    # filter-relevant values are untouched
    p0, pq, pm = bam.pileup("chrA", 500, 550), bam.pileup("chrA", 500, 550, min_baseq=20), bam.pileup("chrA", 500, 550, min_mapq=20)
    assert sum(sum(c[:4]) for c in p0) == 100
    assert sum(sum(c[:4]) for c in pq) == 99 and sum(p0[20][:4]) - sum(pq[20][:4]) == 1
    assert sum(sum(c[:4]) for c in pm) == 50 and pm == model_pileup(reads, 0, 500, 550, min_mapq=20)
    assert pq == model_pileup(reads, 0, 500, 550, min_baseq=20)
    assert sum(sum(c[:4]) for c in bam.pileup("chrA", 500, 550, min_baseq=41)) == 0
    assert sum(sum(c[:4]) for c in bam.pileup("chrA", 500, 550, min_mapq=61)) == 0
    # --- bam coverage bins equal a hand count ---
    bam, reads, _ = hand_bam
    depth = model_depth(reads, 0, 2000)
    # narrow bins (< 512 bases): counted exactly from the reads; mean depth of each bin
    for start, end, bins in ((0, 200, 20), (95, 155, 6), (200, 260, 60)):
        width = (end - start) // bins
        expect = [sum(depth[start + b * width:start + (b + 1) * width]) / width for b in range(bins)]
        assert bam.coverage("chrA", start, end, bins) == pytest.approx(expect, abs=1e-6), (start, end, bins)
    # wide bins (>= 4 blocks of 128): from the per-block totals computed once for the whole sequence
    assert not bam.has_depth("chrA")
    wide = bam.coverage("chrA", 0, 1024, 2)
    assert bam.has_depth("chrA")
    assert wide == pytest.approx([sum(depth[0:512]) / 512, sum(depth[512:1024]) / 512], abs=1e-6)
    assert bam.coverage("chrA", 0, 2048, 4) == pytest.approx([sum(depth[i * 512:(i + 1) * 512]) / 512 for i in range(4)], abs=1e-6)
    # an empty window or no bins
    assert bam.coverage("chrA", 50, 50, 3) == [0.0, 0.0, 0.0] and bam.coverage("chrA", 0, 100, 0) == []
    # --- bam pileup and coverage equal the model on random reads ---
    bam, reads = random_bam
    assert len(reads) > 250
    for min_baseq, min_mapq in ((0, 0), (20, 0), (0, 30), (30, 60), (41, 0)):
        assert bam.pileup("chrA", 0, 2000, min_baseq, min_mapq) == model_pileup(reads, 0, 0, 2000, min_baseq, min_mapq), (min_baseq, min_mapq)
        assert bam.pileup("chrA", 700, 913, min_baseq, min_mapq) == model_pileup(reads, 0, 700, 913, min_baseq, min_mapq)
    # keyword form too
    assert bam.pileup("chrA", 0, 100, min_baseq=20, min_mapq=10) == model_pileup(reads, 0, 0, 100, 20, 10)
    depth = model_depth(reads, 0, 2000)
    assert bam.coverage("chrA", 0, 2000, 100) == pytest.approx([sum(depth[i * 20:(i + 1) * 20]) / 20 for i in range(100)], abs=1e-6)
    assert bam.coverage("chrA", 0, 1024, 2) == pytest.approx([sum(depth[0:512]) / 512, sum(depth[512:1024]) / 512], abs=1e-6)
    # the depth the pileup reports (A..T, N, deleted) is not the coverage: deleted bases are in the first, not in the second
    assert any(c[5] for c in bam.pileup("chrA", 0, 2000))
    bam, reads, _ = hand_bam   # on the one deleted stretch (220..225 of the "deletion" read): depth 1 in the pileup, coverage 0
    assert [sum(c[:6]) for c in bam.pileup("chrA", 218, 228)] == [1] * 10
    assert bam.coverage("chrA", 218, 228, 10) == [1.0, 1.0] + [0.0] * 5 + [1.0] * 3
    # --- variants planted snp at half is called and thresholds exclude it ---
    bam, reads, alt = snp_bam
    found = bam.variants("chrA", ref_a, min_depth=5, min_fraction=0.2)
    assert [v for v in found if v[0] in (120, 125, 130)] == [(120, "snp", ref_a[120], alt(120), 5, 10), (130, "snp", ref_a[130], alt(130), 3, 10)]
    assert not [v for v in found if v[0] == 125], "1 of 10 reads is 10 %: below the default 20 %"
    # the fraction: 50 % passes at 0.5, not at 0.6; 30 % passes at 0.3 and 0.2, not at 0.4
    at = lambda **kw: {v[0] for v in bam.variants("chrA", ref_a, **kw) if v[1] == "snp"}
    assert at(min_depth=5, min_fraction=0.5) == {120}
    assert at(min_depth=5, min_fraction=0.6) == set()
    assert at(min_depth=5, min_fraction=0.4) == {120}
    assert at(min_depth=5, min_fraction=0.05) == {120, 125, 130}
    # the depth: ten reads cover these bases, so 10 passes and 11 does not
    assert at(min_depth=10, min_fraction=0.5) == {120}
    assert at(min_depth=11, min_fraction=0.5) == set()
    # filters: with every base quality 40, min_baseq 41 leaves no depth at all
    snps = lambda found: [v for v in found if v[1] == "snp"]   # (the uncovered start and end are gaps: nothing near an end is left out)
    assert snps(bam.variants("chrA", ref_a, 1, 0.1, min_baseq=41)) == []
    assert snps(bam.variants("chrA", ref_a, 1, 0.1, min_mapq=61)) == []
    # all of it equals the model, every position
    brief = [(p, r, n, d) for p, k, r, a, n, d in bam.variants("chrA", ref_a, min_depth=1, min_fraction=0.1) if k == "snp"]
    assert brief == model_snps(reads, ref_a, 1, 0.1)
    # --- variants reference base is compared and reported correctly ---
    bam, _, alt = snp_bam
    # Hand a reference that has the other base at 120: now the five reads that carry `alt` agree with it and the other five disagree
    swapped = ref_a[:120] + alt(120) + ref_a[121:]
    v = [x for x in bam.variants("chrA", swapped, min_depth=5, min_fraction=0.5) if x[0] == 120]
    assert v == [(120, "snp", alt(120), ref_a[120], 5, 10)]
    # the reference in lower case is the same reference
    assert bam.variants("chrA", ref_a.lower(), 5, 0.2) == bam.variants("chrA", ref_a, 5, 0.2)
    # a reference N at the position is no SNP at all, and a read N is not an alternative base
    with_n = ref_a[:120] + "N" + ref_a[121:]
    assert not [x for x in bam.variants("chrA", with_n, 5, 0.5) if x[0] == 120]
    with pytest.raises(OSError):
        bam.variants("chrZ", ref_a)
    # --- variants deletions and insertions and the random reads ---
    bam, _, _ = hand_bam
    found = bam.variants("chrA", ref_a, min_depth=1, min_fraction=0.5)
    got = {(v[0], v[1]): v for v in found}
    # the deletion read: 5 deleted bases merged into one variant (220..225), the reference bases listed
    assert got[(220, "del")] == (220, "del", ref_a[220:225], "", 1, 1)
    # the insertion read: GGG before 320
    assert got[(320, "ins")] == (320, "ins", "", "GGG", 1, 1)
    # the reverse read's substitution at 45: one of the two reads covering it (50 %)
    snp45 = [v for v in found if v[0] == 45]
    assert len(snp45) == 1 and snp45[0][1:3] == ("snp", ref_a[45]) and snp45[0][4:] == (1, 2)
    # the soft-clipped T bases are not variants: no call before 100 from that read
    assert not [v for v in found if 95 <= v[0] < 100]
    # Random reads against the model (SNPs only; the order of equal alternatives is not specified so the alt is checked by count)
    bam2, reads = random_bam
    snps = [v for v in bam2.variants("chrA", ref_a, 5, 0.3, 10, 20) if v[1] == "snp"]
    assert [(p, r, n, d) for p, k, r, a, n, d in snps] == model_snps(reads, ref_a, 5, 0.3, 10, 20)
    counts = model_pileup(reads, 0, 0, 2000, 10, 20)
    assert all(counts[p]["ACGT".index(a)] == n for p, k, r, a, n, d in snps)
    # --- the colour of a pair: two reads that cover the same 100 bases (same start) are a normal pair, both of them ---
    import alignments
    pair = lambda strand, mate_reverse, start, mate: (start, start + 100, strand, 60, "", "", "", "", alignments.PAIRED | (alignments.MATE_REVERSE if mate_reverse else 0), mate, False, 100)
    colour = lambda *r: alignments.classify(pair(*r), (50, 500), alignments.COLOR_MODES[0])
    assert colour(1, True, 100, 100) == "normal" and colour(-1, False, 100, 100) == "normal"
    assert colour(-1, False, 100, 300) == "RL" and colour(1, True, 300, 100) == "RL" and colour(1, False, 100, 100) == "LL"


def test_12_02_bam_variants_leave_nothing_out_near_the_ends_and_read_the_origin_of_a_circle(tmp_path, ref_a):
    """Nothing is dropped for being near an end of the reference. Linear: uncovered ends are gaps and a clip at the very end is a break. Circular: reads
    that run over the origin (their clip continues the circle, even with a missing base) are not breaks; a clip that does not continue it is reported at
    the end; hard-clipped reads, whose bases cannot be compared, are reported and say so; reads that jump over the origin make one deletion through it
    (the uncovered stretch is that deletion, not a second finding); an uncovered start and end are one gap through the origin."""
    n, rng = len(ref_a), random.Random(5)
    other = lambda text: "".join(rng.choice([c for c in "ACGT" if c != b]) for b in text)   # bases that all differ from `text`

    def bam_of(name, reads):
        path = tmp_path / f"{name}.bam"
        write_bam(path, [("chrA", n)], reads)
        return core.Bam(str(path))

    view = lambda found: [(v[0], v[1], len(v[2]), v[3]) for v in found if v[1] in ("clip", "gap", "del")]
    tiles = [read(f"t{i}", p, [(100, "M")], ref_a[p:p + 100]) for i, p in enumerate(range(0, n - 99, 50))]   # (every base covered)
    # linear: reads over bases 100..199 and three clipped at the very end
    ends = [read(f"a{i}", 100, [(100, "M")], ref_a[100:200]) for i in range(10)] + [read(f"e{i}", 1950, [(50, "M"), (30, "S")], ref_a[1950:] + "A" * 30) for i in range(3)]
    got = bam_of("linear", ends).variants("chrA", ref_a, 3, 0.2, 0, 0, False)
    assert view(got) == [(0, "gap", 100, ""), (200, "gap", 1750, ""), (1999, "clip", 0, "")]
    # circular: three reads over the origin, as the primary piece and the supplementary one; the clip lacks a base (one missing in the read)
    clip = ref_a[:12] + ref_a[13:31]
    over = [read(f"p{i}", 1950, [(50, "M"), (30, "S")], ref_a[1950:] + clip) for i in range(3)] + \
           [read(f"s{i}", 0, [(50, "S"), (30, "M")], ref_a[1950:] + ref_a[:30], flag=2048) for i in range(3)]
    circle = bam_of("circle", tiles + over)
    assert view(circle.variants("chrA", ref_a, 3, 0.2, 0, 0, True)) == []
    assert [x[:2] for x in view(circle.variants("chrA", ref_a, 3, 0.2, 0, 0, False))] == [(0, "clip"), (1999, "clip")]   # a line has no origin: both are breaks
    # circular: the same three reads whose clip is something else: a break at the end
    junk = [read(f"j{i}", 1950, [(50, "M"), (30, "S")], ref_a[1950:] + other(ref_a[:30])) for i in range(3)]
    assert [x[:2] for x in view(bam_of("junk", tiles + junk).variants("chrA", ref_a, 3, 0.2, 0, 0, True))] == [(1999, "clip")]
    # circular: hard-clipped supplementary pieces have no bases to compare: reported at the start, with that said
    hard = [read(f"h{i}", 0, [(50, "H"), (30, "M")], ref_a[:30], flag=2048) for i in range(3)]
    noted = [v for v in bam_of("hard", tiles + hard).variants("chrA", ref_a, 3, 0.2, 0, 0, True) if v[1] == "clip"]
    assert [v[0] for v in noted] == [0] and "could not be checked" in noted[0][3]
    # circular: 80 bases (ref 1961..2000 and 1..40) missing from the sample: reads over the join are two pieces (clipped each side of it)
    sample = ref_a[40:1960]
    m, jump = len(sample), []
    for i, st in enumerate(range(0, m, 10)):
        seq, a = (sample + sample)[st:st + 100], min(100, m - st)
        if st + 100 <= m:
            jump.append(read(f"d{i}", 40 + st, [(100, "M")], seq))
        else:
            jump += [read(f"d{i}", 40 + st, [(a, "M"), (100 - a, "S")], seq), read(f"d{i}", 40, [(a, "S"), (100 - a, "M")], seq, flag=2048)]
    found = bam_of("jump", jump).variants("chrA", ref_a, 3, 0.2, 0, 0, True)
    assert [(v[0], v[1], v[2], v[3]) for v in found if v[1] in ("clip", "gap", "del")] == [(1960, "del", ref_a[1960:] + ref_a[:40], "across the origin")]
    # circular: nothing covers the first 100 or the last 100 bases: one gap through the origin, not two at the ends
    middle = [read(f"m{i}", p, [(100, "M")], ref_a[p:p + 100]) for i, p in enumerate(range(100, n - 199, 50))] + [read("last", n - 200, [(100, "M")], ref_a[n - 200:n - 100])]
    through = [v for v in bam_of("through", middle).variants("chrA", ref_a, 3, 0.2, 0, 0, True) if v[1] == "gap"]
    assert [(v[0], len(v[2]), v[3]) for v in through] == [(n - 100, 200, "across the origin")]


def test_12_05_a_clipped_end_is_told_in_words_for_the_details_of_a_read():
    import alignments
    assert alignments.clip_text((30, 0, False)) == "clipped 30 left"
    assert alignments.clip_text((0, 12, False)) == "clipped 12 right"
    assert alignments.clip_text((5, 7, True)) == "clipped 5 left, 7 right (hard)"
    assert alignments.clip_text((0, 0, False)) == "", "an unclipped read says nothing"
