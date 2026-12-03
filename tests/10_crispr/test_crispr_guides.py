"""CRISPR guide candidates, cuts, scores, other sites and the guide-site annotation."""

import os
import random
import re

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest
from Bio import SeqIO
import dnatelier_core as core
from dnatelier_core import Document
import cas9
import cut_sites as cs
import exports
from user_error import UserError
from editor import Editor, reverse_complement as rc

# Biopython warns about the width of the LOCUS line we write for short names; the parse itself is right.
pytestmark = pytest.mark.filterwarnings("ignore::Bio.BiopythonParserWarning")

SP = cs.NUCLEASES["SpCas9 (NGG, 20 nt)"]
SA = cas9.NUCLEASES["SaCas9 (NNGRRT, 21 nt)"]
A12 = cs.NUCLEASES["Cas12a (TTTV, 23 nt)"]
GUIDE = "GACTCGTACGTAGCATCGAT"   # 20 nt, 50 % GC, no GG or CC in it: no PAM of its own on either strand
GUIDE23 = GUIDE + "GCA"         # 23 nt for Cas12a
FILL = "ATATTATAATTATATATTAA"
rng = random.Random(7)


def at_dna(n):
    """Filler of A and T only: no G or C, so no PAM on either strand (the sites are the ones a test puts in)."""
    return "".join(rng.choice("AT") for _ in range(n))


def plain(html):
    """A tooltip as the reader sees it."""
    return re.sub(r"<[^>]+>", "", html.replace("<br>", "\n"))


def guide_doc(strand, nuclease=SP, circular=False, text=None):
    """A document with one guide site, as the Spacer Finder saves it."""
    site = text if text is not None else GUIDE + "TGG"
    if strand < 0:
        site = rc(site)
    seq = FILL * 3 + site + FILL * 3
    lead = len(FILL) * 3
    doc = Document.new_sequence("g", seq, circular)
    loc = f"{lead + 1}..{lead + len(site)}"
    note = f"{nuclease.name.split(' (')[0]} guide {site}; cuts 3 bp from the PAM"   # the readable note the Spacer Finder writes
    doc.add_features([("misc_feature", f"complement({loc})" if strand < 0 else loc,
                       [("label", "gRNA GACTCGTA"), ("note", note), (cs.CAS9_KEY, cs.cas9_qualifier(nuclease))])])
    return doc, lead, len(seq)


# ---- Cas9 / Cas12a guides ---------------------------------------------------------------------------------------------


def test_10_01_guide_candidates_cuts_and_scores():
    """Guides on both strands with their cut, in a stretch and across the origin of a circle; SaCas9's longer PAM;
    Cas12a's 5' PAM and staggered cut; the score is a checklist and the best guides come first."""
    # --- SpCas9 on both strands ---
    top = at_dna(40) + GUIDE + "TGG" + at_dna(40)
    (g,) = cas9.candidates(top, False, SP)
    assert (g.start, g.end, g.strand, g.guide, g.pam) == (40, 63, 1, GUIDE, "TGG")
    assert g.cut == 40 + 20 - 3, "Cas9 cuts 3 bp from the PAM, inside the protospacer"
    bottom = at_dna(40) + rc(GUIDE + "AGG") + at_dna(40)
    (r,) = cas9.candidates(bottom, False, SP)
    assert (r.start, r.end, r.strand, r.guide, r.pam) == (40, 63, -1, GUIDE, "AGG")
    assert r.cut == 40 + 3 + 3, "3 bp inside the protospacer, counted from the PAM on the left"
    assert bottom[r.start:r.end] == rc(r.guide + r.pam)

    # --- an offset stretch, a circle, and SaCas9 ---
    seq = at_dna(60) + GUIDE + "CGG" + at_dna(30)
    (g,) = cas9.candidates(seq[50:], False, SP, offset=50)
    assert g.start == 60 and g.guide == GUIDE, "a stretch is read at its place on the whole sequence"
    rotated = (GUIDE + "TGG")[12:] + at_dna(80) + (GUIDE + "TGG")[:12]
    (c,) = cas9.candidates(rotated, True, SP, wrap=True)
    assert c.guide == GUIDE and c.start == len(rotated) - 12 and c.end > len(rotated)
    assert not cas9.candidates(rotated, False, SP), "a line has no site across its ends"
    (s,) = [c for c in cas9.candidates(at_dna(30) + GUIDE + "A" + "ATGAAT" + at_dna(30), False, SA) if c.strand > 0]
    assert len(s.guide) == 21 and s.pam == "ATGAAT"
    assert not [c for c in cas9.candidates(at_dna(30) + GUIDE + "A" + "ATGCCT" + at_dna(30), False, SA) if c.strand > 0], "ATGCCT is no NNGRRT"

    # --- Cas12a: the PAM is on the 5' side and the two strands are cut in different places ---
    pad = "CA" * 25             # no T run, no AAA: no PAM of its own on either strand
    top = pad + "TTTA" + GUIDE23 + pad
    (g12,) = cas9.candidates(top, False, A12)
    assert (g12.start, g12.end, g12.strand, g12.guide, g12.pam) == (50, 77, 1, GUIDE23, "TTTA")
    assert (g12.cut, g12.bottom) == (50 + 4 + 18, 50 + 4 + 23), "the PAM's strand is cut after 18 bases, the other after 23"
    bottom12 = pad + rc("TTTC" + GUIDE23) + pad
    (r12,) = cas9.candidates(bottom12, False, A12)
    assert (r12.start, r12.end, r12.strand, r12.guide, r12.pam) == (50, 77, -1, GUIDE23, "TTTC")
    assert (r12.cut, r12.bottom) == (50, 55) and bottom12[r12.start:r12.end] == rc(r12.pam + r12.guide)
    assert [x.start for x in cas9.candidates(pad + "TTTT" + GUIDE23 + pad, False, A12)] == [51], "TTTT is no PAM; the TTTG after its first T is"
    assert "5′ overhang" in cas9.cut_text(A12, g12, len(top))
    assert "3 bp" in cas9.cut_text(SP, cas9.candidates(GUIDE + "TGG" + pad, False, SP)[0], 99)

    # --- the score is a plain checklist, and the best guides come first ---
    assert cas9.score_guide(GUIDE) == (100, [])
    s, notes = cas9.score_guide("ACGTACGTTTTTACGTACGA")
    assert s < 70 and any("TTTT" in n for n in notes)
    s, notes = cas9.score_guide("GGGGGGGGGGGGGGGGGGGG")
    assert s <= 45 and any("GC" in n for n in notes) and any("run" in n for n in notes)
    s, notes = cas9.score_guide("ATATATATATTATAATATAT")
    assert s <= 60 and any("GC" in n for n in notes)
    assert cas9.score_guide("ACGATCGTAGCTAGCTAGCA")[0] == 100
    found = cas9.candidates(at_dna(30) + GUIDE + "TGG" + at_dna(20) + "ACGTACGTTTTTACGTACGA" + "TGG" + at_dna(30), False, SP)
    assert [g.score for g in found] == sorted((g.score for g in found), reverse=True) and found[0].guide == GUIDE


def test_10_02_other_guide_sites_here_and_in_a_genome():
    """The other sites a guide has here and in a reference genome, counted by mismatches, with the verdict they give; the
    mismatches next to the PAM (the seed) are counted apart; the Rust search finds exactly what a plain Python one does;
    a guide the core cannot hold is refused and a site hidden by an N in the PAM is counted and warned about."""
    bend = lambda guide, positions: "".join("ACGT"["ACGT".index(c) - 1] if i in positions else c for i, c in enumerate(guide))
    near = bend(GUIDE, [2])               # one mismatch, far from the PAM
    far = bend(GUIDE, [0, 1, 5, 19])      # four mismatches, one next to the PAM
    seq = at_dna(30) + GUIDE + "TGG" + at_dna(30) + near + "AGG" + at_dna(30) + far + "CGG" + at_dna(30)
    (g,) = [x for x in cas9.candidates(seq, False, SP) if x.guide == GUIDE]
    (spec,) = cas9.scan(seq, False, "plasmid", [g], SP, 3, None)
    assert spec.here == [0, 1, 0, 0] and spec.genome is None, "one near site; the four-mismatch one is beyond 3"
    assert cas9.verdict(spec, g)[0] == "bad", "its one mismatch is far from the PAM: it is cut almost as well as the guide's own site"
    # A genome holding the guide twice (a perfect copy and one with two mismatches).
    two = bend(GUIDE, [3, 9])
    ref = Document.new_sequence("ref", at_dna(50) + GUIDE + "AGG" + at_dna(40) + two + "TGG" + at_dna(50), True)
    (spec,) = cas9.scan(seq, False, "plasmid", [g], SP, 3, ref)
    assert spec.genome == [1, 0, 1, 0] and spec.genome_name == "ref"
    # (bad because of the site here with one mismatch far from the PAM, and because the genome's perfect copy is another site, not the guide's own)
    assert cas9.verdict(spec, g)[0] == "bad" and "1 perfect site in ref" in cas9.verdict(spec, g)[1]
    # Two perfect copies in the genome, or another perfect site here, is bad.
    ref2 = Document.new_sequence("ref2", GUIDE + "AGG" + at_dna(30) + GUIDE + "CGG" + at_dna(30), False)
    (spec,) = cas9.scan(seq, False, "plasmid", [g], SP, 3, ref2)
    assert spec.genome[0] == 2 and cas9.verdict(spec, g)[0] == "bad"
    twice = at_dna(20) + GUIDE + "TGG" + at_dna(20) + GUIDE + "AGG" + at_dna(20)
    (g1, g2) = sorted(cas9.candidates(twice, False, SP), key=lambda x: x.start)
    (s1, s2) = cas9.scan(twice, False, "p", [g1, g2], SP, 3, None)
    assert s1.here[0] == 1 and s2.here[0] == 1 and cas9.verdict(s1, g1)[0] == "bad"
    # The genome is the sequence itself: it is not scanned twice.
    (spec,) = cas9.scan(seq, False, "plasmid", [g], SP, 3, Document.new_sequence("plasmid", seq, False))
    assert spec.genome is None and cas9.verdict(None, g)[0] == "info"
    # The guide's own site is not in the genome (a plasmid against its host): one perfect site there is another one, and bad.
    solo = at_dna(30) + GUIDE + "TGG" + at_dna(30)
    (g0,) = [x for x in cas9.candidates(solo, False, SP) if x.guide == GUIDE]
    ref1 = Document.new_sequence("host", at_dna(40) + GUIDE + "AGG" + at_dna(40), False)
    (spec,) = cas9.scan(solo, False, "plasmid", [g0], SP, 3, ref1)
    assert spec.genome == [1, 0, 0, 0] and cas9.verdict(spec, g0) == ("bad", "1 perfect site in host")
    # The genome holds the open sequence inside a longer record (either strand): its copy of the site is the guide's own, left out.
    for inside in (solo, rc(solo)):
        ref_in = Document.new_sequence("host", at_dna(40) + inside + at_dna(40), False)
        (spec,) = cas9.scan(solo, False, "plasmid", [g0], SP, 3, ref_in)
        assert spec.genome == [0, 0, 0, 0] and cas9.verdict(spec, g0)[0] == "ok"
        ref_in = Document.new_sequence("host", at_dna(40) + inside + at_dna(40) + GUIDE + "AGG" + at_dna(40), False)
        (spec,) = cas9.scan(solo, False, "plasmid", [g0], SP, 3, ref_in)
        assert spec.genome == [1, 0, 0, 0] and cas9.verdict(spec, g0) == ("bad", "1 perfect site in host")
    # The genome's copy differs from the open sequence (one base changed far from the site, or a circle cut at another place): the
    # site is still the guide's own, known by the bases around it; with other bases around it, it is another site.
    edited = solo[:5] + ("A" if solo[5] == "T" else "T") + solo[6:]
    circle = Document.new_sequence("host", solo[50:] + solo[:50], True)
    for ref_in in (Document.new_sequence("host", at_dna(40) + edited + at_dna(40), False), circle):
        (spec,) = cas9.scan(solo, ref_in.circular, "plasmid", [g0], SP, 3, ref_in)
        assert spec.genome == [0, 0, 0, 0] and cas9.verdict(spec, g0)[0] == "ok"
    # ... once: a genome that holds the place twice (the edited copy, then the same again) has one other perfect site, which is bad
    twice_in = Document.new_sequence("host", at_dna(40) + edited + at_dna(40) + edited + at_dna(40), False)
    (spec,) = cas9.scan(solo, False, "plasmid", [g0], SP, 3, twice_in)
    assert spec.genome == [1, 0, 0, 0] and cas9.verdict(spec, g0) == ("bad", "1 perfect site in host")
    # A Cas12a site is counted with its PAM before the protospacer.
    pad = "CA" * 25
    text = pad + "TTTA" + GUIDE23 + pad + "TTTC" + GUIDE23 + pad
    guides = cas9.candidates(text, False, A12)
    assert len(guides) == 2 and cas9.scan(text, False, "t", guides[:1], A12, 1)[0].here == [1, 0]

    # --- seed mismatches (the bases next to the PAM) ---
    assert cas9.seed_mismatches(1, 20) == 0, "base 0 is at the far end"
    assert cas9.seed_mismatches(1 << 19, 20) == 1, "base 19 touches the PAM"
    assert cas9.seed_mismatches((1 << 19) | (1 << 7) | 1, 20) == 1 and cas9.seed_mismatches((1 << 8) | (1 << 12), 20) == 2
    # a nuclease with its PAM first (Cas12a) counts the guide from the PAM: base 0 touches it
    assert cas9.seed_mismatches(1, 23, pam_first=True) == 1 and cas9.seed_mismatches(1 << 22, 23, pam_first=True) == 0
    assert cas9.seed_mismatches((1 << 11) | (1 << 12), 23, pam_first=True) == 1, "the seed is the 12 bases next to the PAM: 0 to 11"

    # --- the seed in the verdict: another site whose mismatches are all away from the PAM is cut almost as well as this one (one such
    # mismatch: bad); a mismatch in the seed, the 12 bases next to the PAM, makes it cut much less (still a warning, as before) ---
    def other_site(positions, pam="AGG"):
        text = at_dna(30) + GUIDE + "TGG" + at_dna(30) + bend(GUIDE, positions) + pam + at_dna(30)
        (mine,) = [x for x in cas9.candidates(text, False, SP) if x.guide == GUIDE]
        return cas9.scan(text, False, "p", [mine], SP, 3, None)[0], mine, text
    for positions, here, distal, level, words in [
            ([2], [0, 1, 0, 0], [0, 1, 0, 0], "bad", "1 site here with 1 mismatch away from the PAM (cut almost as well as this one)"),
            ([7], [0, 1, 0, 0], [0, 1, 0, 0], "bad", "1 site here with 1 mismatch away from the PAM (cut almost as well as this one)"),      # the last base outside the seed
            ([8], [0, 1, 0, 0], [0, 0, 0, 0], "warn", "1 similar site here (up to 2 mismatches)"),          # the first base of the seed
            ([19], [0, 1, 0, 0], [0, 0, 0, 0], "warn", "1 similar site here (up to 2 mismatches)"),         # touching the PAM
            ([0, 1], [0, 0, 1, 0], [0, 0, 1, 0], "warn", "1 similar site here (up to 2 mismatches, 1 with none next to the PAM)"),
            ([18, 19], [0, 0, 1, 0], [0, 0, 0, 0], "warn", "1 similar site here (up to 2 mismatches)"),
            ([3, 19], [0, 0, 1, 0], [0, 0, 0, 0], "warn", "1 similar site here (up to 2 mismatches)")]:   # one of each: not far from the PAM
        sp, mine, text = other_site(positions)
        assert (sp.here, sp.distal_here) == (here, distal), positions
        assert cas9.verdict(sp, mine) == (level, words), positions
    sp, mine, text = other_site([2])
    row = cas9.guide_row(SP, mine, sp, len(text))
    assert row["other_sites_here"] == [0, 1, 0, 0] and row["distal_sites_here"] == [0, 1, 0, 0] and row["mark"] == "bad"
    # the same in a genome, named in the verdict
    ref = Document.new_sequence("ref", at_dna(50) + bend(GUIDE, [2]) + "AGG" + at_dna(40) + bend(GUIDE, [19]) + "TGG" + at_dna(50), True)
    (sp,) = cas9.scan(seq, False, "plasmid", [g], SP, 3, ref)
    assert (sp.genome, sp.distal_genome) == ([0, 2, 0, 0], [0, 1, 0, 0])
    assert "1 site in ref with 1 mismatch away from the PAM" in cas9.verdict(sp, g)[1]
    assert "1 similar site in ref (up to 2 mismatches)" in cas9.verdict(sp, g)[1]
    # Cas12a counts from the PAM at the other end of the guide: a mismatch at its base 0 is in the seed, at its last base it is far
    pad = "CA" * 25
    for k, distal12 in ((0, [0, 0, 0]), (22, [0, 1, 0])):
        text = pad + "TTTA" + GUIDE23 + pad + "TTTC" + bend(GUIDE23, [k]) + pad
        first = min(cas9.candidates(text, False, A12), key=lambda x: x.start)
        sp = cas9.scan(text, False, "t", [first], A12, 2)[0]
        assert (sp.here, sp.distal_here) == ([0, 1, 0], distal12), f"Cas12a, mismatch at base {k}"

    # --- the Rust search matches a plain Python one ---
    seq = "".join(rng.choice("ACGT") for _ in range(4000))
    for i in (100, 1000, 2500):   # a PAM after each guide: every guide has its own site at least
        seq = seq[:i + 21] + "GG" + seq[i + 23:]
    guides = [seq[i:i + 20] for i in (100, 1000, 2500)]
    for guide, found in zip(guides, core.find_guide_sites(seq, False, guides, "NGG", 2)[0]):
        expect = set()
        for strand, s in ((1, seq), (-1, rc(seq))):
            for i in range(len(s) - 22):
                if s[i + 21:i + 23] == "GG" and sum(a != b for a, b in zip(s[i:i + 20], guide)) <= 2:
                    expect.add((i if strand > 0 else len(seq) - i - 23, strand))
        assert expect and {(h[0], h[2]) for h in found} == expect

    # --- a guide the core cannot hold is refused (not "no sites"); an N in the DNA at the PAM is counted and warned about ---
    with pytest.raises(UserError, match="1 to 64"):
        cas9.scan(seq, False, "t", [g._replace(guide="A" * 65)], SP, 1)
    site = "ACGTTGCAAGTCCATGCATG"
    text = "T" * 10 + site + "AGG" + "C" * 10 + site + "ANG" + "C" * 10
    mine = next(g for g in cas9.candidates(text, False, SP) if g.guide == site and g.strand == 1)
    (spec,) = cas9.scan(text, False, "t", [mine], SP, 1)
    assert (spec.here, spec.skipped) == ([0, 0], 1) and cas9.verdict(spec, mine)[0] == "warn"


def test_10_03_a_saved_guide_site_is_read_back_and_round_trips_in_the_file(tmp_path):
    """What the feature of a saved guide says (protospacer, PAM, cut, on both strands, Cas12a's two cuts, across the
    origin), the qualifier value read back, the file it makes (byte for byte, a plain misc_feature to other readers, the
    old key of the program's former name) and the exports that leave the program's own qualifier out."""
    # --- Cas9 on both strands: protospacer, PAM and the blunt cut ---
    for strand in (1, -1):
        doc, lead, n = guide_doc(strand)
        (f,) = [f for f in doc.features() if f.kind == "misc_feature"]
        layout = cs.feature_layout(f, n)
        t = plain(cs.cas9_tip(layout, doc.sequence, n, "gRNA GACTCGTA"))
        assert f"5′-{GUIDE}-3′" in t and "PAM TGG (NGG)" in t and "SpCas9" in t, f"strand {strand}"
        assert "blunt cut" in t and "3 bp from the PAM" in t, f"strand {strand}"
        cut = lead + 20 - 3 if strand > 0 else lead + 3 + 3   # the gap, as the Spacer Finder computes it
        assert f"after base {cut} on both strands" in t and cs.cut_places(SP, lead, strand) == (cut, cut)
        assert layout.gaps == [cut]
        if strand > 0:   # PAM on the right for the top strand, on the left for the bottom
            assert layout.proto == [(lead, lead + 20)] and layout.pam == [(lead + 20, lead + 23)]
        else:
            assert layout.pam == [(lead, lead + 3)] and layout.proto == [(lead + 3, lead + 23)]

    # --- Cas12a has two cuts ---
    doc, lead, n = guide_doc(1, A12, text="TTTA" + "GACTCGTACGTAGCATCGATAGC")
    (f,) = [f for f in doc.features() if f.kind == "misc_feature"]
    t = plain(cs.cas9_tip(cs.feature_layout(f, n), doc.sequence, n, "g"))
    assert "Cas12a" in t and "PAM TTTA (TTTV)" in t and "5 nt 5′ overhang" in t
    assert f"after base {lead + 4 + 18} on the top strand and after base {lead + 4 + 23} on the bottom strand" in t

    # --- a guide site across the origin of a circle ---
    site = GUIDE + "TGG"
    seq = site[10:] + "ATATTATAATTATATATTAA" * 2 + site[:10]   # starts 13 bases before the end and goes on at the start
    n = len(seq)
    doc = Document.new_sequence("c", seq, True)
    doc.add_features([("misc_feature", f"join({n - 10 + 1}..{n},1..13)", [("label", "x"), (cs.CAS9_KEY, cs.cas9_qualifier(SP))])])
    (f,) = [f for f in doc.features() if f.kind == "misc_feature"]
    layout = cs.feature_layout(f, n)
    assert layout.proto_cells[0] == n - 10 and layout.proto_cells[-1] == 9, "protospacer runs from the end across the origin"
    assert plain(cs.cas9_tip(layout, doc.sequence, n)).count(GUIDE) == 1

    # --- the qualifier is read back, a damaged one is ignored, and the finder and the view agree on the cut ---
    for nuc in cs.NUCLEASES.values():
        assert cs.parse_cas9(cs.cas9_qualifier(nuc)) == nuc
    assert cs.parse_cas9("nonsense") is None and cs.parse_cas9("name=X;pam=NGG") is None and cs.parse_cas9("") is None
    seq = FILL * 3 + GUIDE + "TGG" + FILL
    (g,) = [g for g in cas9.candidates(seq, False, SP) if g.strand > 0]
    assert cs.cas9_layout(SP, [(g.start + i) % len(seq) for i in range(23)], 1, len(seq)).gaps == [g.cut]
    (r,) = [g for g in cas9.candidates(rc(seq), False, SP) if g.strand < 0]
    assert cs.cas9_layout(SP, [r.start + i for i in range(23)], -1, len(seq)).gaps == [r.cut]

    # --- the file: byte for byte, and a plain misc_feature to another reader ---
    tmp = tmp_path
    doc, lead, n = guide_doc(1)
    p1, p2 = tmp / "a.gb", tmp / "b.gb"
    doc.save_genbank(str(p1))
    back = Document(str(p1))
    back.save_genbank(str(p2))
    assert p1.read_bytes() == p2.read_bytes(), "load and save again must not change the file"
    (f,) = [f for f in back.features() if f.kind == "misc_feature"]
    layout = cs.feature_layout(f, back.length)
    assert layout is not None and layout.gaps == [lead + 20 - 3]
    assert "".join(back.sequence(a, b) for a, b in layout.proto) == GUIDE
    assert "".join(back.sequence(a, b) for a, b in layout.pam) == "TGG"
    with open(p1, encoding="utf-8") as fh:
        rec = SeqIO.read(fh, "genbank")
    (feat,) = [x for x in rec.features if x.type == "misc_feature"]
    assert feat.qualifiers["label"] == ["gRNA GACTCGTA"] and feat.qualifiers[cs.CAS9_KEY] == [cs.cas9_qualifier(SP)]
    assert GUIDE in feat.qualifiers["note"][0], "the note another reader sees spells the guide out"
    assert int(feat.location.start) == lead and feat.location.strand == 1
    text = p1.read_text(encoding="utf-8")
    assert f'/{cs.CAS9_KEY}="{cs.cas9_qualifier(SP)}"' in text and "OpenGenEdit" not in text, "new files carry the new key"
    assert all(len(line) <= 80 for line in text.splitlines())
    # a reverse-strand guide keeps its strand in the file
    rpath = tmp / "r.gb"
    rdoc, rlead, _ = guide_doc(-1)
    rdoc.save_genbank(str(rpath))
    with open(rpath, encoding="utf-8") as fh:
        (feat,) = [x for x in SeqIO.read(fh, "genbank").features if x.type == "misc_feature"]
    assert feat.location.strand == -1 and int(feat.location.start) == rlead
    assert cs.feature_layout([f for f in Document(str(rpath)).features() if f.kind == "misc_feature"][0],
                             len(rdoc.sequence(0, None))).pam == [(rlead, rlead + 3)]

    # --- a guide saved under an earlier name of the program is read as today's key and saved so; exports leave the key out ---
    for old_key in ("OpenDNA_cas9", "OpenGenEdit_cas9"):
        old = tmp / "old.gb"
        old.write_text(text.replace(f"/{cs.CAS9_KEY}=", f"/{old_key}="), encoding="utf-8")
        assert old_key in old.read_text(encoding="utf-8")
        old_ed = Editor(Document(str(old)), old)
        (f,) = [f for f in old_ed.features if f.kind == "misc_feature"]
        assert [k for k, _ in f.qualifiers if k.endswith("_cas9")] == [cs.CAS9_KEY], "the old key is read as today's"
        layout = cs.feature_layout(f, old_ed.length)
        assert layout is not None and layout.gaps == [lead + 20 - 3]
        assert "_cas9" not in exports.tbl_text(old_ed) and "_cas9" not in exports.gff3_text(old_ed)
        old_ed.doc.save_genbank(str(old))
        assert old_key not in old.read_text(encoding="utf-8") and f"/{cs.CAS9_KEY}=" in old.read_text(encoding="utf-8")
    new_ed = Editor(back, p1)
    assert cs.CAS9_KEY not in exports.tbl_text(new_ed) and cs.CAS9_KEY not in exports.gff3_text(new_ed)
    assert GUIDE in exports.tbl_text(new_ed), "the plain note stays"
