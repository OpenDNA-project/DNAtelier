"""Assembly engines: Gibson, Golden Gate, restriction / ligation and recombineering. The products are checked base for base,
with the features and primers they must carry; no window, panel or drawing is involved."""

import os
import random
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest
from dnatelier_core import Document
import assembly as A
from editor import primer_sequence
import overhangs as OH
import units
import recombineering as R

rng = random.Random(1)
rc = A.rc


# ---- fragments made of random bases -----------------------------------------------------------------------------------


def dna(n):
    """Random bases without a BsaI / BsmBI site on either strand (a test adds the ones it wants)."""
    while True:
        s = "".join(rng.choice("ACGT") for _ in range(n))
        if not any(site in s for site in ("GGTCTC", "GAGACC", "CGTCTC", "GAGACG")):
            return s


def random_dna(n, seed):
    r = random.Random(seed)
    return "".join(r.choice("ACGT") for _ in range(n))


def frag(name, seq, features=(), **kw):
    doc = Document.new_sequence(name, seq)
    if features:
        doc.add_features([(k, loc, [("label", lab)]) for k, loc, lab in features])
    return A.Frag(name, doc, **kw)


def frags():
    return [frag("A", dna(300)), frag("B", dna(400)), frag("C", dna(250))]


def frags_like(done):
    """Plain copies of fragments that already have primers (their cores)."""
    return [A.Frag(f.name, f.core, vector=f.vector) for f in done]


def vector_seq(tail=1396):
    """A destination vector: the two sites face away from the backbone, and its own end bases (what the first and last
    insert must overhang with) are two good overhangs, GGAG and TCGC."""
    return dna(296) + "GGAG" + "T" + "GAGACC" + dna(120) + "GGTCTC" + "A" + "TCGC" + dna(tail)


def vector_frag():
    return A.Frag("vec", Document.new_sequence("vec", vector_seq(), True), vector=True)


def find_check(d, name):
    return next(c for c in d.checks if c[0] == name)


def find_text(d, name):
    return next(t for n, _, t in d.checks if n == name)


def rotation_of(a, b):
    return len(a) == len(b) and a in b + b


def joined_bases(d, j):
    """What the product holds at the junction's position (reading on round a circle)."""
    p, n = d.product(), len(d.product())
    return "".join(p[q % n] for q in range(j.pos, j.pos + len(j.seq)))


def gg_fragment(name, left, core, right, spacer="a", pad="tt"):
    """A PCR product the way Golden Gate wants it: site + spacer + overhang, the core, overhang + spacer + site."""
    return frag(name, pad + "GGTCTC" + spacer + left + core + right + spacer.replace("a", "t") + "GAGACC" + pad)


def ring(overhangs, cores=None):
    n = len(overhangs)
    cores = cores or [dna(250) for _ in range(n)]
    return [gg_fragment(f"g{i}", overhangs[i], cores[i], overhangs[(i + 1) % n]) for i in range(n)]


# ---- helpers shared by the tests below --------------------------------------------------


def piece(name, seq, features=()):
    doc = Document.new_sequence(name, seq)
    if features:
        doc.add_features([(k, loc, [("label", lab)]) for k, loc, lab in features])
    return A.Frag(name, doc)

# ---- every ORF keeps its own bases ---------------------------------------------------------------------------------------
# A scientist cuts ORFs out of genes and assembles them. Wherever a neighbour supplies the bases of a junction (a Gibson
# overlap, a Golden Gate overhang), the product must still annotate each ORF over all of its bases: a CDS that starts
# or ends a few bases late reads another frame, and the protein is wrong.

STOPS = {"TAA", "TAG", "TGA"}
SENSE = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a + b + c not in STOPS]


def orf_frag(name, codons, seed, strand=1):
    """A fragment that is one ORF (ATG, sense codons, TAA) with its CDS annotated over all of it, the way an ORF is cut out
    of a gene. Fixed by `seed`; no BsaI / BsmBI site on either strand, so every method accepts it. Returns (fragment, the
    ORF's bases as designed)."""
    r = random.Random(seed)
    while True:
        orf = "ATG" + "".join(r.choice(SENSE) for _ in range(codons)) + "TAA"
        if not any(site in orf for site in ("GGTCTC", "GAGACC", "CGTCTC", "GAGACG")):
            break
    doc = Document.new_sequence(name, orf if strand > 0 else rc(orf))
    where = f"1..{len(orf)}" if strand > 0 else f"complement(1..{len(orf)})"
    doc.add_features([("CDS", where, [("label", f"{name} ORF"), ("codon_start", "1")])])
    return A.Frag(name, doc), orf


def three_orfs(seed=0, codons=(90, 110, 100), strands=(1, 1, 1)):
    """Fragments A, B, C, each one ORF, and the ORFs they must keep: {CDS label: bases}."""
    made = [orf_frag(name, n, seed * 10 + i, s) for i, (name, n, s) in enumerate(zip("ABC", codons, strands))]
    return [f for f, _ in made], {f.name + " ORF": orf for f, orf in made}


def read_cds(doc, feature):
    """The bases a feature reads: its parts in order, reverse-complemented on the minus strand. Taken from the sequence and
    the base ranges, not from the location text, so it does not depend on how the location is written."""
    bases = units.read_dna(doc, feature).upper()   # (a feature across the origin is one range past the length: read across it)
    return rc(bases) if feature.strand < 0 else bases


def assert_orfs_intact(product, orfs):
    """Every ORF is annotated in the product over exactly the bases it was designed with, so it still translates."""
    from Bio.Seq import Seq
    cds = {f.label: f for f in product.features() if f.kind == "CDS"}
    for label, bases in orfs.items():
        assert label in cds, f"{label} is gone from the product"
        reads = read_cds(product, cds[label])
        assert reads == bases, f"{label} reads {len(reads)} bases in the product instead of {len(bases)}"
        assert dict(cds[label].qualifiers).get("codon_start") == "1", f"{label} lost its reading frame"
        protein = str(Seq(reads).translate())
        assert protein[0] == "M" and protein.endswith("*") and "*" not in protein[:-1], f"{label} does not translate as an ORF"

# ---- restriction / ligation ------------------------------------------------------------------------------------------

SITES = {"EcoRI": "GAATTC", "BamHI": "GGATCC", "BglII": "AGATCT", "XhoI": "CTCGAG", "EcoRV": "GATATC", "SmaI": "CCCGGG", "PstI": "CTGCAG",
         "NsiI": "ATGCAT", "HindIII": "AAGCTT"}


def clean(n):
    """Random bases with none of the sites these tests cut with, on either strand."""
    while True:
        s = dna(n)
        if not any(site in s or rc(site) in s for site in SITES.values()):
            return s


def ligation(vector, insert, enzymes, features=(), insert_features=()):
    """The fragments (a circular vector cut as a ring, a linear insert) and their design with the two enzymes."""
    v = frag("vec", vector, features, vector=True)
    v.doc.circular = True
    i = frag("ins", insert, insert_features)
    return [v, i], A.analyse([v, i], 2, True, enzymes=enzymes)


def directional():
    """A vector with an EcoRI and a BamHI site 20 bases apart, and an insert cut from EcoRI to BamHI."""
    vec = clean(300) + "GAATTC" + clean(20) + "GGATCC" + clean(400)
    mid = clean(200)
    return vec, clean(5) + "GAATTC" + mid + "GGATCC" + clean(5), mid


# ---- Gibson -------------------------------------------------------------------------------------------------------------


def test_09_01_fragment_and_gibson_products():
    """A fragment is a PCR product that flips with its primers; Gibson reports ends that do not fit, fixes them with new
    primers, uses homology the fragments already share, flags a repeated or short one, and every junction sits in the
    product where it says it does."""
    # --- a fragment is a PCR product and flips with its primers ---
    template = dna(600)
    doc = Document.new_sequence("t", template)
    fwd = ("F", "GGGGCC" + template[100:122], 22)
    rev = ("R", "TTTAAA" + rc(template[300:322]), 22)
    f = A.Frag("x", doc, 100, 322, fwd, rev)
    assert f.seq == "GGGGCC" + template[100:322] + rc("TTTAAA") and f.tails == (6, 6)
    assert f.core_seq == template[100:322]
    before, tails = f.seq, f.tails
    f.flip()
    assert f.seq == rc(before) and f.tails == tails and f.flipped
    assert f.fwd[0] == "R" and f.rev[0] == "F", "the primers swap roles when the fragment is reverse-complemented"
    f.flip()
    assert f.seq == before

    # --- ends that do not fit, then new primers ---
    f = frags()
    d = A.analyse(f, 0, True)
    assert [j.kind for j in d.joints] == ["none"] * 3 and not d.ok
    assert find_check(d, "Circle closes")[1] == "bad" and "no homology" in d.problems[0]
    assert A.auto_primers(f, 0, True) == 3
    d = A.analyse(f, 0, True)
    assert d.ok and [(j.left, j.right) for j in d.joints] == [("A", "B"), ("B", "C"), ("C", "A")]
    assert all(20 <= len(j.seq) <= 40 and A.joint_tm(j.seq) >= 52 for j in d.joints)
    assert len(d.rows) == 6 and len(d.product()) == 950
    # The very product the older designer built from the plain fragments (same bases, same loop).
    assert rotation_of(d.product(), A.design_gibson(frags_like(f), True).product())
    assert find_check(d, "Circle closes")[1] == "ok"

    # --- homology the fragments already share, and its uniqueness ---
    shared = dna(30)
    d = A.analyse([frag("a", dna(200) + shared), frag("b", shared + dna(300))], 0, False)
    assert d.ok and d.joints[0].kind == "existing overlap" and len(d.joints[0].seq) >= 30 and len(d.product()) == 530
    # The same bases twice in the product: the ends could join in the wrong place, a red error.
    twice = A.analyse([frag("a", dna(200) + shared), frag("b", shared + dna(100) + shared + dna(100))], 0, False)
    assert find_check(twice, "Homology unique (a → b)")[1] == "bad" and not twice.ok
    # Short homology still fits but is flagged.
    short = A.analyse([frag("a", dna(200) + shared[:16]), frag("b", shared[:16] + dna(300))], 0, False)
    assert short.joints[0].kind == "existing overlap" and find_check(short, "Homology (a → b)")[1] == "warn"
    # An overlap the two fragments already share is used as it is up to MAX_EXISTING (100), the length the analysis reads as existing
    # too (a 100-base one had a second overlap added to it by the design, then was reported as already there).
    own = random.Random(80)   # (bases of its own: the tests below draw from the shared generator)
    bases = lambda n: "".join(own.choice("ACGT") for _ in range(n))
    long_one = bases(A.MAX_EXISTING)
    pair = [frag("a", bases(200) + long_one), frag("b", long_one + bases(300))]
    g = A.design_gibson(pair, False)
    assert g.junctions == ["a → b: existing 100 bp overlap, no tail"] and len(g.product()) == 600
    assert len(A.analyse_gibson(pair, False).joints[0].seq) == 100, "the analysis reads the same overlap as existing"

    # --- every junction sits where it says in the product ---
    f = frags()
    A.auto_primers(f, 0, True)
    designs = {"gibson circular": A.analyse(f, 0, True), "gibson linear": A.analyse(f, 0, False)}
    g = [vector_frag(), frag("B", dna(500)), frag("C", dna(300))]
    A.auto_primers(g, 1, True)
    designs["golden gate"] = A.analyse(g, 1, True)
    for name, d in designs.items():
        for j in d.joints:
            if j.kind != "none":
                assert joined_bases(d, j) == j.seq, f"{name}: {j.left} → {j.right}"
    for j in designs["golden gate"].joints:
        assert (j.a[0], j.a[1], j.b[0], j.b[1]) == (j.pos, j.pos + 4, j.pos, j.pos + 4)


# ---- Golden Gate ---------------------------------------------------------------------------------------------------------


def test_09_02_golden_gate_products_and_overhang_checks():
    """Golden Gate: a vector and its inserts become one circle, the overhang each end really carries is read, poor overhang
    choices are judged, and the paper's validated set passes every check."""
    # --- vector and inserts become one circle ---
    f = [vector_frag(), frag("ins", dna(700)), frag("term", dna(220))]
    d = A.analyse(f, 1, True, "BsaI")
    assert [j.kind for j in d.joints] == ["none"] * 3 and not d.ok
    assert A.auto_primers(f, 1, True, "BsaI") == 2, "the vector is cut, not amplified"
    d = A.analyse(f, 1, True, "BsaI")
    assert d.ok and len(d.rows) == 4 and all(len(j.seq) == 4 for j in d.joints)
    assert len({j.seq for j in d.joints}) == 3
    assert rotation_of(d.product(), A.design_golden_gate(frags_like(f), True, "BsaI").product())
    # the closing junction of a circle: the first fragment's forward primer carries the overhang it shares with the last one (it once did not)
    gg = A.design_golden_gate([frag("g0", dna(400)), frag("g1", dna(400)), frag("g2", dna(400))], True, "BsaI")
    assert "ggtctca" + gg.joints[-1].seq[:3].lower() in dict((row[0], row[1]) for row in gg.rows)["g0-F"].lower()
    assert all(dict((s, lv) for s, lv, _ in d.jchecks[j])["unique"] == "ok" for j in range(3))
    assert find_check(d, "BsaI sites left in product")[1] == "ok"
    # Reverse-complement the insert: its ends no longer fit until it gets new primers.
    f[1].flip()
    assert not A.analyse(f, 1, True, "BsaI").ok
    A.auto_primers(f, 1, True, "BsaI")
    assert A.analyse(f, 1, True, "BsaI").ok
    # A site made where two fragments meet (GG | TCTC) must not end up whole in a primer's tail: the overhang moves off it
    at_only = random.Random(5)
    meet = [frag(n, "".join(at_only.choice("AT") for _ in range(300)) + e) for n, e in (("m0", "GG"), ("m1", "TCTC"))]
    meet[1] = frag("m1", "TCTC" + "".join(at_only.choice("AT") for _ in range(300)))
    for circular in (False, True):
        A.auto_primers(meet, 1, circular, "BsaI")
        d = A.analyse(meet, 1, circular, "BsaI")
        assert find_check(d, "BsaI sites in m1")[1] == "ok" and find_check(d, "BsaI sites in m0")[1] == "ok" and d.ok
    # A destination vector needs exactly two sites, facing away from the backbone.
    with pytest.raises(ValueError, match="needs exactly 2"):
        A.analyse([A.Frag("v", Document.new_sequence("v", dna(500), True), vector=True), frag("x", dna(100))], 1, True)
    same_way = "GGTCTCA" + dna(300) + "GGTCTCA" + dna(500)
    with pytest.raises(ValueError, match="point the same way"):
        A.analyse([A.Frag("v", Document.new_sequence("v", same_way, True), vector=True), frag("x", dna(100))], 1, True)

    # --- the overhang each end really carries ---
    ov = ["GGAG", "TCGC", "CAGT"]            # three of the paper's validated overhangs
    d = A.analyse(ring(ov), 1, True, "BsaI")
    assert d.ok and [j.seq for j in d.joints] == ov[1:] + ov[:1]
    assert len(d.product()) == 3 * (4 + 250), "each piece is its left overhang + core; the right overhang is the next piece's"
    assert all(dict((s, lv) for s, lv, _ in d.jchecks[j])["validated"] == "ok" for j in range(3))
    assert not [c for c in d.checks if c[1] in ("bad", "warn")]
    # Two ends that disagree: not joined, and it says which bases.
    bad = ring(ov)
    bad[1] = gg_fragment("g1", "TCGA", dna(250), "CAGT")
    d = A.analyse(bad, 1, True, "BsaI")
    assert d.joints[0].kind == "none" and "TCGC" in d.problems[0] and "TCGA" in d.problems[0] and not d.ok
    # An end with no site.
    nosite = ring(ov)
    nosite[2] = frag("g2", "CAGT" + dna(250) + "GGAG")
    d = A.analyse(nosite, 1, True, "BsaI")
    assert "no BsaI site" in d.problems[1] and not d.ok
    # A site whose cut falls off the end is not "no site": it says how far, and the junction still fails.
    clipped = ring(ov)
    clipped[2] = frag("g2", "CAGT" + dna(250) + "GGAG" + "ttt" + "GGTCTC" + "a")
    d = A.analyse(clipped, 1, True, "BsaI")
    assert "BsaI site at" in d.problems[1] and "too close to the end" in d.problems[1] and "add at least 4 bases after it" in d.problems[1]
    assert "no BsaI site" not in d.problems[1] and d.joints[1].kind == "none" and not d.ok
    # A site inside the fragment is a red error naming it.
    inner = ring(ov, [dna(120) + "GGTCTC" + dna(120), dna(250), dna(250)])
    d = A.analyse(inner, 1, True, "BsaI")
    assert find_check(d, "BsaI sites in g0")[1] == "bad" and not d.ok
    # ... and names it by where the site is (it gave where the enzyme cuts, 7 bases further on)
    import re
    a, b = (int(x.replace(",", "")) for x in re.search(r"site at ([\d,]+)–([\d,]+) ", find_check(d, "BsaI sites in g0")[2]).groups())
    assert inner[0].seq[a - 1:b] == "GGTCTC" and 100 < a < len(inner[0].seq) - 100
    own = random.Random(81)
    bases = lambda n: "".join(own.choice("AT") for _ in range(n))   # (no BsaI site can be in it)
    plain = A.design_golden_gate([frag("x", bases(100) + "GAGACC" + bases(100)), frag("y", bases(300))], False, "BsaI")
    assert find_check(plain, "BsaI sites in x")[2] == "internal site at 101–106 (domesticate: mutate them)"
    assert find_check(plain, "BsaI sites left in product")[1] == "warn" and "at " in find_check(plain, "BsaI sites left in product")[2]

    # --- poor overhang choices ---
    def chips(ov):
        d = A.analyse(ring(ov), 1, True, "BsaI")
        return {(short, level) for cs in d.jchecks.values() for short, level, _ in cs}
    assert ("unique", "bad") in chips(["GGAG", "GGAG", "TCGC"])
    assert ("not palindromic", "bad") in chips(["GATC", "TCGC", "CAGT"])
    assert ("not palindromic", "bad") not in chips(["GGTT", "TCGC", "CAGT"])
    close = chips(["GGTT", "GGTA", "TCGC"])
    assert ("orthogonal", "warn") in close and ("validated", "info") in close
    assert ("GC mix", "warn") in chips(["AAAA", "TCGC", "CAGT"])
    assert ("orthogonal", "bad") in chips(["CAGT", "ACTG", "TCGC"]), "a reverse complement is certain to cross-ligate"
    assert not [c for c in chips(["GGAG", "TCGC", "CAGT"]) if c[1] in ("bad", "warn")]

    # --- the paper's overhang sets ---
    assert len(OH.VALIDATED) == 25 == len(set(OH.VALIDATED)) and all(len(o) == 4 for o in OH.VALIDATED)
    # the published set passes by design (the paper's data beats the one-base-apart rule); the rule still flags what is not published
    one_apart = [(a, b) for a in OH.VALIDATED for b in OH.VALIDATED if a < b and OH.mismatches(a, b)[0] == 1]
    assert one_apart and all(OH.pair_risk(a, b) is None for a, b in one_apart), "published pairs one base apart are allowed"
    assert OH.pair_risk("ACCA", "ACCT") == "warn" and OH.pair_risk("GGAG", "GGAT") == "warn", "not both published: flagged"
    assert OH.pair_risk("GGAG", "CTCC") == "bad" and OH.pair_risk("GGAG", "GGAA") == "warn"
    assert {s: lv for s, lv, _ in OH.junction_checks("GGAG", ["TCGC", "CAGT"])} == {
        "unique": "ok", "not palindromic": "ok", "orthogonal": "ok", "GC mix": "ok", "validated": "ok"}
    assert {s: lv for s, lv, _ in OH.junction_checks("GGAA", ["GGAG"])}["orthogonal"] == "warn"
    # The designer prefers the validated overhangs, and never repeats one.
    assert A.pick_overhangs([[(0, "ACCA"), (1, "GGAG")]], [None], 4) == [(1, "GGAG")]
    assert A.pick_overhangs([[(0, "GGAG")], [(0, "GGAG"), (1, "TCGC")]], [None, None], 4) == [(0, "GGAG"), (1, "TCGC")]


def test_09_03_products_keep_every_orf_on_its_own_bases():
    """Whatever supplies the bases of a junction, every ORF is still annotated over all of its bases: Gibson (linear and
    circular, every frame offset), Golden Gate (the overhang eats into an end), an ORF on the minus strand and
    one that starts inside an overlap the fragments already share."""
    # --- Gibson with new primers: half of the overlap sits on the neighbour (overlaps of 20 to 25 bases: every frame offset) ---
    for overlap in range(20, 26):
        f, orfs = three_orfs()
        A.auto_primers(f, 0, False, min_ov=overlap, max_ov=overlap)
        d = A.analyse(f, 0, False)
        assert [j.kind for j in d.joints] == ["existing overlap"] * 2 and len(d.product()) == sum(map(len, d.seqs)) - 2 * overlap
        assert_orfs_intact(A.simulate(f, d), orfs)
        # the same, closing the circle: the junction over the origin too
        f, orfs = three_orfs()
        A.auto_primers(f, 0, True, min_ov=overlap, max_ov=overlap)
        d = A.analyse(f, 0, True)
        assert [j.kind for j in d.joints] == ["existing overlap"] * 3 and len(d.product()) == sum(map(len, d.seqs)) - 3 * overlap
        product = A.simulate(f, d)
        assert product.circular
        assert_orfs_intact(product, orfs)

    # --- Golden Gate: the overhang is picked where it scores best, taking 0 to 4 bases off the end of an ORF ---
    for seed in range(6):
        f, orfs = three_orfs(seed)
        g = [vector_frag()] + f
        A.auto_primers(g, 1, True)
        d = A.analyse(g, 1, True)
        assert [j.kind for j in d.joints] == ["overhang"] * 4
        product = A.simulate(g, d)
        assert product.circular
        assert_orfs_intact(product, orfs)

    # --- an ORF on the minus strand: its start sits at the fragment's right end, its stop at the left end ---
    for method, circular in ((0, False), (0, True), (1, True)):
        f, orfs = three_orfs(strands=(1, -1, 1))
        g = ([vector_frag()] if method else []) + f
        A.auto_primers(g, method, circular)
        d = A.analyse(g, method, circular)
        assert all(j.kind != "none" for j in d.joints)
        assert_orfs_intact(A.simulate(g, d), orfs)

    # --- an ORF that starts inside an overlap the fragments already share (unannotated on the left fragment) ---
    (a, orf_a), (b, orf_b), (c, orf_c) = [orf_frag(name, n, 40 + n) for name, n in zip("ABC", (60, 70, 80))]
    for frag_, orf, nxt in ((a, orf_a, orf_b), (b, orf_b, orf_c)):
        doc = Document.new_sequence(frag_.name, orf + nxt[:30])
        doc.add_features([("CDS", f"1..{len(orf)}", [("label", f"{frag_.name} ORF"), ("codon_start", "1")])])
        frag_.src, frag_.end = doc, doc.length
        frag_.rebuild()
    d = A.analyse([a, b, c], 0, False)
    assert [j.kind for j in d.joints] == ["existing overlap"] * 2 and all(len(j.seq) == 30 for j in d.joints)
    assert_orfs_intact(A.simulate([a, b, c], d), {"A ORF": orf_a, "B ORF": orf_b, "C ORF": orf_c})


def test_09_04_the_product_carries_the_features_and_the_primers_of_its_fragments():
    """The simulated product keeps every feature once (an overlap's annotation included), carries each primer as a
    primer_bind feature at the site where it binds, and the junction facts say what each primer's tail added and what the
    fragments already shared."""
    # --- a feature inside an existing overlap is annotated once ---
    src = Document.new_sequence("plasmid", dna(1000))
    src.add_features([("misc_feature", "476..495", [("label", "in overlap")]), ("promoter", "51..120", [("label", "left")]),
                      ("terminator", "801..900", [("label", "right")])])
    f = [A.Frag("left half", src, start=0, end=500), A.Frag("right half", src, start=470, end=1000)]
    d = A.analyse(f, 0, False)
    assert d.joints[0].kind == "existing overlap" and len(d.joints[0].seq) == 30 and len(d.product()) == 1000
    product = A.simulate(f, d)
    found = sorted((x.label, x.spans) for x in product.features() if x.label in ("in overlap", "left", "right"))
    assert found == [("in overlap", [(475, 495)]), ("left", [(50, 120)]), ("right", [(800, 900)])]

    # --- the features of every method survive, in a circular product ---
    for method in (0, 1):
        f = ([vector_frag()] if method else [frag("v", dna(500), [("CDS", "50..200", "gene")])]) + [
            frag("i", dna(600), [("promoter", "10..80", "pro")])]
        A.auto_primers(f, method, True)
        d = A.analyse(f, method, True)
        assert d.ok, [(c, d.problems) for c in d.checks if c[1] == "bad"]
        doc = A.simulate(f, d)
        assert [x.label for x in doc.features() if x.label == "pro"] == ["pro"]
        assert doc.circular and doc.length == len(d.product())
    assert A.piece_doc(f, d, 0).length == len(d.seqs[0])

    # --- every primer of the fragments is a primer_bind feature of the product, where it binds ---
    f, orfs = three_orfs()
    A.auto_primers(f, 0, True, min_ov=20, max_ov=20)
    d = A.analyse(f, 0, True)
    wanted = {(p[0], p[1].upper()) for x in f for p in (x.fwd, x.rev)}
    assert len(wanted) == 6
    for preview in (False, True):
        doc = A.simulate(f, d, preview=preview)
        sites = [x for x in doc.features() if x.kind == "primer_bind"]
        assert {(x.label, primer_sequence(x)) for x in sites} == wanted, "each primer once, with its whole sequence in the note"
        assert all(sum(e - s for s, e in x.spans) == len(primer_sequence(x)) for x in sites), "the whole primer binds"
        assert {x.label: x.strand for x in sites} == {name: (1 if name.endswith("-F") else -1) for name, _ in wanted}
    assert any(x.spans[0][1] > doc.length for x in sites), "one of them runs across the origin of the circle"
    # The program draws them as primers: a view of the product looks for them by their bases.
    from editor import Editor
    ed = Editor(doc, "product")
    assert {(n, q.upper()) for n, q in ed.file_primer_set.values()} == wanted
    assert {x.label for x in ed.primer_sites} >= {name for name, _ in wanted}

    # --- what the primers added, kept apart from the fragments and the joints ---
    assert A.TAIL_COLOR not in A.FRAG_COLORS and A.JOINT_COLOR not in A.FRAG_COLORS and A.TAIL_COLOR != A.JOINT_COLOR
    colour = lambda x: dict(x.qualifiers).get("ApEinfo_fwdcolor")
    tails = [x for x in doc.features() if colour(x) == A.TAIL_COLOR]
    joints_ = [x for x in doc.features() if colour(x) == A.JOINT_COLOR]
    assert len(joints_) == 3 and all(x.label.startswith("homology") for x in joints_)
    assert sum(e - s for x in tails for s, e in x.spans) == 60, "three overlaps of 20 bp, all made by tails (10 nt from each primer)"
    # Only a preview marks anything: the product itself is the fragments' annotations and the primers.
    plain = A.simulate(f, d)
    assert not [x for x in plain.features() if x.label in d.names or x.label.startswith(("tail", "homology"))]
    no_tails = A.simulate(f, d, preview=True, tails=False)
    assert [x for x in no_tails.features() if x.label in d.names] and not [x for x in no_tails.features() if x.label.startswith("tail")]
    assert len([x for x in no_tails.features() if colour(x) == A.JOINT_COLOR]) == 3
    for j in range(3):
        facts = A.junction_facts(d, j)
        assert (facts.length, facts.shared, len(facts.added)) == (20, 0, 2) and sorted(c for *_, c in facts.added) == [10, 10]
        assert {side for _, _, side, _ in facts.added} == {"start", "end"}, "one primer on each side of the junction"
        text = A.junction_summary(d, j)
        assert "20 bp homology" in text and text.count("adds 10 nt") == 2 and "start of Fragment" in text and "end of Fragment" in text
    # Golden Gate: the primers are found by the bases that are in the product.
    g = [vector_frag()] + three_orfs()[0]
    A.auto_primers(g, 1, True)
    dg = A.analyse(g, 1, True)
    sites = [x for x in A.simulate(g, dg).features() if x.kind == "primer_bind"]
    assert len(sites) == 2 * len(g) - 2 and "overhang" in A.junction_summary(dg, 1)

    # --- what the fragments already share is not credited to a primer ---
    src = Document.new_sequence("plasmid", dna(1000))
    f = [A.Frag("left", src, start=0, end=500), A.Frag("right", src, start=470, end=1000)]
    d = A.analyse(f, 0, False)
    facts = A.junction_facts(d, 0)
    assert (facts.length, facts.added, facts.shared) == (30, [], 30)
    assert "comes from the fragments' own bases" in A.junction_summary(d, 0) and "no primer adds anything" in A.junction_summary(d, 0)
    assert not [x for x in A.simulate(f, d, preview=True).features() if x.kind == "primer_bind" or x.label.startswith("tail")]
    # Ten bases that both have and ten more that a primer's tail brings: half is credited to the primer, half is shared.
    bases = src.sequence(0, None)
    f = [A.Frag("left", src, start=0, end=500), A.Frag("right", src, start=490, end=1000, fwd=("right-F", bases[480:512], 22))]
    d = A.analyse(f, 0, False)
    facts = A.junction_facts(d, 0)
    assert (facts.length, facts.added, facts.shared) == (20, [("right-F", 1, "start", 10)], 10)
    assert A.junction_summary(d, 0).endswith(
        "primer right-F adds 10 nt to the start of Fragment 2; the other 10 bp were already shared by the two fragments.")
    tails = [x for x in A.simulate(f, d, preview=True).features() if x.label.startswith("tail")]
    assert [x.spans for x in tails] == [[(480, 490)]], "the tail, where the left fragment's own bases are"


def test_09_05_restriction_ligation_products():
    """The ligase's exact sequence for a directional cut, for compatible but different enzymes, and for a blunt one; the
    features of the vector and the insert travel into the product, and a real cut-and-ligate of the demo files."""
    # --- the exact product of a directional EcoRI / BamHI ligation ---
    vec, ins, mid = directional()
    (v, i), d = ligation(vec, ins, ("EcoRI", "BamHI"))
    assert d.ok and [j.kind for j in d.joints] == ["overhang", "overhang"] and [j.seq for j in d.joints] == ["AATT", "GATC"]
    # EcoRI G^AATTC and BamHI G^GATCC: the backbone is the long arc, from the BamHI cut round to the EcoRI cut, then the insert as cut.
    expected = vec[327:] + vec[:301] + "AATTC" + mid + "G"
    assert d.product() == expected and d.circular
    assert [joined_bases(d, j) for j in d.joints] == ["AATT", "GATC"], "the overhangs sit where the joints say"
    assert "GAATTC" in expected and "GGATCC" in expected + expected[:5], "both sites come back, one at each end of the insert"
    assert A.simulate([v, i], d).sequence(0, None).upper() == expected
    assert all(c.title.startswith("4 bp overhang") for c in A.junction_cards(d)) and d.cuts[0][0].count("|") == 2

    # --- compatible but different enzymes join, and the hybrid site is cut by neither ---
    vector = clean(300) + "GGATCC" + clean(400)
    insert = clean(5) + "AGATCT" + clean(200) + "AGATCT" + clean(5)   # BglII at both ends, BamHI on the vector
    _, d = ligation(vector, insert, ("BamHI", "BglII"))
    assert d.ok and [j.seq for j in d.joints] == ["GATC", "GATC"]
    assert all({"BamHI", "BglII"} <= set(t.split()) and "5′ GATC overhang" in t for j in range(2) for s, _, t in d.jchecks[j] if s == "ends fit")
    assert all("hybrid junction" in t and "both sites destroyed" in t for j in range(2) for s, _, t in d.jchecks[j] if s == "sites")
    product = d.product() + d.product()[:5]   # a circle: a join can sit over the origin
    assert "GGATCT" in product and "AGATCC" in product and "GGATCC" not in product and "AGATCT" not in product

    # --- a blunt ligation has no overhang and still gives the exact product ---
    blunt_vec = clean(300) + "GATATC" + clean(400)
    mid2 = clean(150)
    (v, i), d = ligation(blunt_vec, clean(5) + "CCCGGG" + mid2 + "CCCGGG" + clean(5), ("EcoRV", "SmaI"))
    assert d.ok and [j.kind for j in d.joints] == ["blunt end", "blunt end"] and A.junction_cards(d)[0].title == "blunt end"
    assert d.product() == blunt_vec[303:] + blunt_vec[:303] + "GGG" + mid2 + "CCC"
    assert "blunt end" in A.junction_html(d) and A.simulate([v, i], d, preview=True).length == len(d.product())

    # --- the features of the vector and the insert travel into the product ---
    # a vector gene that runs over the origin, one in the discarded stretch, and an insert gene on its bottom strand
    feats = [("CDS", "join(700..720,1..30)", "wraps"), ("misc_feature", "310..320", "dropped"), ("CDS", "40..100", "plain")]
    (v, i), d = ligation(vec, ins, ("EcoRI", "BamHI"), feats, [("CDS", "complement(20..120)", "gene")])
    doc = A.simulate([v, i], d)
    found = {x.label: x for x in doc.features()}
    assert "dropped" not in found, "a feature only in the stretch that is thrown away goes with it"
    wraps = sum(e - s for x in doc.features() if x.label == "wraps" for s, e in x.spans)
    for label, src_seq in (("plain", vec[39:100]), ("gene", ins[19:120])):
        s, e = found[label].spans[0]
        assert doc.sequence(s, e).upper() == src_seq.upper(), label
    assert found["gene"].strand < 0 and found["plain"].strand > 0
    assert wraps == 51 and d.product().upper() == doc.sequence(0, None).upper()

    # --- a real cut and ligate from the demo files ---
    demo = Path(__file__).resolve().parents[2] / "demo"
    whole = Document(str(demo / "pBAD30_eilR.gb"))
    seq = whole.sequence(0, None).upper()
    bam, xho = seq.index("GGATCC"), seq.index("CTCGAG")
    v = A.Frag("pBAD30", A.snapshot(Document(str(demo / "pBAD30_eilR.gb"))), vector=True)
    cassette = A.Frag("eilR cassette", A.snapshot(whole), bam - 4, xho + 10)   # BamHI to XhoI, cut out as a linear fragment
    d = A.analyse([v, cassette], 2, True, enzymes=("BamHI", "XhoI"))
    assert d.ok, [c for c in d.checks if c[1] == "bad"]
    # The vector is cut at BamHI and XhoI and its long arc (XhoI round the origin to BamHI) kept; the cassette closes it.
    assert d.product().upper() == seq[xho + 1:] + seq[:bam + 1] + seq[bam + 1:xho + 1] and len(d.product()) == len(seq)
    doc = A.simulate([v, cassette], d)
    assert any(x.label == "eilR" and doc.sequence(*x.spans[0]).upper().startswith("ATG") for x in doc.features())
    assert find_check(d, "Vector self-ligation (pBAD30)")[1] == "ok" and find_check(d, "Orientation")[1] == "ok"


def test_09_06_restriction_ligation_end_rules_and_warnings():
    """Which ends ligate (bases, kind and strand), the orientation and self-ligation warnings, what a mismatch says, the
    errors for a vector or insert that is not cut twice, and the pieces a digest gives."""
    # --- sticky ends join only when their bases and kind agree; blunt joins blunt ---
    cuts = {"EcoRI": (11, 15), "BamHI": (11, 15), "XhoI": (11, 15), "EcoRV": (13, 13), "SmaI": (13, 13), "PstI": (15, 11), "NsiI": (15, 11)}
    end = lambda name: A.cut_end("A" * 10 + SITES[name] + "C" * 10, 0, name, *cuts[name])
    assert A.ends_fit(end("EcoRI"), end("EcoRI")), "the same sticky end"
    assert not A.ends_fit(end("EcoRI"), end("BamHI")), "AATT is not GATC"
    assert not A.ends_fit(end("EcoRI"), end("EcoRV")), "sticky never joins blunt"
    assert A.ends_fit(end("EcoRV"), end("SmaI")), "blunt joins blunt, whichever enzyme"
    assert A.ends_fit(end("PstI"), end("NsiI")) and end("PstI").kind == "3′", "a 3′ overhang pairs with the same 3′ overhang"
    assert not A.ends_fit(end("PstI"), A.End("x", "5′", end("PstI").seq, 0, 0, "")), "the same bases on the other strand do not pair"

    # --- two identical ends: either orientation, and the user is told ---
    vec = clean(300) + "GAATTC" + clean(400)
    insert = clean(5) + "GAATTC" + clean(200) + "GAATTC" + clean(5)
    _, d = ligation(vec, insert, ("EcoRI", "EcoRI"))
    orientation = find_check(d, "Orientation")
    assert d.ok and orientation[1] == "warn" and "ins" in orientation[2] and "2 different products" in orientation[2]
    assert orientation in d.global_checks, "it is shown on the panel, not hidden on a card"
    directional_vec, directional_ins, _ = directional()
    assert find_check(ligation(directional_vec, directional_ins, ("EcoRI", "BamHI"))[1], "Orientation")[1] == "ok"
    blunt = clean(300) + "GATATC" + clean(400)
    assert find_check(ligation(blunt, clean(5) + "GATATC" + clean(200) + "GATATC" + clean(5), ("EcoRV", "EcoRV"))[1], "Orientation")[1] == "warn"

    # --- a vector whose two ends are compatible can close on itself ---
    check = find_check(d, "Vector self-ligation (vec)")
    assert check[1] == "warn" and "close on itself" in check[2] and "Dephosphorylate" in check[2] and check in d.global_checks
    both = clean(300) + "GGATCC" + clean(20) + "AGATCT" + clean(400)   # BamHI and BglII leave the same ends
    assert find_check(ligation(both, clean(5) + "GGATCC" + clean(100) + "AGATCT" + clean(5), ("BamHI", "BglII"))[1],
                      "Vector self-ligation (vec)")[1] == "warn"
    assert find_check(ligation(directional_vec, directional_ins, ("EcoRI", "BamHI"))[1], "Vector self-ligation (vec)")[1] == "ok"

    # --- ends that do not match say so, and flipping the insert fixes it ---
    (v, i), d = ligation(directional_vec, A.rc(directional_ins), ("EcoRI", "BamHI"))
    assert not d.ok and d.joints[0].kind == "none" and "ends do not match" in d.problems[0] and "EcoRI" in d.problems[0] and "BamHI" in d.problems[0]
    assert A.junction_cards(d)[0].level == "bad" and A.junction_cards(d)[0].brief == ("ends do not fit", "")
    i.flip()
    assert A.analyse([v, i], 2, True, enzymes=("EcoRI", "BamHI")).ok
    _, blunt_design = ligation(clean(300) + "GATATC" + clean(400), clean(5) + "GAATTC" + clean(100) + "GAATTC" + clean(5), ("EcoRV", "EcoRI"))
    assert not blunt_design.ok, "a blunt vector end does not take a sticky insert"
    with pytest.raises(ValueError, match="needs 1 or 2"):
        ligation(clean(500), clean(100), ("EcoRI", "BamHI"))
    with pytest.raises(ValueError, match="cut once"):
        ligation(directional_vec, clean(50) + "GAATTC" + clean(50), ("EcoRI", "BamHI"))

    # --- a digest gives the fragments between the cuts, each holding both whole sites ---
    seq = "CCAAGG" + clean(40) + "GAATTC" + clean(60) + "GGATCC" + clean(30) + "GAATTC" + clean(20) + "GGATCC" + clean(10)
    for circular in (False, True):
        doc = Document.new_sequence("x", seq, circular)
        pieces = A.digest_pieces(doc, ("EcoRI", "BamHI"))
        assert [(p.left.enzyme, p.right.enzyme) for p in pieces] == \
            [("EcoRI", "BamHI"), ("BamHI", "EcoRI"), ("EcoRI", "BamHI")] + [("BamHI", "EcoRI")] * circular
        for p in pieces:   # cut again as a fragment, it gives the same two ends and no further site
            f = A.Frag("f", doc, p.start, p.end)
            kept, _, left, right, extra, _ = A.cut_fragment(f, ("EcoRI", "BamHI"))
            assert (left.enzyme, right.enzyme) == (p.left.enzyme, p.right.enzyme) and not extra and len(kept) == (p.kept[1] - p.kept[0]) % len(seq)
    assert [len(A.cut_fragment(A.Frag("f", Document.new_sequence("x", seq), p.start, p.end), ("EcoRI", "EcoRI"))[0])
            for p in A.digest_pieces(Document.new_sequence("x", seq), ("EcoRI", "EcoRI"))] == [102]
    # an enzyme that cuts on both sides of its site (BcgI, CGANNNNNNTGC): the fragments next to its two cuts are there too
    both = clean(60) + "GAATTC" + clean(80) + "CGAAAAAAATGC" + clean(80) + "GGATCC" + clean(60)
    assert [(p.left.enzyme, p.right.enzyme) for p in A.digest_pieces(Document.new_sequence("x", both), ("EcoRI", "BcgI", "BamHI"))] == \
        [("EcoRI", "BcgI"), ("BcgI", "BcgI"), ("BcgI", "BamHI")]


def test_09_07_assembly_reports_bad_input_instead_of_failing():
    """A tiny or empty fragment is a bad check, never an exception (every method, circular or linear); an empty stretch of
    a source is a fragment with no bases; a repeated Golden Gate overhang blocks the assembly."""
    # --- a tiny or empty fragment gives a bad check, never an exception ---
    bad_checks = lambda d: [c for c in d.checks if c[1] == "bad"]
    for method, method_name in ((0, "gibson"), (1, "golden gate")):
        for circular in (True, False):
            for size in (0, 5, 18):
                case = f"{method_name}, {'circular' if circular else 'linear'}, {size} bp"
                parts = [piece(n, s) for n, s in zip("ABC", [random_dna(300, 1), random_dna(size, 2), random_dna(250, 3)])]
                d = A.analyse(parts, method, circular)                  # as it is: its ends cannot meet its neighbours'
                assert not d.ok and bad_checks(d) and all(text for _, _, text in bad_checks(d)), case
                A.auto_primers(parts, method, circular)                 # designing primers for it must not fail either
                d = A.analyse(parts, method, circular)
                if size == 0:
                    assert not d.ok and bad_checks(d), case             # nothing joins an empty fragment
                else:                                                   # tails can give a short one its overlaps: the length warning is left
                    assert dict((n, lv) for n, lv, _ in d.checks)["Fragment length"] == "warn" and "B" in find_text(d, "Fragment length"), case
                if size == 0:
                    assert parts[1].doc.length == 0 and parts[1].seq == "", case

    # --- an empty stretch of a source is a fragment with no bases ---
    src = Document.new_sequence("s", random_dna(100, 6))
    for start, end in ((5, 5), (0, 0), (50, 20)):
        f = A.Frag("e", src, start, end)
        assert f.seq == "" and f.core_seq == "" and f.tails == (0, 0)

    # --- a fragment whose bases lie wholly inside another one is a bad check, in the design and in the analysis alike ---
    host = random_dna(500, 31)
    parts = [piece("A", random_dna(400, 32)), piece("tiny", host[100:180]), piece("host", host)]
    for d in (A.design_gibson(parts, True), A.analyse(parts, 0, True)):
        inside = dict((n, (lv, t)) for n, lv, t in d.checks)["Fragment inside another"]
        assert inside[0] == "bad" and "tiny is wholly inside host" in inside[1] and not d.ok
        assert ("inside another", "bad") in [(n, lv) for n, lv, _ in d.fchecks[1]]
    same = [piece("A", random_dna(400, 32)), piece("B", host), piece("C", host)]   # the SAME bases twice is not this case
    for d in (A.design_gibson(same, True), A.analyse(same, 0, True)):
        assert dict((n, lv) for n, lv, _ in d.checks)["Fragment inside another"] == "ok"

    # --- a repeated overhang is a bad check and blocks the assembly ---
    d = A.analyse(ring(["GGAG", "GGAG", "TCGC"]), 1, True, "BsaI")
    flagged = [c for c in d.checks if c[0].endswith("unique") and c[1] == "bad"]
    assert flagged and "same overhang" in flagged[0][2] and not d.ok
    assert A.analyse(ring(["GGAG", "TCGC", "CAGT"]), 1, True, "BsaI").ok   # the same ring with three different ones is fine


def test_09_08_recombineering_design():
    """A cassette replaces, deletes or inserts at the right bases of a circular genome (also across its origin); the primers
    carry the genome's homologies."""
    g, cas = random_dna(1000, 11), random_dna(200, 12)
    genome, cassette = Document.new_sequence("g", g, True), Document.new_sequence("c", cas, False)
    seq = lambda doc: doc.sequence(0, None)
    # --- replace, delete, insert, the region across the origin, the cassette reversed ---
    d = R.design(genome, cassette, 400, 500)
    assert seq(d.product) == g[:400] + cas + g[500:] and d.product.circular
    assert (d.left, d.right) == (g[350:400], g[500:550])
    assert d.rows[0][1].startswith(g[350:400]) and d.rows[1][1].startswith(rc(g[500:550]))
    assert d.rows[0][1][50:50 + d.rows[0][2]] == cas[:d.rows[0][2]] and d.rows[1][1][50:] == rc(cas)[:d.rows[1][2]]
    assert seq(R.design(genome, cassette, 400, 500, flip=True).product) == g[:400] + rc(cas) + g[500:]
    assert seq(R.design(genome, Document.new_sequence("e", "", False), 400, 500).product) == g[:400] + g[500:]
    assert R.design(genome, Document.new_sequence("e", "", False), 400, 500).rows == []
    assert seq(R.design(genome, cassette, 400, 400).product) == g[:400] + cas + g[400:]
    wrap = R.design(genome, cassette, 950, 1030)   # replaces g[950:] and g[:30]; the origin stays where it was
    assert seq(wrap.product) == g[30:950] + cas and (wrap.left, wrap.right) == (g[900:950], g[30:80])
    with pytest.raises(ValueError):
        R.design(Document.new_sequence("l", g, False), cassette, 10, 100)    # no room for 50 nt of homology on a line
    # one naming rule for the panel and the command line: the primers say which region they replace, and they are on the product
    assert [n for n, *_ in d.rows] == ["Rec 401-500-F", "Rec 401-500-R"] and R.stem_of(949, 1030) == "Rec 950-1030"
    assert {f.label for f in d.product.features() if f.kind == "primer_bind"} == {"Rec 401-500-F", "Rec 401-500-R"}
    # what the region costs the annotations (the warnings both sides show): a feature inside it is removed, one that overlaps is cut
    genome.set_feature(None, "CDS", "421..460", [("label", "in")])
    genome.set_feature(None, "CDS", "480..560", [("label", "over")])
    genome.set_feature(None, "CDS", "1..20", [("label", "ori")])
    assert R.region_warnings(genome, 400, 500) == ["The region removes the CDS 'in' (421..460).",
                                                   "The region cuts the CDS 'over' (480..560): only part of it is replaced."]
    assert R.region_warnings(genome, 950, 1030) == R.region_warnings(genome, -50, 30) == ["The region removes the CDS 'ori' (1..20)."]
    assert R.region_warnings(genome, 0, 10) == ["The region cuts the CDS 'ori' (1..20): only part of it is replaced."]


def test_09_09_kld_primers_for_unsaved_edits():
    import kld
    old = random_dna(400, 7)
    flip = {"A": "C", "C": "G", "G": "T", "T": "A"}

    def check(new, **kw):
        r = kld.design(old, new, **kw)
        a, b, text = r.change
        # the primers alone rebuild the edited plasmid (design raises otherwise), and sit back to back at the change
        wide = old * 3   # (a change across the origin has its region round the circle: a > b)
        fwd, rev = r.rows
        assert fwd[1].upper().endswith(wide[b:b + fwd[2]]) and rc(rev[1].upper()).startswith(wide[a + 400 - rev[2]:a + 400])
        return r

    r = check(old[:100] + flip[old[100]] + old[101:])                       # one mutation
    assert r.change == (100, 101, flip[old[100]]) and not any("bp" in t for _, t in r.notes)   # (primer quality notes may come)
    r = check(old[:100] + old[130:])                                        # a 30 bp deletion: no warning
    assert r.change == (100, 130, "") and not any(level == "warn" and "bp" in t for level, t in r.notes)
    r = check(old[:100] + "GGATCC" + old[100:])                             # an insertion
    assert r.change == (100, 100, "GGATCC")
    muts = old[:100] + "".join(flip[c] if i in (0, 9, 25) else c for i, c in enumerate(old[100:130])) + old[130:]
    r = check(muts)                                                         # several mutations in a 30 bp region: one pair
    assert r.change[:2] == (100, 126) and not r.skipped
    far = muts[:300] + flip[muts[300]] + muts[301:]                         # one more, 200 bp away: left out, said so
    r = check(far)
    assert r.change[:2] == (100, 126) and len(r.skipped) == 1 and any("not included" in t for _, t in r.notes)
    r = check(old[:100] + random_dna(150, 8) + old[100:])                   # over 120 new bp: orange warning, split on both primers
    assert any(level == "warn" and "150" in t for level, t in r.notes) and len(r.rows[1][1]) > r.rows[1][2]
    assert not any(level == "warn" and "150" in t for level, t in check(old[:100] + random_dna(150, 8) + old[100:], warn_insert=200).notes)
    chosen = kld.changes(old, far)                                          # ticked by hand: the span limit applies, and a change
    assert len(chosen) == 4 and kld.auto(chosen) == chosen[:3]              # left unticked between two ticked ones is not applied
    with pytest.raises(ValueError, match="span"):
        kld.design_selected(old, [chosen[0], chosen[3]])
    r = kld.design_selected(old, [chosen[0], chosen[2]])
    assert r.product == old[:100] + flip[old[100]] + old[101:109] + old[109:125] + flip[old[125]] + old[126:]
    with pytest.raises(ValueError, match="No change selected"):
        kld.design_selected(old, [])
    # changes either side of the origin count as close: 5 and 395 are 10 bp apart round the circle, 5 and 330 are 75
    wrapped = old[:5] + flip[old[5]] + old[6:395] + flip[old[395]] + old[396:]
    r = check(wrapped)
    assert r.change[0] == 395 and r.change[1] == 6 and not r.skipped and r.product == wrapped
    r = check(old[:5] + flip[old[5]] + old[6:392] + old[395:])               # a mutation then a 3 bp deletion across the origin
    assert r.change[0] == 392 and not r.skipped
    apart = old[:5] + flip[old[5]] + old[6:330] + flip[old[330]] + old[331:]
    assert len(check(apart).skipped) == 1
    with pytest.raises(ValueError, match="span"):
        kld.design_selected(old, kld.changes(old, apart))
    check(old[:100] + old[300:])                                            # a long deletion is fine (a deletion carries no bases)
    with pytest.raises(ValueError, match="circular"):
        kld.design(old, old[:100] + "A" + old[100:], circular=False)
    with pytest.raises(ValueError, match="No change selected"):
        kld.design(old, old)
    with pytest.raises(ValueError, match="too many"):
        kld.design(old, old[:100] + random_dna(501, 9) + old[100:])
    # the sequence as saved comes back from the document after in-place edits
    doc = Document.new_sequence("kld", old, True)
    assert doc.saved_sequence() is None   # a new sequence has no saved state to compare with
    doc.modified = False
    assert doc.saved_sequence() == old
    doc.replace(100, 101, flip[old[100]])
    doc.delete(200, 230)
    assert doc.saved_sequence() == old and doc.deleted_points() == [200]
    # --- the primer sequences by hand, and the quality notes (a note only where its check is out of range) ---
    # The rule (app/kld.py design_selected): a one-base change at 100 (old[100] is "C", mutated to flip["C"] = "G"). KLD-F = the new base
    # in lowercase + old[101:101+nf]; KLD-R = rc(old[100-nr:100]) (no new bases ride on it). nf / nr = anneal_len: the first length from 18
    # to 35 whose Tm reaches 60 degrees C, else 35. Checked below with the Tm itself, so the lengths are not just copied from the output.
    from primer_panel import melting_temp
    assert old[100] == "C"
    anneals = lambda seq, n: melting_temp(seq[:n]) >= 60 and (n == 18 or melting_temp(seq[:n - 1]) < 60)

    def mutate(region):   # `old` with `region` written at 101.., and the one mutation at 100
        base = old[:101] + region + old[101 + len(region):]
        return base, kld.design(base, base[:100] + "G" + base[101:])

    f_notes = lambda r: [t for _, t in r.notes if t.startswith("KLD-F:")]
    # (1) a balanced primer: right of the change "AAAGCGGCACTTGTGAAGTGT..." Its 21 bases are 10 G/C = 48 %, inside 40-60 %: no GC note; no
    # hairpin note; nothing at all. The 20-base start melts below 60 degrees C and the 21-base one reaches it, so nf = 21.
    base, r = mutate("AAAGCGGCACTTGTGAAGTGTTCCCCACGCCGCTTGGGTC")
    assert r.change == (100, 101, "G") and r.notes == []
    assert r.rows[0] == ("KLD-F", "gAAAGCGGCACTTGTGAAGTGT", 21) and anneals(base[101:], 21)
    assert r.rows[1][1] == rc(base[100 - r.rows[1][2]:100]) and r.rows[1][2] == 24 and anneals(rc(base[:100]), 24)
    assert r.rows[1][1] == "CAAGTAAAGGCGTATGCATCACAC"
    # (2) an AT-rich primer: the Tm never reaches 60 degrees C, so the annealing part is the 35-base maximum; GC is 6 % -> GC note, and no hairpin.
    base, r = mutate("TATATTAATTTAATATTATTAACATTTTTATTACA")
    assert r.rows[0] == ("KLD-F", "gTATATTAATTTAATATTATTAACATTTTTATTACA", 35) and melting_temp(base[101:136]) < 60
    assert "KLD-F: GC 6 %" in f_notes(r) and not any("Hairpin" in t for t in f_notes(r))
    assert [t for _, t in r.notes if t.startswith("KLD-R:")] == []   # the left side did not change: still nothing to say about KLD-R
    # (3) a hairpin: "GCCATG" ... "CATGGC" are reverse complements of each other (stem), TTTT is the loop. 48 % GC -> no GC note, a hairpin note.
    base, r = mutate("GCCATGTTTTCATGGCAATCGATTGC")
    assert rc("GCCATG") == "CATGGC" and r.rows[0] == ("KLD-F", "gGCCATGTTTTCATGGCAATCGA", 22) and anneals(base[101:], 22)
    assert any(t.startswith("KLD-F: Hairpin") for t in f_notes(r)) and not any(t.startswith("KLD-F: GC") for t in f_notes(r))
    # (4) a GC-rich primer with a GC note: 74 % GC (over 60 %), and no hairpin
    base, r = mutate("GGAGGGAGGAGGGAGGAGGCGG")
    assert r.rows[0] == ("KLD-F", "gGGAGGGAGGAGGGAGGAGG", 19) and anneals(base[101:], 19)
    assert "KLD-F: GC 74 %" in f_notes(r) and not any("Hairpin" in t for t in f_notes(r))


def test_09_10_every_method_assembles_the_demo_files():
    """Each assembly method, run on the files that ship in demo/ (not on random bases), makes the product its pieces add up to."""
    import kld
    demo = Path(__file__).resolve().parents[2] / "demo"
    load = lambda name: Document(str(demo / name))
    pieces = lambda: [A.Frag(n, A.snapshot(load(f))) for n, f in (("vector", "demo_vector.gb"), ("insert", "demo_insert.gb"), ("term", "demo_terminator.gb"))]
    # --- Gibson, circular: the three files join end to end, no base lost ---
    f = pieces()
    assert A.auto_primers(f, 0, True) == 3
    d = A.analyse(f, 0, True)
    assert d.ok and len(d.product()) == 1834 + 700 + 220 and A.simulate(f, d).sequence(0, None).upper() == d.product().upper()
    # --- Golden Gate: the demo vector holds one BsaI site on each strand; the product keeps neither ---
    g = pieces()
    g[0].vector = True
    g[0].rebuild()
    A.auto_primers(g, 1, True)
    d = A.analyse(g, 1, True)
    product = d.product().upper()
    assert d.ok and not any(site in product for site in ("GGTCTC", "GAGACC")) and A.simulate(g, d).sequence(0, None).upper() == product
    # --- recombineering: a cassette replaces 100 bases of the demo genome ---
    genome, cassette = load("BW25113_2026.gb"), load("demo_terminator.gb")
    text, cas = genome.sequence(0, None).upper(), cassette.sequence(0, None).upper()
    assert R.design(genome, cassette, 1000, 1100).product.sequence(0, None).upper() == text[:1000] + cas + text[1100:]
    # --- KLD: primers that put six bases into pBAD30_eilR rebuild the edited plasmid ---
    old = load("pBAD30_eilR.gb").sequence(0, None).upper()
    new = old[:1000] + "GGATCC" + old[1000:]
    assert kld.design(old, new).product == new
