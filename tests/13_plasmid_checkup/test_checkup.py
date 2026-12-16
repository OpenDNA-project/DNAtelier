"""Plasmid Checkup (app/checkup.py): promoter / terminator / RBS prediction, transcription units and the verdict of each
CDS, on constructs built here from known parts (filler and genes are random, with fixed seeds), plus the transcription
unit features (app/units.py) those checkups add to a document."""

import os
import random
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
ROOT = Path(__file__).resolve().parents[2]

import pytest
from dnatelier_core import Document
import annotation
import checkup as C
import checkup_phases as PH
import checkup_names as N
import exports
import genetic_code
import plannotate_tool
import tool_settings
import units
from editor import Editor, reverse_complement

# A consensus sigma-70 promoter (-35 TTGACA, 17 bp spacer, -10 TATAAT), the rrnB T1 terminator, a strong RBS.
PROMOTER = "TTGACAATTAATCATCCGGCTCGTATAATGTGTGGAA"
T1 = "AAGGCTCAGTCGAAAGACTGGGCCTTTCGTTTTATCTGTTGTTTGTCGG"
RBS = "AAGGAGGTAACAT"
KOZAK = "GCCACC"   # gccRcc before ATG; gene() puts a G at +4 only by chance, so the tests set it


def filler(n, seed):
    """No T at all: no -10 box, no T tract, so nothing is predicted in it."""
    rnd = random.Random(seed)
    return "".join(rnd.choice("ACG") for _ in range(n))


def gene(aa=60, seed=1):
    rnd = random.Random(seed)
    standard = genetic_code.TABLES[1].codons
    sense = [c for c in standard if standard[c] != "*"]
    return "ATG" + "".join(rnd.choice(sense) for _ in range(aa)) + "TAA"

POLYA = "AATAAA" + filler(40, 10)


def construct(parts, circular=True):
    """Editor on the concatenated parts; `parts`: [(name or None, kind, seq, strand)] (strand -1: written reversed)."""
    seq, features = "", []
    for name, kind, s, strand, *note in parts:   # (an optional fifth item is the feature's note)
        s = s if strand > 0 else reverse_complement(s)
        if name:
            loc = f"{len(seq) + 1}..{len(seq) + len(s)}"
            features.append((kind, loc if strand > 0 else f"complement({loc})", [("label", name)] + [("note", x) for x in note]))
        seq += s
    ed = Editor(Document.new_sequence("t", seq, circular), Path("t.gb"))
    if features:
        ed.add_features(features)
    return ed


NO_SELECTION = "no selection gene recognised for bacteria"


def with_genes(*genes, ori="ori"):
    """A circular plasmid: an origin and one bacterial cassette (promoter, RBS, CDS, rrnB T1) per gene, a gene being a label or
    (label, note)."""
    parts = [("ori", "rep_origin", filler(300, 90), 1)] if ori else []
    for i, g in enumerate(genes):
        label, *note = g if isinstance(g, tuple) else (g,)
        parts += [(f"P{i}", "promoter", PROMOTER, 1), (None, "", RBS, 1), (label, "CDS", gene(seed=40 + i), 1, *note), (f"T{i}", "terminator", T1, 1),
                  (None, "", filler(60, 95 + i), 1)]
    return construct(parts)


def said(ed, *words):
    """[(severity, text)] of the plasmid checks that contain all the words."""
    return [(c.severity, c.text) for c in C.run(ed).checks if all(w in c.text for w in words)]


@pytest.fixture(autouse=True)
def no_library(request, monkeypatch):
    """Only what each test builds is used: the library parts are tested once, by the test named so. No test reaches a real
    pLannotate (the answer would depend on the machine): it is "not installed", unless a test puts canned rows in its place."""
    monkeypatch.setattr(plannotate_tool, "_missing", [True])
    if "library" not in request.node.name:
        real = tool_settings.value
        monkeypatch.setattr(tool_settings, "value",
                            lambda tool, key: False if (tool, key) == (C.TOOL, "library") else real(tool, key))


def verdicts(ed):
    return {c.feature.label: c for c in C.run(ed).cds}


def test_13_01_bacterial_cds_verdicts():
    """The verdict of each CDS in bacteria: an annotated unit expresses it; with only the CDS annotated, the promoter, RBS
    and terminator are predicted from their motifs (on either strand) and the verdict relies on them; a terminator before
    or inside the CDS blocks / truncates it; the wrong strand and a missing RBS; coding problems and regulation notes (said
    once, on the unit); the reasons of a CDS told most important first."""
    # --- an annotated unit expresses its CDS ---
    ed = construct([(None, "", filler(200, 1), 1), ("Pcons", "promoter", PROMOTER, 1), ("rbs", "RBS", RBS, 1),
                    ("gfp", "CDS", gene(), 1), ("T1", "terminator", T1, 1), (None, "", filler(300, 2), 1)])
    r = C.run(ed)
    c = {c.feature.label: c for c in r.cds}["gfp"]
    assert c.verdict == C.YES and c.unit.promoter.label == "Pcons" and c.rbs.label == "rbs", c.reasons
    unit = next(u for u in r.units if u.promoter.label == "Pcons")
    assert unit.terminator.label == "T1" and unit.cds == ["gfp"]

    # --- predicted elements: nothing annotated but the CDS, on the plus and the minus strand ---
    for strand in (1, -1):
        g = gene()
        whole = PROMOTER + "AAAC" + RBS + g + "AAAC" + T1
        ed = construct([(None, "", filler(150, 3), 1), (None, "", whole, strand), (None, "", filler(150, 4), 1)])
        s = 150 + (len(PROMOTER + "AAAC" + RBS) if strand > 0 else len(T1) + 4)
        loc = f"{s + 1}..{s + len(g)}"
        ed.add_features([("CDS", loc if strand > 0 else f"complement({loc})", [("label", "g")])])
        r = C.run(ed)
        kinds = {(e.kind, e.origin, e.strand) for e in r.elements}
        assert {("promoter", "predicted", strand), ("terminator", "predicted", strand),
                ("RBS", "predicted", strand)} <= kinds, f"strand {strand}"
        c = r.cds[0]
        assert c.verdict == C.YES and c.hosts[C.BACTERIA].rbs.origin == "predicted" and not any("predicted" in x for x in c.reasons), (strand, c.reasons)
        # prediction switched off: nothing is predicted, the RBS included (it was still looked for)
        with pytest.MonkeyPatch.context() as m:
            real = tool_settings.value
            m.setattr(tool_settings, "value", lambda tool, key: False if (tool, key) in ((C.TOOL, "predict"), (C.TOOL, "library")) else real(tool, key))
            off = C.run(ed)
        assert not [e for e in off.elements if e.origin == "predicted"] and off.cds[0].rbs is None, f"strand {strand}"
        # the same gene in two parts round an intron that holds stop codons: read part after part, it has no stop inside
        intron = "TAATAGTGA" * 3
        split = g[:60] + intron + g[60:]
        whole = PROMOTER + "AAAC" + RBS + split + "AAAC" + T1
        ed = construct([(None, "", filler(150, 3), 1), (None, "", whole, strand), (None, "", filler(150, 4), 1)])
        s = 150 + (len(PROMOTER + "AAAC" + RBS) if strand > 0 else len(T1) + 4)
        first, second = (len(g[:60]), len(g[60:])) if strand > 0 else (len(g[60:]), len(g[:60]))
        loc = f"join({s + 1}..{s + first},{s + first + len(intron) + 1}..{s + first + len(intron) + second})"
        ed.add_features([("CDS", loc if strand > 0 else f"complement({loc})", [("label", "g")])])
        (c,) = C.run(ed).cds
        assert not [r for r in c.reasons if "stop" in r or "start codon" in r], (strand, c.reasons)

    # --- a terminator before the CDS blocks it ---
    ed = construct([("P", "promoter", PROMOTER, 1), ("T1", "terminator", T1, 1), (None, "", filler(100, 5), 1),
                    ("rbs", "RBS", RBS, 1), ("lost", "CDS", gene(), 1), (None, "", filler(100, 6), 1)])
    c = verdicts(ed)["lost"]
    assert c.verdict == C.NO and "stopped by T1" in c.reasons[0], c.reasons

    # --- a terminator inside the CDS truncates it ---
    g = gene(80)
    ed = construct([("P", "promoter", PROMOTER, 1), ("rbs", "RBS", RBS, 1), (None, "", g[:120], 1),
                    ("Tin", "terminator", T1, 1), (None, "", g[120:], 1), (None, "", filler(100, 7), 1)])
    start = len(PROMOTER + RBS)
    ed.add_features([("CDS", f"{start + 1}..{start + len(g) + len(T1)}", [("label", "cut")])])
    c = verdicts(ed)["cut"]
    assert c.verdict == C.NO and "inside the CDS" in c.reasons[0], c.reasons

    # --- wrong strand and no RBS ---
    ed = construct([("P", "promoter", PROMOTER, 1), (None, "", "AAACAAACAAAC", 1), ("anti", "CDS", gene(), -1),
                    ("T1", "terminator", T1, 1), (None, "", filler(100, 8), 1),
                    ("P2", "promoter", PROMOTER, 1), (None, "", "CCCCCCCCCCCC", 1), ("bare", "CDS", gene(seed=2), 1),
                    ("T1b", "terminator", T1, 1)], circular=False)
    v = verdicts(ed)
    assert v["anti"].verdict == C.NO and "no bacterial promoter upstream" in v["anti"].reasons[0], v["anti"].reasons
    assert v["bare"].verdict == C.UNLIKELY and "no RBS" in v["bare"].reasons[0], v["bare"].reasons

    # --- coding problems and regulation notes ---
    broken = "ATG" + "GCT" * 10 + "TAA" + "GCT" * 10 + "TAA"
    ed = construct([("Ptac", "promoter", PROMOTER, 1), ("rbs", "RBS", RBS, 1), ("broken", "CDS", broken, 1),
                    ("rbs2", "RBS", RBS, 1), ("lacI", "CDS", gene(seed=3), 1), ("T1", "terminator", T1, 1)])
    r = C.run(ed)
    v = {c.feature.label: c for c in r.cds}
    assert v["broken"].verdict == C.UNLIKELY and any("truncated protein" in x for x in v["broken"].reasons)
    # what the promoter needs is said once, on its unit: not on either of the CDSs it carries
    assert r.units[0].notes == ["IPTG-inducible (lacI on the plasmid)"] and r.units[0].cds == ["broken", "lacI"]
    assert not any("IPTG" in x for c in r.cds for h in c.hosts.values() for x in c.reasons + h.reasons), [c.reasons for c in r.cds]
    assert v["lacI"].verdict == C.YES   # inducible is a note, not a doubt
    # TRE (the tet response element) is a word start, not three letters inside another name; its inducer is doxycycline
    assert C.regulation_notes("streptomycin promoter", []) == []
    assert C.regulation_notes("TRE3G promoter", ["rtTA"]) == ["doxycycline-regulated (Tet-On / Tet-Off) (rtTA on the plasmid)"]
    # the lacI promoters drive lacI itself (no inducer); T5 and PLtetO-1 have theirs
    assert C.regulation_notes("lacI promoter", []) == C.regulation_notes("lacIq promoter", []) == []
    assert C.regulation_notes("T5 promoter", ["lacI"]) == ["IPTG-inducible (lacI on the plasmid)"]
    assert C.regulation_notes("PLtetO-1 promoter", []) == ["anhydrotetracycline-inducible (the host must provide the regulator)"]

    # --- the reasons of a CDS: what decided the verdict, then the doubts, then the notes ---
    assert C.ordered([(C.NOTE, "n1"), (C.DOUBT, "d1"), (C.DECIDED, "a1"), (C.NOTE, "n2"), (C.DECIDED, "a2")]) == ["a1", "a2", "d1", "n1", "n2"]
    # a broken CDS in an animal-cell unit with a weak start codon context: the truncation first, then the doubt
    ed = construct([("CMV promoter", "promoter", filler(200, 79), 1), (None, "", "TTTTTT", 1), ("w", "CDS", "ATGACT" + broken[6:], 1), ("pA", "polyA_signal", POLYA, 1)])
    texts = verdicts(ed)["w"].hosts[C.ANIMAL].reasons
    place = [next(i for i, x in enumerate(texts) if key in x) for key in ("truncated protein", "start codon context")]
    assert place == sorted(place) and len(set(place)) == 2, texts


def test_13_02_eukaryotic_hosts_and_unit_ends():
    """A CMV unit ends at its polyA signal and needs a Kozak context, not an RBS (a weak Kozak and a missing polyA are
    doubts); a U6 unit (Pol III) is not translated; eukaryotic cells get a column of their own because the plasmid has a
    eukaryotic promoter; on a shuttle vector each unit ends at its own kind of terminator and each CDS gets the verdict of
    each host."""
    # --- eukaryotic and Pol III promoters ---
    egfp = "ATGG" + gene()[4:]
    ed = construct([("CMV promoter", "promoter", filler(200, 9), 1), (None, "", KOZAK, 1), ("egfp", "CDS", egfp, 1),
                    ("pA", "polyA_signal", POLYA, 1),
                    ("U6 promoter", "promoter", filler(200, 11), 1), ("odd", "CDS", gene(seed=4), 1),
                    ("pA2", "polyA_signal", POLYA, 1)])
    r = C.run(ed)
    assert r.hosts == (C.BACTERIA, C.ANIMAL)
    v = {c.feature.label: c for c in r.cds}
    egfp_euk = v["egfp"].hosts[C.ANIMAL]
    assert egfp_euk.verdict == C.YES and "strong Kozak" in egfp_euk.rbs.label, egfp_euk.reasons
    assert v["egfp"].hosts[C.BACTERIA].verdict == C.NO and v["egfp"].host == C.ANIMAL
    assert v["odd"].hosts[C.ANIMAL].verdict == C.NO and "Pol III" in v["odd"].hosts[C.ANIMAL].reasons[0]
    # the Pol III promoters of plants, worms, flies and yeast are recognised by name too
    for name in ("AtU6 promoter", "OsU3 promoter", "dU6-1 promoter", "CeU6 promoter", "SNR52 promoter", "RPR1 promoter", "H1-2O2 promoter", "TREmod/U6 promoter"):
        assert C.promoter_host(name)[1] == N.POL3, name

    # --- a 2A peptide joins two CDSs into one protein: the first has no stop, the second no start, the 2A is no gene ---
    t2a = "GAGGGCAGAGGAAGTCTTCTAACATGCGGTGACGTGGAGGAGAATCCCGGCCCT"
    ed = construct([("CMV promoter", "promoter", filler(200, 51), 1), (None, "", KOZAK, 1), ("egfp", "CDS", "ATGG" + gene()[4:-3], 1),
                    ("T2A", "CDS", t2a, 1), ("mch", "CDS", gene(seed=52)[3:], 1), ("pA", "polyA_signal", POLYA, 1)], circular=False)
    v = verdicts(ed)
    assert sorted(v) == ["egfp", "mch"], "the 2A peptide is not judged as a gene"
    assert v["egfp"].hosts[C.ANIMAL].verdict == C.YES, v["egfp"].hosts[C.ANIMAL].reasons
    mch = v["mch"].hosts[C.ANIMAL]
    assert mch.verdict == C.YES and "one protein with egfp, cut at the T2A peptide" in mch.reasons[0] and len(mch.reasons) == 1, mch.reasons
    # without the 2A the same two CDSs are two broken genes
    alone = verdicts(construct([("CMV promoter", "promoter", filler(200, 51), 1), (None, "", KOZAK, 1), ("egfp", "CDS", "ATGG" + gene()[4:-3], 1),
                                ("mch", "CDS", gene(seed=52)[3:], 1), ("pA", "polyA_signal", POLYA, 1)], circular=False))
    assert any("does not end with a stop codon" in x for x in alone["egfp"].reasons) and any("not a start codon" in x for x in alone["mch"].reasons)

    # --- weak Kozak and no polyA ---
    ed = construct([("CMV promoter", "promoter", filler(200, 14), 1), (None, "", "TTTTTT", 1),
                    ("weak", "CDS", "ATGA" + gene()[4:], 1), (None, "", filler(300, 15), 1)], circular=False)
    euk = verdicts(ed)["weak"].hosts[C.ANIMAL]
    assert any("weak Kozak" in x for x in euk.reasons) and any("no polyA" in x for x in euk.reasons)
    assert euk.verdict == C.UNLIKELY

    # --- bacterial and eukaryotic units stop at their own terminators ---
    egfp = "ATGG" + gene(seed=5)[4:]
    ed = construct([("Pcons", "promoter", PROMOTER, 1), ("rbs", "RBS", RBS, 1), ("kanR", "CDS", gene(seed=6), 1),
                    ("pA", "polyA_signal", POLYA, 1), ("rbs2", "RBS", RBS, 1), ("after", "CDS", gene(seed=7), 1),
                    ("T1", "terminator", T1, 1), (None, "", filler(100, 16), 1),
                    ("CMV promoter", "promoter", filler(200, 17), 1), (None, "", KOZAK, 1), ("egfp", "CDS", egfp, 1),
                    ("T1b", "terminator", T1, 1), ("bGH polyA", "polyA_signal", POLYA, 1),
                    (None, "", filler(100, 18), 1)])
    r = C.run(ed)
    by = {u.promoter.label: u for u in r.units}
    assert by["Pcons"].terminator.label == "T1", "polyA does not stop the bacterial polymerase"
    assert by["CMV promoter"].terminator.label == "bGH polyA", "rrnB T1 does not stop the eukaryotic one"
    v = {c.feature.label: c for c in r.cds}
    assert v["after"].hosts[C.BACTERIA].verdict == C.YES
    assert v["kanR"].hosts[C.ANIMAL].verdict == C.NO and v["kanR"].hosts[C.BACTERIA].verdict == C.YES
    assert v["egfp"].hosts[C.ANIMAL].verdict == C.YES and v["egfp"].hosts[C.BACTERIA].verdict == C.NO


def test_13_03_how_far_a_unit_runs_and_how_it_ends():
    """With no terminator a unit runs round a circle or to the end of a line (the far CDS gets a note on its distance);
    a unit can pass the origin and be added as an mRNA feature; +1 is exact only where the start base is known; units end
    in their own ways (intrinsic, rho-dependent?, polyA, runs on)."""
    # --- a single promoter without a terminator ---
    for circular in (True, False):
        ed = construct([("P", "promoter", PROMOTER, 1), ("rbs", "RBS", RBS, 1), ("near", "CDS", gene(), 1),
                        (None, "", filler(3500, 19), 1), ("rbs2", "RBS", RBS, 1), ("far", "CDS", gene(seed=8), 1),
                        (None, "", filler(100, 20), 1)], circular)
        r = C.run(ed)
        u = r.units[0]
        assert u.terminator is None and u.b - u.a == ed.length - (0 if circular else u.a)
        v = {c.feature.label: c for c in r.cds}
        assert v["near"].verdict == v["far"].verdict == C.YES
        # how a unit ends is said once, on the unit: not on its CDSs (only the far one's distance is)
        assert u.ending == "runs on" and u.ending_detail.endswith("around the whole plasmid" if circular else "to the end of the sequence")
        assert not any("no terminator" in x for x in v["near"].reasons), v["near"].reasons
        assert any("kb downstream of P" in x for x in v["far"].reasons), v["far"].reasons

    # --- a unit around the origin, added as an mRNA feature ---
    ed = construct([("rbs", "RBS", RBS, 1), ("g", "CDS", gene(), 1), ("T1", "terminator", T1, 1),
                    (None, "", filler(300, 12), 1), ("P", "promoter", PROMOTER, 1)])
    r = C.run(ed)
    assert r.cds[0].verdict == C.YES, r.cds[0].reasons
    u = r.units[0]
    assert C.unit_extent(u, ed.length)[1] > ed.length, "the unit passes the origin"
    ed.add_features([C.unit_feature(u, ed.length)])
    mrna = [f for f in ed.features if f.kind == "mRNA"]
    assert len(mrna) == 1 and len(mrna[0].spans) == 1 and mrna[0].spans[0][1] > ed.length, "one range through the origin"

    # --- exact +1 only: an annotated TSS or a T7 promoter; a promoter's 3' end or a predicted -10 box is an estimate ---
    t7 = "TAATACGACTCACTATAGGG"
    ed = construct([("T7 promoter", "promoter", t7[:19], 1), ("g", "CDS", gene(), 1), ("T1", "terminator", T1, 1),
                    (None, "", filler(60, 37), 1), ("Pcons", "promoter", PROMOTER, 1), ("TSS", "misc_feature", "A", 1),
                    ("g2", "CDS", gene(seed=10), 1), ("T1b", "terminator", T1, 1), (None, "", filler(60, 38), 1),
                    ("Pplain", "promoter", PROMOTER, 1), ("g3", "CDS", gene(seed=11), 1), ("T1c", "terminator", T1, 1)],
                   False)
    by = {u.promoter.label: u for u in C.run(ed).units}
    assert by["T7 promoter"].tss_exact and by["T7 promoter"].tss == 17
    tss_at = len(t7[:19] + gene() + T1) + 60 + len(PROMOTER)
    assert by["Pcons"].tss_exact and by["Pcons"].tss == tss_at, "the annotated TSS base"
    assert not by["Pplain"].tss_exact
    ed.add_features([C.unit_feature(u, ed.length) for u in by.values()])
    exact = {f.label.split(" →")[0]: units.geometry(f, ed.length, False).exact for f in ed.features if units.is_tu(f)}
    assert exact == {"T7 promoter": True, "Pcons": True, "Pplain": False}

    # --- how units end ---
    ed = construct([("Pa", "promoter", PROMOTER, 1), ("T1", "terminator", T1, 1), (None, "", filler(50, 33), 1),
                    ("Pb", "promoter", PROMOTER, 1), ("tR?", "terminator", filler(60, 32), 1), (None, "", filler(50, 34), 1),
                    ("CMV promoter", "promoter", filler(150, 35), 1), ("bGH polyA", "polyA_signal", POLYA, 1)], False)
    by = {u.promoter.label: u for u in C.run(ed).units}
    assert by["Pa"].ending == "intrinsic" and "hairpin" in by["Pa"].ending_detail
    assert by["Pb"].ending == "rho-dependent?"
    assert by["CMV promoter"].ending == "polyA"
    assert C.unit_label(by["Pa"]) == "Pa → T1 (intrinsic)" and C.unit_label(by["CMV promoter"]) == "CMV promoter → bGH polyA"
    lone = construct([("P", "promoter", PROMOTER, 1), (None, "", filler(80, 36), 1)])
    u = C.run(lone).units[0]
    assert u.ending == "runs on" and C.unit_label(u) == "P → runs on"


def test_13_04_origins_and_prediction_thresholds():
    """Replication origins are named (with the pir note and the ColE1-group / no-origin remarks), the thresholds keep
    chance hits rare in a 50 kb random sequence while still finding a real promoter and terminator, and motifs near the start of a linear sequence are placed where they are."""
    # --- replication origins ---
    ed = construct([("pUC ori", "rep_origin", filler(600, 21), 1), ("p15A ori", "rep_origin", filler(500, 22), 1),
                    ("ColE1 origin", "rep_origin", filler(600, 23), 1), ("R6K gamma ori", "rep_origin", filler(400, 24), 1),
                    ("f1 ori", "rep_origin", filler(450, 25), 1)])
    r = C.run(ed)
    names = {o.element.label: o for o in r.origins}
    assert names["pUC ori"].name == "pUC" and names["p15A ori"].name == "p15A"
    assert names["ColE1 origin"].name == "pMB1 / ColE1" and names["f1 ori"].host == "Phage"
    assert "pir" in names["R6K gamma ori"].note
    with_pir = construct([("R6K gamma ori", "rep_origin", filler(400, 27), 1), ("pir", "CDS", gene(seed=12), 1)])
    assert C.run(with_pir).origins[0].note == "pir is on the plasmid"
    assert any("2 origins of the ColE1 group" in x for x in r.origin_notes)
    lonely = construct([("f1 ori", "rep_origin", filler(450, 26), 1), ("g", "CDS", gene(), 1)])
    assert any("no bacterial replication origin" in x for x in C.run(lonely).origin_notes)
    # an origin's name is matched as a word: these are not origins, and the real names still are
    kind = lambda label: (C.origin_kind(label) or [None, None])[1]   # noqa: E731
    assert [kind(x) for x in ("recent clone", "percent GC", "p15Alpha", "a 2 unit spacer", "restore")] == [None] * 5
    assert [kind(x) for x in ("oriSV40", "CEN6/ARS4", "2µ ori", "2-micron", "pSC101 ori", "oriP (EBV)")] == [
        "SV40 ori", "ARS / CEN", "2µ", "2µ", "pSC101", "EBV oriP"]
    # the names pLannotate gives: each its own origin, never the generic ColE1 one by its "ori"; a bare "ori" is ColE1
    assert [kind(x) for x in ("ori", "CloDF13 ori", "ColA ori", "RSF ori", "N15 ori", "pSa ori", "ori2", "AMA1", "oriV", "RSF1010 oriV",
                              "pBBR1 oriV", "pRO1600 oriV", "pVS1 oriV")] == [
        "pMB1 / ColE1", "CloDF13", "ColA", "RSF1030", "N15", "pSa (IncW)", "F (BAC)", "AMA1", "oriV (F or RK2)", "RSF1010 (IncQ)",
        "pBBR1", "pRO1600", "pVS1"]
    assert kind("pAMbeta1 ori") is None   # an unknown "... ori" is not recognised, not called ColE1

    # --- a random sequence has few predictions ---
    rnd = random.Random(7)
    st = C.Strand("".join(rnd.choice("ACGT") for _ in range(50_000)), 1, True)
    assert len(C.predict_promoters(st, 10)) <= 8
    assert len(C.predict_terminators(st, 18)) <= 8
    # --- and a real promoter and terminator are found at those thresholds (the positive control) ---
    # Alone in T-free filler: the -35 box starts at 200 and the -10 TATAAT is 200 + 25 = 225..231
    (hit,) = C.predict_promoters(C.Strand(filler(200, 41) + PROMOTER + filler(200, 42), 1, False), 10)
    assert hit.a == 200 and hit.b >= 231
    (hit,) = C.predict_terminators(C.Strand(filler(200, 43) + T1 + filler(200, 44), 1, False), 18)
    assert abs(hit.a - 200) <= 3 and hit.b <= 200 + len(T1) + 3
    # 20 copies of each planted in 50 kb of random DNA: (nearly) all found, and the chance hits elsewhere still rare
    seq = "".join(rnd.choice("ACGT") for _ in range(50_000))
    proms, terms = [1000 + 2400 * i for i in range(20)], [2200 + 2400 * i for i in range(20)]
    for at, part in [(x, PROMOTER) for x in proms] + [(x, T1) for x in terms]:
        seq = seq[:at] + part + seq[at + len(part):]
    st = C.Strand(seq, 1, True)
    for hits, planted, size in ((C.predict_promoters(st, 10), proms, len(PROMOTER)), (C.predict_terminators(st, 18), terms, len(T1))):
        inside = lambda h, x: h.a < x + size and h.b > x
        assert sum(any(inside(h, x) for h in hits) for x in planted) >= 18
        assert sum(not any(inside(h, x) for x in planted) for h in hits) <= 8

    # --- motifs near the start of a linear sequence: a line's slices start at its first base ---
    assert C.sd_match(C.Strand("AGGAGGTTTTATG" + "GCT" * 20, 1, False), 10, 20) == (6, 0, 6)


def test_13_05_library_parts_on_a_real_plasmid(monkeypatch):
    """pBAD30 with eilR behind the araBAD promoter (araC on the plasmid). The file annotates its own
    terminator and origins, so the library adds nothing here — it is there for what a file leaves out,
    and the same sequence without annotations gets its terminator from the library instead. pLannotate's parts (canned rows
    here) are used like library parts, its fragments start and end nothing, and its absence is said, not fatal."""
    path = ROOT / "demo" / "pBAD30_eilR.gb"
    ed = Editor(Document(str(path)), path)
    r = C.run(ed)
    assert not any(e.origin == "library" for e in r.elements), "nothing to add to an annotated plasmid"
    bare = Editor(Document.new_sequence("bare", ed.doc.sequence(), True), path)
    assert any(e.origin == "library" and e.kind == "terminator" for e in C.run(bare).elements)
    # --- which part the library matched, and where ---
    # The rrnB T1T2 row of the bundled library, read from the file; its place found by a plain string search
    rows = [line.rstrip("\n").split("\t") for line in (ROOT / "app" / "parts" / "ncbi_vectors.tsv").open(encoding="utf-8")]
    (part,) = [r[2].upper() for r in rows if r[0] == "rrnB T1T2 terminator" and r[1] == "terminator"]
    seq = ed.doc.sequence().upper()
    assert seq.count(part) == 1
    pos = seq.index(part)
    (el,) = [e for e in C.run(bare).elements if e.origin == "library" and e.kind == "terminator"]
    assert (el.start, el.end, el.strand, el.label) == (pos, pos + len(part), 1, "rrnB T1T2 terminator")
    assert bare.doc.sequence(el.start, el.end).upper() == part
    # the annotated file's own terminator overlaps that match, which is why the library adds nothing there
    (own,) = [f for f in ed.features if f.kind == "terminator"]
    (fs, fe), = own.spans
    assert fs < pos + len(part) and pos < fe
    v = {c.feature.label: c for c in r.cds}
    assert v["eilR"].verdict == C.YES and v["eilR"].unit.promoter.label == "araBAD promoter", v["eilR"].reasons
    assert v["Ampicilin"].hosts[C.BACTERIA].verdict in (C.YES, C.LIKELY) and NO_SELECTION not in [c.text for c in r.checks], "the file's own (misspelled) label is a selection gene"
    # the unit's promoter is the file's araBAD promoter feature itself, its bases and all
    (ara,) = [f for f in ed.features if f.label == "araBAD promoter"]
    prom = v["eilR"].unit.promoter
    assert prom.origin == "annotated" and [(prom.start, prom.end)] == [tuple(x) for x in ara.spans] and prom.strand == ara.strand
    assert v["eilR"].unit.notes == ["arabinose-inducible, glucose-repressed (araC on the plasmid)"] and not any("arabinose" in x for x in v["eilR"].reasons)

    # --- pLannotate's parts (a fragment is never ticked at the start: here the user ticks every row) ---
    ticking = lambda editor: PH.run_chain(editor, choose=lambda proposal: proposal.rows if proposal.number == 1 else proposal.ticked)   # noqa: E731
    P, R, G = len(PROMOTER), len(RBS), len(gene())
    ed = construct([(None, "", PROMOTER, 1), (None, "", RBS, 1), ("g", "CDS", gene(), 1), (None, "", filler(60, 61), 1)])
    rows = [prow("Pcustom", "promoter", 0, P), prow("Tshort", "terminator", P + R + G, P + R + G + 60, True)]
    monkeypatch.setattr(plannotate_tool, "annotate", lambda sequence, circular, run=None: rows)
    r = ticking(ed)
    found = {e.label: e for e in r.elements}
    assert found["Pcustom"].origin == "pLannotate" and not found["Pcustom"].partial and found["Tshort (fragment)"].partial
    (u,) = r.units
    assert u.promoter.label == "Pcustom" and u.terminator is None, "a fragment of a terminator ends nothing"
    about_parts = lambda r: [(c.severity, c.text) for c in r.checks if "partial" in c.text or "pLannotate" in c.text]   # noqa: E731
    assert about_parts(r) == [("warning", "partial Tshort (fragment): a fragment of a terminator is not counted")]

    # --- a fragment of an origin is listed, but is no origin: it makes no "different groups" or "same group" note, no interference note,
    # and does not stand for the bacterial origin a plasmid lacks; its warning says "origin", not the internal "rep_origin" ---
    ori = ("ori", "rep_origin", filler(300, 92), 1)
    pieces = [("P", "promoter", PROMOTER, 1), (None, "", RBS, 1), ("g", "CDS", gene(), 1), (None, "", filler(60, 61), 1)]
    frag = P + R + G + 60 + 300   # the fragments follow the annotated origin
    pieces += [ori, (None, "", filler(150, 93), 1), (None, "", filler(150, 94), 1), ("T1", "terminator", T1, 1)]   # (all inside the transcript)
    spread = construct(pieces)
    monkeypatch.setattr(plannotate_tool, "annotate", lambda sequence, circular, run=None: [
        prow("p15A ori", "rep_origin", frag, frag + 150, True), prow("pUC ori", "rep_origin", frag + 150, frag + 300, True)])
    r = ticking(spread)
    assert [e.label for e in r.elements if e.kind == "rep_origin" and e.partial] == ["p15A ori (fragment)", "pUC ori (fragment)"], "listed"
    assert [(o.element.label, o.name) for o in r.origins if not o.element.partial] == [("ori", "pMB1 / ColE1")]
    assert [(o.element.label, o.note) for o in r.origins if o.element.partial] == [("p15A ori (fragment)", "a fragment: not counted"),
                                                                                  ("pUC ori (fragment)", "a fragment: not counted")], "still in the origin table"
    assert [c.text for c in r.checks if "origin" in c.text and "transcribes" not in c.text] == [
        "partial p15A ori (fragment): a fragment of an origin is not counted", "partial pUC ori (fragment): a fragment of an origin is not counted"]
    assert [c.text for c in r.checks if "transcribes through" in c.text] == ["P transcribes through the ori origin: transcription across an origin "
                                                                           "may interfere with replication"]
    alone = construct(pieces[:4] + [(None, "", filler(300, 92), 1), (None, "", filler(150, 93), 1), ("T1", "terminator", T1, 1)])
    monkeypatch.setattr(plannotate_tool, "annotate", lambda sequence, circular, run=None: [prow("p15A ori", "rep_origin", frag, frag + 150, True)])
    r = ticking(alone)
    assert not [o for o in r.origins if not o.element.partial] and any(x.startswith("no bacterial replication origin") for x in r.origin_notes), \
        "a fragment is not the origin it lacks"
    assert not [c for c in r.checks if "selection" in c.text], "...and no origin, no bacterial selection gene is asked for"

    # --- a CDS pLannotate finds is a selection gene when the file has none there (and it is not an element) ---
    unnamed = construct([(None, "", PROMOTER, 1), (None, "", RBS, 1), (None, "", gene(), 1), ("ori", "rep_origin", filler(300, 92), 1)])
    ampr = prow("AmpR", "CDS", P + R, P + R + G)
    monkeypatch.setattr(plannotate_tool, "annotate", lambda sequence, circular, run=None: [prow("Pcustom", "promoter", 0, P)])
    assert [c.text for c in C.run(unnamed).checks if "selection" in c.text] == [NO_SELECTION]
    monkeypatch.setattr(plannotate_tool, "annotate", lambda sequence, circular, run=None: [prow("Pcustom", "promoter", 0, P), ampr])
    r = C.run(unnamed)
    assert not [c for c in r.checks if "selection" in c.text] and not any(e.kind == "CDS" or e.label == "AmpR" for e in r.elements)
    monkeypatch.setattr(plannotate_tool, "annotate", lambda sequence, circular, run=None: rows)
    with tool_settings.override({(C.TOOL, "use_plannotate"): False}):
        assert not any(e.origin == "pLannotate" for e in C.run(ed).elements)

    def gone(*args, **kwargs):
        raise plannotate_tool.NotInstalled("pLannotate is not installed.")
    monkeypatch.setattr(plannotate_tool, "annotate", gone)
    r = C.run(ed)
    assert about_parts(r) == [("info", "pLannotate was not used: pLannotate is not installed.")]
    assert [u.promoter.origin for u in r.units] == ["predicted"], "without pLannotate's promoter the motif is what is left"


def test_13_06_unit_features_keep_their_geometry_and_survive_a_file_round_trip(tmp_path):
    """A transcription unit written as a feature: its +1, its thin promoter piece and thick transcript, on both strands
    and across the origin (a plain mRNA is not a unit); its own display switch; and a file saved under an earlier
    name of the program (/OpenDNA_tu, /OpenGenEdit_tu) reads as the same units and is saved with today's key, while exports leave the
    program's qualifier out."""
    ed = construct([("Pcons", "promoter", PROMOTER, 1), ("rbs", "RBS", RBS, 1), ("gfp", "CDS", gene(), 1),
                    ("T1", "terminator", T1, 1), (None, "", filler(150, 30), 1), ("Prev", "promoter", PROMOTER, -1),
                    (None, "", filler(100, 31), 1)])
    ed.add_features([C.unit_feature(u, ed.length) for u in C.run(ed).units])

    # --- geometry on both strands and across the origin ---
    fwd = next(f for f in ed.features if units.is_tu(f) and f.strand > 0)
    g = units.geometry(fwd, ed.length, True)
    tss = len(PROMOTER)
    assert g.tss == tss and g.stopped and g.end == len(PROMOTER + RBS + gene() + T1)
    assert g.pieces == [(0, tss, False), (tss, g.end, True)], "thin over the promoter, thick from +1"
    rev = next(f for f in ed.features if units.is_tu(f) and f.strand < 0)
    g = units.geometry(rev, ed.length, True)
    assert not g.stopped, "nothing stops it: it runs on (all round the circle)"
    p_end = len(PROMOTER + RBS + gene() + T1) + 150   # Prev's left end, where +1 is on the minus strand
    assert g.tss == p_end
    thick = [(a, b) for a, b, heavy in g.pieces if heavy]
    thin = [(a, b) for a, b, heavy in g.pieces if not heavy]
    assert thin == [(p_end, p_end + len(PROMOTER))] and sum(b - a for a, b in thick) == ed.length - len(PROMOTER)
    assert rev.spans == [(472, 472 + ed.length)], "a full turn starting inside the sequence is one range that crosses the origin"
    plain = next(f for f in ed.features if f.label == "gfp")
    assert units.geometry(plain, ed.length, True) is None and units.tu_of(plain) is None, "a plain feature is not a unit"

    # --- units have a display switch of their own, apart from the mRNA type ---
    assert sum(units.is_tu(f) for f in ed.shown) == 2
    ed.set_display(units=False)
    assert not any(units.is_tu(f) for f in ed.shown)
    assert exports.project_meta(ed, "x.dnatelier")["display"]["units"] is False
    ed.set_display(hidden_kinds={"mRNA"}, units=True)
    assert sum(units.is_tu(f) for f in ed.shown) == 2, "hiding the mRNA type leaves units to their own switch"

    # --- the file: the new key, and units saved under the old one still read back the same ---
    new, old = tmp_path / "new.gb", tmp_path / "old.gb"
    ed.doc.save_genbank(str(new))
    text = new.read_text(encoding="utf-8")
    assert "/DNAtelier_tu=" in text and "OpenGenEdit" not in text, "new files carry the new key"
    before = [units.geometry(f, ed.length, True) for f in ed.features if units.is_tu(f)]
    for old_key in ("OpenDNA_tu", "OpenGenEdit_tu"):   # what earlier names of the program wrote: read as today's key, and saved so
        old.write_text(text.replace("/DNAtelier_tu=", f"/{old_key}="), encoding="utf-8")
        assert old_key in old.read_text(encoding="utf-8")
        back = Editor(Document(str(old)), old)
        after = [units.geometry(f, back.length, True) for f in back.features if units.is_tu(f)]
        assert len(after) == 2 and after == before, "the old units read back exactly as the new ones"
        back.doc.save_genbank(str(old))
        assert old_key not in old.read_text(encoding="utf-8") and "/DNAtelier_tu=" in old.read_text(encoding="utf-8")
    assert sum(units.is_tu(f) for f in back.shown) == 2
    back.set_display(units=False)
    assert not any(units.is_tu(f) for f in back.shown)
    assert units.TU_KEY not in exports.gff3_text(ed), "the program's own qualifier stays out of exports"
    assert "_tu=" not in exports.gff3_text(back) and "_tu" not in exports.tbl_text(back)


def test_13_07_each_cell_has_its_own_promoters_terminators_and_start_rules():
    """A promoter's name says which cell it works in (a table from pLannotate's own names, and patterns for labels people write),
    a plasmid is judged in each cell it has a promoter for (yeast and plant cells beside animal ones), a terminator ends only the
    units of its own cell, a second CDS of a eukaryotic mRNA needs an IRES, and an ATG with a good context before the first CDS
    is noted."""
    # --- names ---
    names = {"CMV promoter": (C.ANIMAL, N.POL2), "hPGK promoter": (C.ANIMAL, N.POL2), "polyhedrin promoter": (C.ANIMAL, N.POL2),
             "CeU6 promoter": (C.ANIMAL, N.POL3), "ADH1 promoter": (C.YEAST, N.POL2), "SNR52 promoter": (C.YEAST, N.POL3),
             "CaMV 35S promoter": (C.PLANT, N.POL2), "NOS promoter": (C.PLANT, N.POL2), "AtU6 promoter": (C.PLANT, N.POL3),
             "T7 promoter": (C.BACTERIA, "phage"), "araBAD promoter": (C.BACTERIA, "bacterial"), "Pcons": (C.BACTERIA, "bacterial"),
             "TEF1 promoter": (C.YEAST, N.POL2), "hEF1a promoter": (C.ANIMAL, N.POL2)}
    assert {k: C.promoter_host(k) for k in names} == names
    assert [C.terminator_host(x) for x in ("CYC1 terminator", "NOS terminator", "IE1 terminator", "rrnB T1 terminator", "T7Te terminator", "tR?")] == [
        C.YEAST, C.PLANT, C.ANIMAL, C.BACTERIA, C.BACTERIA, C.BACTERIA]

    # --- a yeast unit and a plant unit, each ended by a terminator of its own cell (the animal polyA is accepted by both) ---
    y = "ATGA" + gene(seed=21)[4:]   # (an A at -1 and at -3 below: a strong yeast context)
    ed = construct([("ADH1 promoter", "promoter", filler(200, 71), 1), (None, "", "AAA", 1), ("yg", "CDS", y, 1),
                    ("NOS terminator", "terminator", filler(60, 72), 1), ("CYC1 terminator", "terminator", filler(60, 73), 1),
                    (None, "", filler(80, 74), 1), ("CaMV 35S promoter", "promoter", filler(200, 75), 1), (None, "", KOZAK, 1),
                    ("pg", "CDS", "ATGG" + gene(seed=22)[4:], 1), ("CYC1 b", "terminator", filler(60, 76), 1),
                    ("NOS b", "terminator", filler(60, 77), 1)])
    r = C.run(ed)
    assert r.hosts == (C.BACTERIA, C.YEAST, C.PLANT)
    by = {u.promoter.label: u for u in r.units}
    assert by["ADH1 promoter"].terminator.label == "CYC1 terminator" and by["ADH1 promoter"].host == C.YEAST
    assert by["CaMV 35S promoter"].terminator.label == "NOS b" and by["CaMV 35S promoter"].host == C.PLANT
    v = {c.feature.label: c for c in r.cds}
    assert v["yg"].hosts[C.YEAST].verdict == C.YES and "strong A-rich" in v["yg"].hosts[C.YEAST].rbs.label, v["yg"].hosts[C.YEAST].reasons
    assert v["yg"].hosts[C.PLANT].verdict == C.NO and "no plant promoter upstream" in v["yg"].hosts[C.PLANT].reasons[0]
    assert v["pg"].hosts[C.PLANT].verdict == C.YES and v["pg"].hosts[C.YEAST].verdict == C.NO and v["pg"].host == C.PLANT
    no_end = verdicts(construct([("ADH1 promoter", "promoter", filler(200, 71), 1), (None, "", "AAA", 1), ("yg", "CDS", y, 1),
                                 (None, "", filler(80, 78), 1)], circular=False))["yg"].hosts[C.YEAST]
    assert no_end.verdict == C.UNLIKELY and "no terminator downstream" in no_end.reasons[0]

    # --- a second CDS of an animal-cell mRNA needs an IRES ---
    g1, g2 = "ATGG" + gene(seed=23)[4:], "ATGG" + gene(seed=24)[4:]
    cassette = lambda between: construct([("CMV promoter", "promoter", filler(200, 79), 1), (None, "", KOZAK, 1), ("g1", "CDS", g1, 1),  # noqa: E731
                                          *between, (None, "", KOZAK, 1), ("g2", "CDS", g2, 1), ("pA", "polyA_signal", POLYA, 1)])
    both = verdicts(cassette([("IRES", "misc_feature", filler(120, 80), 1)]))
    assert both["g1"].hosts[C.ANIMAL].verdict == both["g2"].hosts[C.ANIMAL].verdict == C.YES
    one = verdicts(cassette([(None, "", filler(120, 80), 1)]))
    assert one["g1"].hosts[C.ANIMAL].verdict == C.YES
    g2_euk = one["g2"].hosts[C.ANIMAL]
    assert g2_euk.verdict == C.UNLIKELY and "no IRES or 2A peptide between it and g1" in g2_euk.reasons[0], g2_euk.reasons
    # pLannotate calls its IRES elements misc_feature; one of them is found as an element
    assert any(e.kind == C.IRES for e in C.run(cassette([("IRES", "misc_feature", filler(120, 80), 1)])).elements)

    # --- an upstream ATG: noted when its context is adequate or strong, ignored when weak ---
    cds = "ATGG" + gene(seed=25)[4:]
    note = lambda utr: verdicts(construct([("CMV promoter", "promoter", filler(200, 81), 1), (None, "", utr + KOZAK, 1),   # noqa: E731
                                           ("g", "CDS", cds, 1), ("pA", "polyA_signal", POLYA, 1)]))["g"].hosts[C.ANIMAL]
    strong = note("GCCATGGGT")
    assert strong.verdict == C.LIKELY and any(x.startswith("upstream ATG") and "strong Kozak" in x for x in strong.reasons), strong.reasons
    weak = note("TTTATGAAT")
    assert weak.verdict == C.YES and not any("upstream ATG" in x for x in weak.reasons), weak.reasons
    assert note("").verdict == C.YES

    # --- a polyA signal very far from its promoter ---
    far = verdicts(construct([("CMV promoter", "promoter", filler(200, 82), 1), (None, "", KOZAK, 1), ("g", "CDS", cds, 1),
                              (None, "", filler(3200, 83), 1), ("pA", "polyA_signal", POLYA, 1)]))["g"].hosts[C.ANIMAL]
    assert any("very long transcript" in x for x in far.reasons), far.reasons


def test_13_08_selection_genes_are_recognised_by_name_and_counted_per_cell():
    """A plasmid needs a way to be kept in its cell: what the Plasmid Checkup recognises as a selection gene (only a curated list of
    names and aliases in the label or gene, and of product names in the product; a note, a drug name or the word "resistance"
    never makes one, nor does a repressor or a look-alike), in which cells it selects (only where it is Expressed or Likely,
    auxotrophy genes only in yeast the plasmid has a promoter for), and the plasmid checks that follow: none recognised
    for bacteria is a warning, none for an animal / yeast / plant cell an info, several in one cell an info naming them."""
    # --- by name or alias: each selects in bacteria ---
    for label in ("AmpR", "Ampicilin", "bla", "KanR", "KmR", "nptI", "NeoR/KanR", "CmR", "Cm(R)", "cat", "TcR", "SmR", "aadA", "GmR", "TpR", "ApmR",
                  "HygR", "BleoR", "ble"):
        assert not said(with_genes(label), "selection"), label
    # --- not selection genes (or not in bacteria): the plasmid has an origin and none, so it is warned. A note never counts: it may name a
    # drug or say "resistant" about anything (the cases a review found in pLannotate's own names and notes) ---
    for label in ("TetR", "SacB", "ecDHFR", "gfp", "BSD", "PuroR", "BlpR", "NrsR", "NatR", "URA3", ("mEos4a", "fixation-resistant"),
                  ("other", "fixation-resistant protein"), ("other", "tetracycline repressor: binds tetO, resistance to nothing"),
                  ("mygene", "kanamycin resistance"), ("mygene", "confers resistance to something"), ("mCherry", "chloramphenicol"),
                  ("lacZα", "ampicillin"), ("mRFP", "resistant to acid"), ("ccdB", "toxin; resistant gyrase"),
                  ("X", "Methicillin-resistant protein"), ("dksA", "suppresses ampicillin sensitivity"),
                  "Ampicillin resistance", "kanamycin resistance", "tetracycline repressor", "tetR"):
        assert said(with_genes(label), "selection") == [("warning", NO_SELECTION)], label
    # --- by product: the spelled-out names only, in the product qualifier; the same words in a note or another product do not count ---
    chosen = lambda *qualifiers: N.selection(list(qualifiers))   # noqa: E731
    for product, drug in (("beta-lactamase", "ampicillin"), ("aminoglycoside phosphotransferase", "kanamycin"),
                          ("chloramphenicol acetyltransferase", "chloramphenicol"), ("neomycin phosphotransferase", "neomycin, kanamycin, G418"),
                          ("puromycin N-acetyltransferase", "puromycin"), ("hygromycin B phosphotransferase", "hygromycin B"),
                          ("blasticidin S deaminase", "blasticidin"), ("tetracycline efflux/resistance protein", "tetracycline"),
                          ("streptomycin 3''-adenylyltransferase", "spectinomycin, streptomycin"),
                  ("chloramphenicol acetyl transferase", "chloramphenicol"), ("puromycin N-acetyl transferase", "puromycin"),
                  ("neomycin phospho-transferase", "neomycin, kanamycin, G418"), ("streptomycin 3''-adenylyl transferase", "spectinomycin, streptomycin")):
        assert chosen(("label", "x"), ("product", product)).drug == drug, product
        assert chosen(("label", "x"), ("note", product)) is None, product
    for qualifiers in ([("label", "mdtQ"), ("product", "multidrug resistance protein")], [("label", "capture"), ("product", "capture protein")],
                       [("label", "tetM"), ("product", "tetracycline repressor protein")], [("label", "TetR"), ("product", "beta-lactamase")],
                       [("label", "ycaI"), ("product", "metallo-beta-lactamase superfamily inner membrane protein")],   # (the E. coli genome's own genes)
                       [("label", "dacD"), ("product", "trifunctional D-alanyl-D-alanine carboxypeptidase DacD / beta-lactamase / carboxypeptidase")],
                       [("gene", "tpr"), ("product", "protamine-like protein")]):
        assert N.selection(qualifiers) is None, qualifiers
    assert chosen(("label", "x"), ("product", "Beta-lactamase TEM")).drug == "ampicillin" and chosen(("gene", "TpR")).drug == "trimethoprim"
    for label in ("tetA", "tet(A)", "tetA(C)", "HygroR", "BlastR", "ZeoR", "BleoR"):
        assert chosen(("label", label)) is not None, label
    assert chosen(("label", "tet(A)")).drug == "tetracycline" and chosen(("label", "Ampicilin")).drug == "ampicillin"   # (the one misspelling a file carries)
    assert chosen(("label", "ptrA"), ("product", "protease III")) is None, "E. coli's ptrA is protease III, not the Aspergillus marker"
    assert chosen(("label", "x"), ("product", "pyrithiamine resistance protein")).cells == (C.YEAST,)
    assert N.selection([("label", "AmpR"), ("note", "x")]).cells == (C.BACTERIA,) and N.selection([("gene", "bla")]).drug == "ampicillin"
    assert not said(with_genes("gfp", ori=False), "selection"), "no origin in bacteria: no need to select there"

    # --- a recognised gene that is not expressed does not count, and the check says so ---
    ed = construct([("ori", "rep_origin", filler(300, 90), 1), (None, "", filler(60, 1), 1), ("CmR", "CDS", gene(seed=5), 1),
                    (None, "", filler(60, 2), 1)])
    c = verdicts(ed)["CmR"]
    assert c.hosts[C.BACTERIA].verdict == C.NO, c.hosts[C.BACTERIA].reasons
    assert said(ed, "selection") == [("warning", f"CmR is a selection gene but is {C.NO} in bacteria")]

    # --- several in one cell: an info naming them, not a warning ---
    assert said(with_genes("AmpR", "KanR", "CmR"), "selection") == [("info", "3 selection genes select in bacteria: AmpR, KanR, CmR")]
    assert said(with_genes("AmpR", "gfp", "bla"), "selection") == [("info", "2 selection genes select in bacteria: AmpR, bla")]

    # --- animal cells: AmpR alone is fine in bacteria and is said not to select in the cell the CMV promoter works in ---
    cmv = [("CMV promoter", "promoter", filler(200, 79), 1), (None, "", KOZAK, 1), ("g", "CDS", "ATGG" + gene(seed=23)[4:], 1), ("pA", "polyA_signal", POLYA, 1)]
    ed = construct([("ori", "rep_origin", filler(300, 90), 1), ("P0", "promoter", PROMOTER, 1), (None, "", RBS, 1), ("AmpR", "CDS", gene(seed=40), 1),
                    ("T0", "terminator", T1, 1), (None, "", filler(60, 95), 1)] + cmv)
    assert C.run(ed).hosts == (C.BACTERIA, C.ANIMAL)
    assert said(ed, "selection") == [("info", "no selection gene recognised for animal cells (fine for transient expression)")]
    neo = [("CMV promoter", "promoter", filler(200, 79), 1), (None, "", KOZAK, 1), ("NeoR", "CDS", "ATGG" + gene(seed=23)[4:], 1), ("pA", "polyA_signal", POLYA, 1)]
    ed = construct([("ori", "rep_origin", filler(300, 90), 1), ("P0", "promoter", PROMOTER, 1), (None, "", RBS, 1), ("AmpR", "CDS", gene(seed=40), 1),
                    ("T0", "terminator", T1, 1), (None, "", filler(60, 95), 1)] + neo)
    assert not said(ed, "selection"), "NeoR selects in animal cells (and in bacteria, where AmpR is the only one that is expressed)"

    # --- yeast: URA3 counts only when the plasmid has a yeast promoter; without the gene, the info ---
    yeast = lambda label: construct([("ori", "rep_origin", filler(300, 90), 1), ("P0", "promoter", PROMOTER, 1), (None, "", RBS, 1),   # noqa: E731
                                     ("AmpR", "CDS", gene(seed=40), 1), ("T0", "terminator", T1, 1), (None, "", filler(60, 95), 1),
                                     ("ADH1 promoter", "promoter", filler(200, 71), 1), (None, "", "AAA", 1), (label, "CDS", "ATGA" + gene(seed=21)[4:], 1),
                                     ("CYC1 terminator", "terminator", filler(60, 73), 1)])
    assert C.run(yeast("URA3")).hosts == (C.BACTERIA, C.YEAST) and not said(yeast("URA3"), "selection")
    assert said(yeast("yg"), "selection") == [("info", "no selection gene recognised for yeast / fungi (fine for transient expression)")]
    only = with_genes("URA3")
    assert C.run(only).hosts == (C.BACTERIA,) and said(only, "selection") == [("warning", NO_SELECTION)], "no yeast promoter: URA3 selects nowhere here"


def test_13_09_interference_notes_and_the_order_of_the_plasmid_checks():
    """Notes (info, never a change of verdict) on a transcript that runs through a replication origin, over genes of the other
    strand, or out of a terminator that is not shown to be intrinsic into a promoter or gene; the origin remarks are plasmid
    checks too, and the warnings come before the infos."""
    g = gene()
    P, R, G = len(PROMOTER), len(RBS), len(g)
    verdicts_of = lambda ed: {(c.feature.label, c.verdict) for c in C.run(ed).cds}   # noqa: E731

    # --- through an origin on the unit's strand (and not one on the other strand); the verdicts are those of the same file without it ---
    parts = lambda strand: [("P", "promoter", PROMOTER, 1), ("rbs", "RBS", RBS, 1), ("g", "CDS", g, 1), ("ori", "rep_origin", filler(300, 90), strand), ("T1", "terminator", T1, 1)]   # noqa: E731
    ed = construct(parts(1))
    r = C.run(ed)
    (note,) = [c for c in r.checks if "transcribes through" in c.text]
    assert note.severity == "info" and note.text.startswith("P transcribes through the ori origin") and note.where == (P + R + G, P + R + G + 300), note
    assert not said(construct(parts(-1)), "transcribes through")
    plain = construct([("P", "promoter", PROMOTER, 1), ("rbs", "RBS", RBS, 1), ("g", "CDS", g, 1), (None, "", filler(300, 90), 1), ("T1", "terminator", T1, 1)])
    assert verdicts_of(ed) == verdicts_of(plain) == {("g", C.YES)}
    # a unit with no terminator runs all round the plasmid: through the origin that lies before its promoter
    wrap = construct([("ori", "rep_origin", filler(300, 90), 1), ("P", "promoter", PROMOTER, 1), ("rbs", "RBS", RBS, 1), ("g", "CDS", g, 1)])
    assert said(wrap, "P transcribes through the ori origin")

    # --- over genes of the other strand: one note per unit, listing them (also those the unit reaches by going round the origin) ---
    ed = construct([("a0", "CDS", gene(seed=7), -1), ("P", "promoter", PROMOTER, 1), ("rbs", "RBS", RBS, 1), ("g", "CDS", g, 1), ("a1", "CDS", gene(seed=2), -1),
                    ("a2", "CDS", gene(seed=3), -1), ("T1", "terminator", T1, 1), ("b", "CDS", gene(seed=4), -1), (None, "", filler(60, 5), 1)])
    (note,) = [c for c in C.run(ed).checks if "antisense" in c.text and c.text.startswith("P transcribes")]   # (the promoters predicted in the genes are units too)
    assert note.severity == "info" and "a1, a2" in note.text and "a0" not in note.text and "b," not in note.text and note.where is not None, note
    assert [c for c in C.run(ed).cds if c.feature.label == "g"][0].verdict == C.YES
    ed = construct([("a0", "CDS", gene(seed=7), -1), ("P", "promoter", PROMOTER, 1), ("rbs", "RBS", RBS, 1), ("g", "CDS", g, 1)])
    assert "a0" in said(ed, "P transcribes over", "antisense")[0][1], "no terminator: the transcript goes round the plasmid to the gene before its promoter"

    # --- out of a terminator that is not intrinsic into a promoter or a gene: the only barrier before it ---
    rho = ("Trho", "terminator", filler(60, 99), 1)
    follow = lambda *between, strand=1: construct([("P", "promoter", PROMOTER, 1), ("rbs", "RBS", RBS, 1), ("g", "CDS", g, 1), rho, *between,   # noqa: E731
                                                   ("P2", "promoter", PROMOTER, strand), ("rbs", "RBS", RBS, 1), ("g2", "CDS", gene(seed=2), strand), ("T2", "terminator", T1, 1)])
    ed = follow((None, "", filler(500, 98), 1))
    assert [u.ending for u in C.run(ed).units if u.promoter.label == "P"] == ["rho-dependent?"]
    (note,) = [c for c in C.run(ed).checks if "read-through" in c.text]
    assert note.severity == "info" and note.text.startswith("Trho is not shown to be intrinsic") and "P2" in note.text and note.where == (P + R + G, P + R + G + 60), note
    assert not said(follow((None, "", filler(3200, 98), 1)), "read-through"), "beyond 3000 bp"
    assert not said(follow((None, "", filler(100, 98), 1), ("T9", "terminator", T1, 1), (None, "", filler(100, 97), 1)), "read-through"), "another terminator in between"
    assert not said(follow((None, "", filler(500, 98), 1), strand=-1), "read-through"), "the next promoter is on the other strand"
    intrinsic = construct([("P", "promoter", PROMOTER, 1), ("rbs", "RBS", RBS, 1), ("g", "CDS", g, 1), ("T1", "terminator", T1, 1), (None, "", filler(500, 98), 1),
                           ("P2", "promoter", PROMOTER, 1), ("rbs", "RBS", RBS, 1), ("g2", "CDS", gene(seed=2), 1), ("T2", "terminator", T1, 1)])
    assert not said(intrinsic, "read-through")
    # across the origin of the sequence: the terminator is last, the promoter it can read into first
    wrapped = construct([("P2", "promoter", PROMOTER, 1), ("rbs", "RBS", RBS, 1), ("g2", "CDS", gene(seed=2), 1), ("T2", "terminator", T1, 1), (None, "", filler(300, 98), 1),
                         ("P", "promoter", PROMOTER, 1), ("rbs", "RBS", RBS, 1), ("g", "CDS", g, 1), rho])
    assert "P2" in said(wrapped, "read-through")[0][1]

    # --- the origin remarks are plasmid checks too, and the warnings come first ---
    ed = construct([("ori", "rep_origin", filler(300, 90), 1), ("p15A ori", "rep_origin", filler(300, 91), 1), ("pUC ori", "rep_origin", filler(300, 92), 1),
                    ("P", "promoter", PROMOTER, 1), ("rbs", "RBS", RBS, 1), ("g", "CDS", g, 1), ("T1", "terminator", T1, 1), ("a", "CDS", gene(seed=2), -1)])
    r = C.run(ed)
    texts = {c.text: c.severity for c in r.checks}
    assert set(r.origin_notes) <= set(texts)
    assert texts[next(x for x in r.origin_notes if x.startswith("origins of different groups"))] == "info"
    assert texts[next(x for x in r.origin_notes if "ColE1 group" in x)] == "warning"
    levels = [c.severity for c in r.checks]
    assert "warning" in levels and "info" in levels and levels == sorted(levels, key={"warning": 0, "info": 1}.get)


def canned(monkeypatch, *rows):
    """pLannotate answers with these rows (never the real one)."""
    monkeypatch.setattr(plannotate_tool, "annotate", lambda sequence, circular, run=None: list(rows))


def prow(name, kind, s, e, fragment=False, strand=1):
    return {"name": name, "kind": kind, "start": s, "end": e, "strand": strand, "identity": 1.0, "match": 1.0, "database": "snapgene", "fragment": fragment, "note": ""}


def phase_one(ed, choose=lambda proposal: proposal.ticked):
    """(the chain's result, its phase 1 proposal): the checkup run as its phases run it, `choose` picking what each phase applies."""
    r = PH.run_chain(ed, choose=choose)
    return r, r.phases[0]


def test_13_10_phase_1_proposes_the_library_and_pLannotate_parts_and_what_is_ticked_is_what_the_verdicts_read(monkeypatch):
    """The names the rules look up are the features of the working copy, never a silent substitution: phase 1 lists what the library and
    pLannotate find as rows (a new feature, or an update of the file's feature on the same bases), the ticked rows are applied to the copy only,
    and the units and verdicts read the copy. A hit that is not ticked is invisible to them; the document is never changed."""
    P, R, G = len(PROMOTER), len(RBS), len(gene(seed=40))
    ori = ("ori", "rep_origin", filler(300, 90), 1)
    parts = lambda label: [ori, ("P0", "promoter", PROMOTER, 1), (None, "", RBS, 1), (label, "CDS", gene(seed=40), 1), ("T0", "terminator", T1, 1), (None, "", filler(60, 95), 1)]   # noqa: E731
    cds_at = 300 + P + R
    selected = lambda r: [c for c in r.checks if "selection" in c.text]   # noqa: E731
    # --- pLannotate is not installed: no row, and one info check says so ---
    ed = construct(parts("unkgene"))
    r, one = phase_one(ed)
    assert one.rows == [] and (one.plannotate.name, one.applied) == ("missing", (0, 0, 0))
    assert [(c.severity, c.text) for c in r.checks if "pLannotate" in c.text] == [("info", "pLannotate was not used: pLannotate is not installed.")]
    assert [(c.severity, c.text) for c in selected(r)] == [("warning", NO_SELECTION)]
    # --- a CDS the file calls "unkgene" that pLannotate calls AmpR over the same bases: an update row, ticked; the copy has AmpR, the file is untouched ---
    kept = [(f.kind, f.label, tuple(f.spans), tuple(f.qualifiers)) for f in ed.features]
    canned(monkeypatch, prow("AmpR", "CDS", cds_at, cds_at + G))
    r, one = phase_one(ed)
    (row,) = one.rows
    assert (row.name, row.update.label, row in one.ticked, one.applied) == ("AmpR", "unkgene", True, (0, 0, 1))
    assert not selected(r) and not [c for c in r.checks if "pLannotate" in c.text]
    copy_cds = [f for f in r.copy.features if f.kind == "CDS"]
    assert [f.label for f in copy_cds] == ["AmpR"] and ("note", "Replaced unkgene") in copy_cds[0].qualifiers
    assert [(f.kind, f.label, tuple(f.spans), tuple(f.qualifiers)) for f in ed.features] == kept and [e.label for e in r.elements if e.kind == "CDS"] == [], "the file is untouched"
    # --- the user unticks the row: the copy keeps unkgene and the verdicts read it ---
    r, one = phase_one(ed, choose=lambda proposal: [])
    assert one.applied == (0, 0, 0) and [(c.severity, c.text) for c in selected(r)] == [("warning", NO_SELECTION)]
    # --- the same gene with no promoter: the AmpR the rows give is a selection gene, and that gene is not expressed ---
    dead = construct([ori, (None, "", filler(60, 1), 1), ("unkgene", "CDS", gene(seed=5), 1), (None, "", filler(60, 2), 1)])
    canned(monkeypatch, prow("AmpR", "CDS", 360, 360 + G))
    assert [c.text for c in selected(PH.run_chain(dead))] == [f"AmpR is a selection gene but is {C.NO} in bacteria"]
    # --- a fragment of a gene pLannotate finds over no feature of the file is a row, never ticked (like Detect Features); the user may tick it, and it is
    # still no gene the plasmid makes: it has no verdict ---
    canned(monkeypatch, prow("CmR", "CDS", 300, 360, fragment=True))
    r, one = phase_one(dead)
    assert [x.name for x in one.rows] == ["CmR (fragment)"] and one.ticked == [] and one.applied == (0, 0, 0)
    assert [f.label for f in r.copy.features if f.kind == "CDS"] == ["unkgene"]
    r = PH.run_chain(dead, choose=lambda proposal: proposal.rows)
    assert [f.label for f in r.copy.features if f.kind == "CDS"] == ["unkgene", "CmR (fragment)"] and [c.feature.label for c in r.cds] == ["unkgene"]
    # --- both names known and different: the row is listed but not ticked, and the file's name stays ---
    canned(monkeypatch, prow("KanR", "CDS", cds_at, cds_at + G))
    r, one = phase_one(construct(parts("AmpR")))
    assert [(x.name, x.update.label, x in one.ticked) for x in one.rows] == [("KanR", "AmpR", False)] and one.applied == (0, 0, 0)
    assert not selected(r) and [f.label for f in r.copy.features if f.kind == "CDS"] == ["AmpR"]
    # --- the same name in another case is the same feature; a name the rules read alike is not a change either ---
    canned(monkeypatch, prow("ampr", "CDS", cds_at, cds_at + G))
    assert phase_one(construct(parts("AmpR")))[1].ticked == []
    canned(monkeypatch, prow("AmpR (bla, TEM-1)", "CDS", cds_at, cds_at + G))
    assert phase_one(construct(parts("AmpR")))[1].ticked == [], "two names the rules read alike (the same drug) are not a difference"
    # --- a real name the rules do not read ("gfp") over the very sequence of a part is replaced all the same: the old name and notes are kept in a note ---
    # (the file's reading frame, genetic code and colour stay on it)
    canned(monkeypatch, prow("AmpR", "CDS", cds_at, cds_at + G))
    ed = construct(parts("gfp"))
    f = next(x for x in ed.features if x.kind == "CDS")
    ed.edit_features([(f.index, (f.kind, f.location, list(f.qualifiers) + [("codon_start", "1"), ("transl_table", "11"), ("ApEinfo_fwdcolor", "#123456")]))])
    r, one = phase_one(ed)
    assert one.applied == (0, 0, 1) and not selected(r)
    quals = [f for f in r.copy.features if f.kind == "CDS"][0].qualifiers
    assert ("note", "Replaced gfp") in quals and {("codon_start", "1"), ("transl_table", "11"), ("ApEinfo_fwdcolor", "#123456")} <= set(quals)
    # --- a promoter: an unknown name over "CMV promoter" puts the unit in animal cells under the new name; a fragment is never ticked ---
    plain = construct([("my_prom", "promoter", filler(100, 70), 1), (None, "", filler(30, 71), 1)])
    canned(monkeypatch)
    assert [u.host for u in C.run(plain).units] == [C.BACTERIA]
    canned(monkeypatch, prow("CMV promoter", "promoter", 0, 100))
    r, one = phase_one(plain)
    assert [(u.host, u.promoter.label, u.promoter.origin) for u in r.units] == [(C.ANIMAL, "CMV promoter", "pLannotate")] and one.applied == (0, 0, 1)
    assert [u.host for u in phase_one(plain, choose=lambda proposal: [])[0].units] == [C.BACTERIA], "not ticked: the rules never see it"
    canned(monkeypatch, prow("CMV promoter", "promoter", 0, 100, fragment=True))
    r, one = phase_one(plain)
    assert [u.host for u in r.units] == [C.BACTERIA] and one.ticked == [] and len(one.rows) == 1
    # a small hit inside a much larger file promoter is another part, not a name for it: a row of its own, not an update, not ticked
    canned(monkeypatch, prow("CMV promoter", "promoter", 0, 100))
    big = construct([("my_prom", "promoter", filler(1000, 70), 1), (None, "", filler(30, 71), 1)])
    r, one = phase_one(big)
    assert [(x.update, x in one.ticked) for x in one.rows] == [(None, False)] and [u.host for u in r.units] == [C.BACTERIA]
    # two hits that cover most of the file's feature but not its very bases are both update rows, unticked; the one the user ticks is the one applied
    canned(monkeypatch, prow("trc promoter", "promoter", 0, 85), prow("CMV promoter", "promoter", 5, 100))
    r, one = phase_one(plain)
    assert [(x.name, x.update.label) for x in one.rows] == [("trc promoter", "my_prom"), ("CMV promoter", "my_prom")] and one.ticked == []
    r, one = phase_one(plain, choose=lambda proposal: proposal.rows[1:])
    assert [(u.host, u.promoter.label) for u in r.units] == [(C.ANIMAL, "CMV promoter")] and one.applied == (0, 0, 1)
    # --- an origin and a terminator are updated the same way: the origin table and the unit's ending read the new names ---
    canned(monkeypatch, prow("pUC ori", "rep_origin", 0, 300), prow("NOS terminator", "terminator", 340, 389))
    nos = construct([("ori2x", "rep_origin", filler(300, 90), 1), (None, "", filler(40, 91), 1), ("tt", "terminator", T1, 1),
                     ("CaMV 35S promoter", "promoter", filler(100, 70), 1), (None, "", filler(30, 71), 1), ("tt", "terminator", T1, 1)])
    r, one = phase_one(nos)
    assert [o.name for o in r.origins] == ["pUC"] and one.applied == (0, 0, 2)
    assert [u.terminator.label if u.terminator else None for u in r.units] == ["NOS terminator"], "a plant terminator ends the plant promoter's unit"
    # --- the built-in library alone (pLannotate off) is a source too ---
    ara = [r_[2].upper() for r_ in (line.rstrip("\n").split("\t") for line in (ROOT / "app" / "parts" / "ncbi_vectors.tsv").open(encoding="utf-8")) if r_[0] == "araBAD promoter"][0]
    lib = construct([("my_prom", "promoter", ara, 1), (None, "", filler(60, 73), 1)])
    with tool_settings.override({(C.TOOL, "use_plannotate"): False}):
        r, one = phase_one(lib)
        assert [(x.name, x.update.label) for x in one.ticked] == [("araBAD promoter", "my_prom")] and one.plannotate.name == "off"
        assert r.units[0].notes == ["arabinose-inducible, glucose-repressed (the host must provide the regulator)"]
        assert r.phases[0].rows[0].origin == annotation.OWN
    # --- "Use library parts" off: phase 1 proposes nothing ---
    with tool_settings.override({(C.TOOL, "library"): False}):
        assert phase_one(lib)[1].rows == []


def test_13_11_phase_2_proposes_the_motifs_ticked_and_the_copy_carries_what_is_accepted():
    """Promoters, terminators and RBS predicted from their motifs are proposals of phase 2 (all ticked), written into the working copy as
    features with a note saying they are predicted; the verdicts read them like any feature and no longer carry a doubt for them. An RBS is
    looked for only where a bacterial unit reaches a CDS with none; nothing is proposed where a feature already is. Unticked, they do not exist for
    the verdicts. What the phases did to the copy is what Add to Document replays on the document."""
    g = gene()
    whole = PROMOTER + "AAAC" + RBS + g + "AAAC" + T1
    ed = construct([(None, "", filler(150, 3), 1), (None, "", whole, 1), (None, "", filler(150, 4), 1)])
    s = 150 + len(PROMOTER + "AAAC" + RBS)
    ed.add_features([("CDS", f"{s + 1}..{s + len(g)}", [("label", "g")])])
    before = [(f.kind, f.label, tuple(f.spans)) for f in ed.features]
    r = PH.run_chain(ed)
    two = r.phases[1]
    assert sorted(e.kind for e in two.rows) == ["RBS", "promoter", "terminator"] and two.ticked == two.rows and two.applied == 3
    assert [(f.kind, f.label) for f in r.copy.features if f.kind != "CDS"] == [("promoter", "predicted promoter"), ("RBS", "predicted RBS"), ("terminator", "predicted terminator")] or \
        sorted(f.kind for f in r.copy.features) == ["CDS", "RBS", "promoter", "terminator"]
    note = lambda f: dict(f.qualifiers)["note"]   # noqa: E731
    assert all(note(f).startswith("predicted: ") for f in r.copy.features if f.kind != "CDS")
    (c,) = r.cds
    assert c.verdict == C.YES and not any("predicted" in x for x in c.reasons) and c.hosts[C.BACTERIA].rbs.origin == "predicted"
    assert [(f.kind, f.label, tuple(f.spans)) for f in ed.features] == before, "the document is not changed"
    # --- unticked: nothing exists for the verdicts ---
    r = PH.run_chain(ed, choose=lambda proposal: proposal.ticked if proposal.number == 1 else [])
    assert r.phases[1].applied == 0 and r.cds[0].verdict == C.NO and r.units == []
    # --- the predicted promoter unticked takes the RBS predicted for it with it (an RBS is predicted assuming the promoter): neither is applied, the
    # terminator is; the verdict is the one of a CDS no promoter reaches ---
    untick = lambda *kinds: (lambda proposal: proposal.ticked if proposal.number == 1 else [e for e in proposal.ticked if e.kind not in kinds])   # noqa: E731
    r = PH.run_chain(ed, choose=untick("promoter"))
    assert r.phases[1].applied == 1 and sorted(f.kind for f in r.copy.features) == ["CDS", "terminator"] and r.units == []
    assert r.cds[0].verdict == C.NO and r.cds[0].reasons == ["no bacterial promoter upstream on this strand"]
    assert PH.supported(r.copy, [e for e in two.rows if e.kind == "RBS"]) == [], "supported: the RBS rows whose promoter is applied"
    assert [e.kind for e in PH.supported(PH.WorkingCopy(ed), two.rows)] == [e.kind for e in two.rows], "all ticked: nothing dropped"
    assert PH.run_chain(ed, choose=lambda proposal: proposal.ticked if proposal.number == 1 else [e for e in proposal.ticked if e.kind == "RBS"]).phases[1].applied == 0, \
        "the RBS alone, no promoter reaching its CDS: not applied either"
    # --- the RBS only where a bacterial unit reaches a CDS that has none; a promoter that is annotated stops the prediction of its own ---
    bare = construct([("Pcons", "promoter", PROMOTER, 1), (None, "", "AAAC" + RBS, 1), ("g", "CDS", g, 1), ("T1", "terminator", T1, 1)])
    assert [e.kind for e in PH.run_chain(bare).phases[1].rows] == ["RBS"]
    kept = PH.run_chain(bare, choose=untick("promoter", "terminator"))
    assert kept.phases[1].applied == 1 and kept.cds[0].verdict == C.YES, "a promoter that is annotated keeps the RBS predicted for it"
    nothing = construct([(None, "", filler(300, 5), 1), ("g", "CDS", g, 1), (None, "", filler(100, 6), 1)])
    assert PH.run_chain(nothing).phases[1].rows == []
    annotated = construct([("Pcons", "promoter", PROMOTER, 1), ("rbs", "RBS", "AAAC" + RBS, 1), ("g", "CDS", g, 1), ("T1", "terminator", T1, 1)])
    assert PH.run_chain(annotated).phases[1].rows == [], "everything is annotated: nothing to find"
    # --- the setting off: phase 2 proposes nothing; too long a sequence: it says so ---
    with tool_settings.override({(C.TOOL, "predict"): False}):
        assert PH.run_chain(ed).phases[1].rows == []
    with tool_settings.override({(C.TOOL, "max_predict"): 0}):
        r = PH.run_chain(ed)
        assert r.phases[1].rows == [] and r.note.startswith("Over 0 kb")
    # --- what the phases did to the copy, replayed on the document, gives the document the copy's features in one undo step ---
    r = PH.run_chain(ed)
    ed.edit_features(r.copy.changes)
    assert [(f.kind, f.label, tuple(f.spans)) for f in ed.features] == [(f.kind, f.label, tuple(f.spans)) for f in r.copy.features]
    ed.undo()
    assert [(f.kind, f.label, tuple(f.spans)) for f in ed.features] == before


def test_13_12_a_checkup_with_the_library_is_the_same_whether_the_phases_are_chained_or_run_one_by_one():
    """checkup.run is the phases chained with their defaults: the same verdicts as phase 1, phase 2, then conclude on a copy, step by step
    (what the window does); the working copy has the document's features at the same indexes (so a feature a verdict names is the document's)."""
    path = ROOT / "demo" / "pBAD30_eilR.gb"
    ed = Editor(Document(str(path)), path)
    chained = C.run(ed)
    copy = PH.WorkingCopy(ed)
    assert [(f.index, f.kind, f.label) for f in copy.features] == [(f.index, f.kind, f.label) for f in ed.features] and copy.length == ed.length
    first = PH.annotate(copy)
    PH.apply_annotation(copy, first.ticked)
    second = PH.find_elements(copy)
    PH.apply_elements(copy, second.ticked)
    by_hand = PH.conclude(copy, first)
    shown = lambda r: ([(c.feature.label, c.verdict) for c in r.cds], [(u.promoter.label, u.terminator and u.terminator.label) for u in r.units],  # noqa: E731
                       [(c.severity, c.text) for c in r.checks], [(o.element.label, o.name) for o in r.origins])
    assert shown(chained) == shown(by_hand)
    assert [x.name for x in chained.phases[0].rows] == [x.name for x in first.rows]
