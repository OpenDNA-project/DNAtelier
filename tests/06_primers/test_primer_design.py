"""Primers: the checks and their limits, where a primer comes from (the file, the database, or designed here) and what
that changes, designing a pair across the origin of a circle, and the files written for ordering."""

import csv
import os
import random
import tempfile
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ["DNATELIER_DATA_DIR"] = tempfile.mkdtemp(prefix="dnatelier_test_")

import pytest
from dnatelier_core import Document
import primer_db
import primer_panel as PP
import tool_settings
from editor import Editor, reverse_complement
from history_panel import group
from hover import describe_primer
from primer_db import add_primers, db
from sequence_view import PRIMER_COLOR, TEMP_COLOR, primer_color

DEFAULT_LIMITS = {"tm_low": 52.0, "tm_high": 65.0, "tm_margin": 7.0, "gc_low": 40, "gc_high": 60, "gc_margin": 10,
                  "clamp_min": 1, "clamp_max": 3, "run_max": 4, "hairpin_warn3": -2.0, "hairpin_warn": -3.0,
                  "hairpin_bad": -6.0, "dimer3_warn": -5.0, "dimer_warn": -9.0, "dimer3_bad": -8.0, "dimer_bad": -12.0, "tm_window": 5.0}
rng = random.Random(21)
SEQ = "".join(rng.choice("ACGT") for _ in range(600))
DBONLY, MINE, BOTH, TEMP = SEQ[50:74], SEQ[150:174], SEQ[250:274], SEQ[350:374]


@pytest.fixture(autouse=True)
def private_primer_db(tmp_path, monkeypatch):
    """A primer database of this file's own: these tests add primers to it."""
    monkeypatch.setattr(primer_db, "_db", primer_db.PrimerDB(tmp_path / "primers.tsv"))


def random_dna(n, seed):
    r = random.Random(seed)
    return "".join(r.choice("ACGT") for _ in range(n))


def editor_of(seq, circular=False, path="t.gb"):
    return Editor(Document.new_sequence("t", seq, circular), Path(path))


@pytest.fixture
def checks(monkeypatch):
    """primer_checks with the documented default limits, the default salt conditions, no genome and a Tm we choose."""
    limits = dict(DEFAULT_LIMITS)
    tm = {"value": 60.0}
    monkeypatch.setattr(PP, "limit", lambda key: limits[key])
    monkeypatch.setattr(PP, "conditions", lambda: {p.key: p.default for p in tool_settings.TOOLS[primer_db.PCR]})
    monkeypatch.setattr(PP, "melting_temp", lambda seq: tm["value"])
    monkeypatch.setattr(PP, "genome", lambda: None)
    ed = editor_of(random_dna(400, 9))

    def run(seq, name=None):
        result = PP.primer_checks(ed, seq)
        return {n: lv for n, lv, _ in result} if name is None else next(lv for n, lv, _ in result if n == name)
    run.limits, run.tm = limits, tm
    return run


def gc_primer(n_gc, n=20):
    body = list("G" * n_gc + "A" * (n - n_gc))
    random.Random(3).shuffle(body)
    return "".join(body)


def make(tmp_path, name="o.gb"):
    """An editor whose file stores MINE and BOTH; the database has DBONLY and BOTH; TEMP is designed here, not saved."""
    doc = Document.new_sequence("o", SEQ, True)
    doc.add_features([("primer_bind", "151..174", [("label", "mine"), ("note", "sequence: " + MINE)]),
                      ("primer_bind", "251..274", [("label", "both"), ("note", "sequence: " + BOTH)])])
    add_primers(None, [("dbonly", DBONLY), ("both", BOTH)])
    ed = Editor(doc, tmp_path / name)
    ed.set_extra([], [("temp", TEMP)])
    return ed


def sites(ed):
    return {s.label: s for s in ed.primer_sites}


def test_06_16_primer_check_levels_follow_their_limits(checks):
    """The documented defaults are what the settings declare and live in the data folder; the Tm, GC, 3' clamp, hairpin
    and self-dimer levels change exactly at their thresholds and move with the limits; the verdicts roll up and a short
    primer has none."""
    # --- the limits are the declared defaults, and the settings live in the data folder, not the registry ---
    from PySide6.QtCore import QSettings
    import storage
    s = tool_settings.store()
    assert s.format() == QSettings.IniFormat and Path(s.fileName()) == storage.data_dir() / "settings.ini"
    assert {p.key: p.default for p in tool_settings.TOOLS[PP.CHECKS]} == DEFAULT_LIMITS
    assert [PP.band(v, 52, 65, 7) for v in (51.9, 52, 65, 65.1, 72, 72.1, 45, 44.9)] == \
        ["warn", "ok", "ok", "warn", "warn", "bad", "warn", "bad"]

    # --- Tm ---
    seq = "ACGTAGCTAGCTAGGATCCA"
    for tm, level in [(51.9, "warn"), (52.0, "ok"), (58.0, "ok"), (65.0, "ok"), (65.1, "warn"), (72.0, "warn"), (72.1, "bad"),
                      (45.0, "warn"), (44.9, "bad"), (20.0, "bad")]:
        checks.tm["value"] = tm
        assert checks(seq, "Tm") == level, tm
    checks.limits["tm_low"], checks.limits["tm_margin"] = 55.0, 2.0      # the limits are the settings: moving them moves the verdict
    checks.tm["value"] = 53.0
    assert checks(seq, "Tm") == "warn"
    checks.tm["value"] = 52.9
    assert checks(seq, "Tm") == "bad"

    # --- GC ---
    checks.limits.update(DEFAULT_LIMITS)
    got = {k: checks(gc_primer(k), "GC") for k in (4, 5, 6, 7, 8, 12, 13, 14, 15, 20)}   # of 20 bases: 5 % per base
    assert got == {4: "bad", 5: "bad", 6: "warn", 7: "warn", 8: "ok", 12: "ok", 13: "warn", 14: "warn", 15: "bad", 20: "bad"}
    checks.limits["gc_low"], checks.limits["gc_margin"] = 45, 5
    assert [checks(gc_primer(k), "GC") for k in (8, 9, 10)] == ["warn", "ok", "ok"]
    assert checks("gcgcgcgcATATATAT", "GC") == "ok"   # lower case counts as the same bases (50 %)

    # --- 3' clamp ---
    checks.limits.update(DEFAULT_LIMITS)
    ends = {"ATATA": 0, "ATATG": 1, "AGCTA": 2, "AGCTG": 3, "CGCTG": 4, "GCGCG": 5}
    assert {n: checks("ACTGATGCATGACAT" + end, "3′ clamp") for end, n in ends.items()} == \
        {0: "warn", 1: "ok", 2: "ok", 3: "ok", 4: "warn", 5: "warn"}
    checks.limits["clamp_max"] = 4
    assert checks("ACTGATGCATGACAT" + "CGCTG", "3′ clamp") == "ok"

    # --- hairpin and self-dimer, and the exact edge where the limit crosses the primer's own ΔG ---
    checks.limits.update(DEFAULT_LIMITS)
    clean, loop, strong = "ATGCCGATTAGCCTAGCAAGTCCGA", "GGATCCAAAAAGGATCC", "GCGCGCGCAAAAGCGCGCGC"
    assert checks(clean, "Hairpin") == "ok" and checks(clean, "Self-dimer") == "ok"
    assert checks(loop, "Hairpin") == "warn" and checks(strong, "Hairpin") == "bad"     # usual limit (3' end < -2 or any < -3), then < -6
    assert checks(loop, "Self-dimer") == "warn" and checks("ACGCGTACGCGTACGCGT", "Self-dimer") == "bad"   # ΔG -7.2 (3' end), then -23.6
    structure = PP.structure(strong)
    checks.limits["hairpin_bad"] = structure["hairpin"] - 0.01
    assert checks(strong, "Hairpin") == "warn"
    checks.limits["hairpin_bad"] = structure["hairpin"] + 0.01
    assert checks(strong, "Hairpin") == "bad"
    d = PP.structure("ACGCGTACGCGTACGCGT")
    checks.limits.update(dimer3_bad=d["self3"] - 0.01, dimer_bad=d["self"] - 0.01)
    assert checks("ACGCGTACGCGTACGCGT", "Self-dimer") == "warn"
    checks.limits["dimer3_bad"] = d["self3"] + 0.01
    assert checks("ACGCGTACGCGTACGCGT", "Self-dimer") == "bad"
    checks.limits.update(dimer3_bad=-50.0, dimer_bad=d["self"] + 0.01)     # only the "anywhere" limit
    assert checks("ACGCGTACGCGTACGCGT", "Self-dimer") == "bad"

    # --- the verdicts roll up and short primers have none ---
    assert PP.primer_checks(editor_of("ACGT" * 50), "ACGT") == [("Primer", "info", "Type at least 8 bases.")]
    assert PP.worst([("a", "ok", ""), ("b", "warn", ""), ("c", "info", "")]) == "warn"
    assert PP.worst([("a", "ok", ""), ("b", "bad", ""), ("c", "warn", "")]) == "bad"
    assert PP.worst([("a", "info", "")]) == "info" and PP.worst([]) == "info"
    html = PP.checks_html([("Tm", "ok", "60.0 °C"), ("GC", "bad", "10 %")])
    assert PP.MARKS["ok"][0] in html and PP.MARKS["bad"][0] in html and "60.0 °C" in html


def test_06_33_hairpin_and_dimer_energies_agree_with_primer3():
    """The hairpin and self-dimer energies behind the check levels, on 16 single oligos and 4 pairs, are within a per-case
    tolerance of Primer3's thal (the Rust port follows a newer thal than primer3-py ships, so the tolerance is not zero).
    Needs primer3-py (a test-only dependency): without it the test is reported as skipped."""
    primer3 = pytest.importorskip("primer3")   # a test-only dependency (pip install primer3-py)
    from dnatelier_core import dimer, hairpin
    p3 = dict(mv_conc=50, dv_conc=1.5, dntp_conc=0.6, dna_conc=50, temp_c=37)   # the conditions the app passes (50 nM primer)
    salt = dict(na_mm=50.0, mg_mm=1.5, dntp_mm=0.6)
    # Primer3 is the oracle, but not an exact one: primer3-py ships thal of Primer3 2.6.1, and the core follows the main branch, which
    # changed it (a mismatched internal loop counts only when both closing pairs are followed by a mismatch, one end term per helix end
    # instead of the sum of two dangling ends, tetraloop entropies, the salt correction inside the alignment, duplex initiation -5.6
    # instead of -5.7 cal/(K mol)). So the tolerances (kcal/mol) are per case, the largest deviation measured plus a margin:
    # 0.25 / 0.1 where the structures do not touch those changes (a hairpin gets a constant 0.21 less in 2.6.1 when its 3' base is paired:
    # it counts one pair less for the salt), more where they do (reason in the last column).
    cases = [   # oligo, hairpin tolerance, self-dimer tolerance, measured deviation hairpin / self-dimer
        ("GGCGATCAAAAATGATCGCC", 0.6, 0.1),        # perfect hairpin, loop 5          0.52 / 0.03
        ("CCGGATCGAAAAAATCCGG", 0.25, 0.1),        # perfect hairpin, loop 6          0.21 / 0.03
        ("GCGGATCGAAATCCGCACT", 0.1, 0.1),         # perfect hairpin, loop 3          0.00 / 0.03
        ("GCGCTCAAAAAGCGAGC", 0.1, 1.6),           # a mismatch in the stem           0.00 / 1.48 (2.6.1 over-credits a loop with pairing neighbours)
        ("GCGCGACAAAAAGCGCGC", 0.25, 0.1),         # a one-base bulge                 0.21 / 0.03
        ("GGCGTAATCAAAAAGAGTGCGCC", 0.25, 0.1),    # a 2 x 2 internal loop            0.21 / 0.03
        ("CCGGTAACATAAAAAGTTAACCGG", 0.1, 1.3),    # a 3 x 1 internal loop            0.01 / 1.20 (same)
        ("AGCTGACTCGAGTCAGCT", 0.25, 0.5),         # a 3' self-dimer                  0.21 / 0.40 (end terms)
        ("ACGTAAACTGCGCAGTTT", 0.25, 0.1),         # a GC 3' self-dimer               0.21 / 0.03
        ("ACACGTCAGCACGAAACTTGTT", 0.1, 0.7),      # a clean primer                   0.00 / 0.67 (end terms)
        ("AGCGGATAACAATTTCACACAGGA", 0.1, 0.2),    # a clean primer, none stable      0.00 / 0.12
        ("GTAAAACGACGGCCAGT", 0.1, 0.7),           # M13 forward                      0.00 / 0.59 (end terms)
        ("GCCGGCGCCGGCGGCCGCGC", 0.35, 0.1),       # GC rich                          0.30 / 0.03
        ("TTTAAATTTAAATATATTTAAA", 0.25, 0.1),     # AT rich                          0.21 / 0.03
        ("TTTTTTTTTTAAAAAAAAAA", 0.1, 0.5),        # T10 A10, duplex with overhangs   0.00 / 0.40 (end terms)
        ("CAGTCGGAGTCCGACTG", 1.0, 0.1),           # a mismatched stem and loop       0.89 / 0.03
    ]
    for oligo, hairpin_tol, dimer_tol in cases:
        want_h, want_d = (min(0.0, f(oligo, output_structure=False, **p3).dg / 1000) for f in (primer3.calc_hairpin, primer3.calc_homodimer))
        got_h, got_d = hairpin(oligo, **salt)[0], dimer(oligo, oligo, **salt)[0]
        assert abs(got_h - want_h) <= hairpin_tol, (oligo, "hairpin", got_h, want_h)
        assert abs(got_d - want_d) <= dimer_tol, (oligo, "self-dimer", got_d, want_d)
    # two different oligos (the pair of a PCR, and the two ends of a long insert): deviation 0.35, 0.95, 0.82 and 0.03
    for a, b, tol in [("AGCGGATAACAATTTCACACAGGA", "CAGGAAACAGCTATGAC", 0.5), ("GTAAAACGACGGCCAGT", "CAGGAAACAGCTATGAC", 1.1),
                      ("ACACGTCAGCACGAAACTTGTT", "GCCGGCGCCGGCGGCCGCGC", 1.0),
                      ("GGATCCGAATTCATGGTGAGCAAGGGCGAGGAG", "CTCCTCGCCCTTGCTCACCATGAATTCGGATCC", 0.1)]:
        want = min(0.0, primer3.calc_heterodimer(a, b, **p3).dg / 1000)
        got, got_end = dimer(a, b, **salt)
        assert abs(got - want) <= tol and got <= got_end <= 0.0, (a, b, got, want)


def test_06_17_where_a_primer_comes_from_decides_how_it_is_kept(tmp_path):
    """The four origins (database only, file, both, designed here) get their flags, their colour and their place in the
    display filter; Import to This Sequence is offered for the ones that are not in the file and is one undo step; an
    imported, a designed and a newly made primer are all written to the file and come back as the file's own."""
    ed = make(tmp_path)
    # --- the flags and colour of each origin ---
    s = sites(ed)
    assert set(s) == {"dbonly", "mine", "both", "temp"}
    assert (s["dbonly"].from_db, s["dbonly"].from_file, s["dbonly"].provisional) == (True, False, True)
    assert (s["mine"].from_db, s["mine"].from_file, s["mine"].provisional) == (False, True, False)
    assert (s["both"].from_db, s["both"].from_file, s["both"].provisional) == (True, True, False), "in both: the file's style wins"
    assert (s["temp"].temporary, s["temp"].provisional) == (True, True)
    assert primer_color(s["dbonly"]) == primer_color(s["temp"]) == TEMP_COLOR, "the database primer looks like a temporary one"
    assert primer_color(s["mine"]) == primer_color(s["both"]) == PRIMER_COLOR

    # --- the display filter keeps each source apart ---
    ed.set_display(primers=True, db_primers=True)
    assert {x.label for x in ed.drawn_primers} == {"dbonly", "mine", "both", "temp"}
    ed.set_display(file_primers=False)
    assert {x.label for x in ed.drawn_primers} == {"dbonly"}
    ed.set_display(file_primers=True, db_primers=False)   # a designed primer goes with "this sequence"
    assert {x.label for x in ed.drawn_primers} == {"mine", "both", "temp"}
    ed.set_display(primers=False)
    assert ed.drawn_primers == []
    ed.set_display(primers=True, db_primers=True)

    # --- which primers can be imported, and importing one is a single undo step ---
    assert ed.primers_to_import(["dbonly", "temp", "both"]) == [("dbonly", DBONLY), ("temp", TEMP)]
    steps = len(ed.doc.history()[0])
    ed.import_primers([("dbonly", DBONLY)])
    assert len(ed.doc.history()[0]) == steps + 1, "one undo step"
    assert [t for _, _, t in group(ed.doc.history()[0])][-1] == "Imported primer dbonly to this sequence"
    site = sites(ed)["dbonly"]
    assert site.from_file and not site.provisional and primer_color(site) == PRIMER_COLOR, "now a regular primer annotation"
    assert "in this file" in describe_primer(ed, site.key)
    assert ed.primers_to_import(["dbonly"]) == [], "it is in the file now"
    assert ed.undo()
    assert sites(ed)["dbonly"].provisional and "not in this file" in describe_primer(ed, sites(ed)["dbonly"].key)
    assert ed.redo() and not sites(ed)["dbonly"].provisional

    # --- what is written to the file, and what comes back ---
    ed.import_primers([("temp", TEMP)])
    assert not sites(ed)["temp"].provisional, "a temporary primer becomes the file's too"
    ed.save(tmp_path / "o.gb")
    stored = {f.label for f in Document(str(tmp_path / "o.gb")).features() if f.kind == "primer_bind"}
    assert stored == {"mine", "both", "dbonly", "temp"}, "a primer only in the database would not be written"
    db().remove(["dbonly"])            # not even in the database any more: the file still has it
    back = Editor(Document(str(tmp_path / "o.gb")), tmp_path / "o.gb")
    s = sites(back)
    assert all(s[n].from_file and not s[n].provisional for n in ("dbonly", "temp", "mine", "both")), "all regular after reload"
    assert [x for x in sites(make(tmp_path, "p.gb")).values() if x.label == "temp" and x.provisional], \
        "a fresh editor on the unsaved document still has the designed primer as temporary"
    # a primer made here is the file's
    made = make(tmp_path, "m.gb")
    add_primers(made, [("madehere", SEQ[450:474])], in_file=True)
    assert not sites(made)["madehere"].provisional
    made.save(tmp_path / "m.gb")
    assert "madehere" in {f.label for f in Document(str(tmp_path / "m.gb")).features() if f.kind == "primer_bind"}


def test_06_18_primers_are_designed_for_a_target_at_or_across_the_origin_of_a_circle(tmp_path):
    """On a circular sequence the designer looks through the origin: a target at base 1, at the last base, or one that
    passes the origin gets pairs whose primers are the template's own bases and whose product holds the whole target. A
    linear sequence has nothing before base 1."""
    from primer_design import design
    seq = random_dna(3000, 5)
    n = len(seq)
    ed = Editor(Document.new_sequence("c", seq, True), tmp_path / "c.gb")
    for start, end in [(0, 200), (n - 200, n), (n - 100, n + 100)]:
        for window in (0, 40):
            pairs = design(ed, start, end, window=window, tm_tolerance=None if window == 0 else 5)   # (no Tm limit on a fixed place)
            assert pairs, (start, end, window)
            for p in pairs:
                f, r = p["fwd"], p["rev"]
                assert (seq * 2)[f["start"]:f["end"]] == f["seq"] and (seq * 2)[r["start"]:r["end"]] == reverse_complement(r["seq"])
                before, after = (start - f["start"]) % n, (r["end"] - end) % n   # template between each primer's 5' end and the target
                assert before <= window and after <= window
                assert p["size"] == before + (end - start) + after
                if window == 0:
                    assert p["size"] == end - start   # the product is exactly the selection
    linear = Editor(Document.new_sequence("l", seq, False), tmp_path / "l.gb")
    assert design(linear, 0, 200) and design(linear, 500, 700)
    assert design(linear, 0, 10) == []   # a target shorter than a primer


def test_06_19_the_files_written_for_ordering(tmp_path):
    """The IDT plate file fills down its columns and starts a new plate after 96 oligos, carries the scale and the
    purification on every row, and the plain name/sequence file writes the names as they are; nothing is written for an
    empty order."""
    read = lambda path: list(csv.reader(open(path, encoding="utf-8", newline="")))
    rows = lambda n: [{"name": f"P{i}", "sequence": "ACGTACGTAC", "note": "", "added": ""} for i in range(n)]
    # --- the wells fill down the columns before moving right ---
    [out] = primer_db.export_order(rows(10), tmp_path / "o.csv")
    table = read(out)
    assert table[0] == ["Well Position", "Name", "Sequence", "Scale", "Purification"]
    assert [r[0] for r in table[1:]] == ["A1", "B1", "C1", "D1", "E1", "F1", "G1", "H1", "A2", "B2"]
    # --- more than 96 oligos continue on a second plate, starting again at A1 ---
    written = primer_db.export_order(rows(100), tmp_path / "o.csv")
    assert [w.name for w in written] == ["o_plate1.csv", "o_plate2.csv"]
    first, second = read(written[0]), read(written[1])
    assert len(first) - 1 == 96 and first[-1][0] == "H12"
    assert len(second) - 1 == 4 and second[1][0] == "A1" and second[1][1] == "P96"
    # --- the scale and the purification are on every row ---
    [out] = primer_db.export_order(rows(2), tmp_path / "s.csv", scale="100nm", purification="HPLC")
    assert {tuple(r[3:]) for r in read(out)[1:]} == {("100nm", "HPLC")}
    # --- odd names and degenerate bases ---
    odd = [{"name": 'fwd, "A" primer', "sequence": "ACGTACGT", "note": "", "added": ""}]
    [plate] = primer_db.export_order(odd, tmp_path / "p.csv")
    [plain] = primer_db.export_order(odd, tmp_path / "q.csv", primer_db.ORDER_FORMATS[1])
    assert read(plate)[1][1] == 'fwd, "A" primer' and read(plain) == [['fwd, "A" primer', "ACGTACGT"]]
    broken = [{"name": "a\tb\nc", "sequence": "ACGTACGT", "note": "", "added": ""}]
    [out] = primer_db.export_order(broken, tmp_path / "r.csv", primer_db.ORDER_FORMATS[1])
    assert read(out) == [["a b c", "ACGTACGT"]], "a tab or a line break in a name becomes a space"
    [out] = primer_db.export_order([{"name": "deg", "sequence": "acgtNNRYacgt", "note": "", "added": ""}],
                                   tmp_path / "d.csv", primer_db.ORDER_FORMATS[1])
    assert read(out) == [["deg", "ACGTNNRYACGT"]], "degenerate bases are exported as they are"
    # --- an empty order is refused and writes nothing ---
    empty = tmp_path / "empty"
    empty.mkdir()
    with pytest.raises(ValueError):
        primer_db.export_order([], empty / "o.csv")
    assert not os.listdir(empty)


def test_06_20_one_ruleset_scores_every_primer_and_the_designer_ranks_by_it(tmp_path, monkeypatch):
    """The checks of the Primers panel, the PCR designer and the Assembly/KLD oligos are the one function with the one set of
    limits: the score counts each check's distance outside its ✓ band in its own unit, a ✗ adds BAD, and the designer's lazy
    best-first scan settles exactly the candidates a full scan would, so a unique primer is never lost behind 25 repeated ones."""
    import assembly
    import primer_design as PD
    from primer_panel import BAD, intrinsic_checks, score, specificity_checks

    # --- the score is the distance outside each ✓ band, in the documented units ---
    clean = "ACACGTCAGCACGAAACTTGTT"    # inside every band: Tm 61.5, GC 45 %, 1 G/C in the last 5, no run, no structure
    base = intrinsic_checks(clean)
    assert {lv for _, lv, _ in base} == {"ok"} and score(base) == 0.0, "a primer inside every band scores 0"
    tm_now = PP.melting_temp(clean)
    with tool_settings.override({(PP.CHECKS, "tm_high"): tm_now - 3}):      # 3 °C too warm: 1 point per °C
        assert score(intrinsic_checks(clean)) == pytest.approx(3.0)
    gc_now = 100 * sum(c in "GC" for c in clean) / len(clean)
    with tool_settings.override({(PP.CHECKS, "gc_high"): gc_now - 10}):     # 10 % too rich: 1 point per 5 %
        assert score(intrinsic_checks(clean)) == pytest.approx(2.0)
    with tool_settings.override({(PP.CHECKS, "clamp_max"): 0}):             # the last 5 bases hold 1 G/C: 1 point each
        assert score(intrinsic_checks(clean)) == pytest.approx(1.0)
    run = "ACACGTCAGCTTTTTTCTTGTT"   # a run of 6: 2 points per base over the most allowed, and nothing once it is allowed
    assert PP.longest_run(run) == 6 and PP.longest_run(clean) <= 4
    with tool_settings.override({(PP.CHECKS, "run_max"): 6}):
        allowed = score(intrinsic_checks(run))
    assert score(intrinsic_checks(run)) == pytest.approx(allowed + 4.0 + BAD), "2 per base over the most allowed, and two over is a cross"
    assert [lv for n, lv, _ in intrinsic_checks(run) if n == "Run"] == ["bad"]
    with tool_settings.override({(PP.CHECKS, "run_max"): 5}):   # one over: a question mark, the same 2 points per base
        assert [lv for n, lv, _ in intrinsic_checks(run) if n == "Run"] == ["warn"]
        assert score(intrinsic_checks(run)) == pytest.approx(allowed + 2.0)
    strong = "GCGCGCGCAAAAGCGCGCGC"                                        # a hairpin past the ✗ limit
    assert PP.worst(intrinsic_checks(strong)) == "bad" and score(intrinsic_checks(strong)) > BAD

    # --- the designer, the Primers panel and an Assembly oligo all read that one function ---
    seq = random_dna(1200, 11)
    ed = editor_of(seq)
    c = PD.candidate(clean, 60.0, PP.conditions(), float("inf"))
    assert c["penalty"] == pytest.approx(abs(c["tm"] - 60.0) + score(intrinsic_checks(clean)))
    panel = {n: lv for n, lv, _ in PP.primer_checks(ed, clean)}
    oligo = {n: lv for n, lv, _ in assembly.oligo_checks(("o", clean, len(clean), ""), ed.doc)}
    for name in ("Tm", "GC", "3′ clamp", "Run", "Hairpin", "Self-dimer", "Binds here", "Non-specific (sequence)"):
        assert panel[name] == oligo[name], name

    # --- an off-target site costs how far above the minimum Tm of a site it melts ---
    nonspecific = lambda doc: next(c for c in specificity_checks(doc, clean) if c[0] == "Non-specific (sequence)")
    twice = Document.new_sequence("t", seq[:300] + clean + seq[300:600] + clean + seq[600:], False)
    assert nonspecific(twice)[1] == "bad", "the whole primer binding twice is a cross"
    swap = {"A": "C", "C": "A", "G": "T", "T": "G"}
    decoy = "".join(swap[c] for c in clean[-15:-12]) + clean[-12:]   # its last 12 bases, then mismatches: a priming site, not a binding one
    primes = Document.new_sequence("p", seq[:300] + clean + seq[300:600] + decoy + seq[600:], False)
    assert nonspecific(primes)[1] == "ok", "a site that melts below the minimum Tm of a site is not an off-target"
    with tool_settings.override({(primer_db.BINDING, "min_tm"): 20.0}):   # warm enough to count: the off-target Tm calculator decides
        off = nonspecific(primes)
        site = next(h for h in primes.binding_sites(clean, 0, 12, **PP.tm_rule()) if h[0] >= 600)
        assert off[1] == "warn" and off.excess > 0 and off.excess == pytest.approx(PP.site_melts(primes, clean, site) - 20.0)
        # the three scans (binds here, the whole annealing part, the 3' end) are each made once, side by side, and answer as before
        asked = []

        class Watch:
            def __init__(self, doc):
                self.doc = doc

            def binding_sites(self, *args, **kw):
                asked.append(args)
                return self.doc.binding_sites(*args, **kw)

            def __getattr__(self, name):
                return getattr(self.doc, name)
        seed3, exact, mismatches = PP.binding()
        seed, mm = PP.homology_settings()
        assert specificity_checks(Watch(primes), clean) == specificity_checks(primes, clean)
        assert sorted(asked) == sorted([(clean, mismatches, seed3, exact), (clean, 0, len(clean)), (clean, mm, seed)])

    # --- the lazy best-first scan settles exactly what a full scan would, whatever the cut would have dropped ---
    block = random_dna(300, 3)
    start, apart = 480, 222                       # the target, and the one base by which the second copy of the block differs
    copy = block[:apart] + ("A" if block[apart] != "A" else "C") + block[apart + 1:]
    twin = Editor(Document.new_sequence("r", random_dna(200, 99) + block + random_dna(200, 98) + copy + random_dna(200, 97), False),
                  tmp_path / "r.gb")
    side = []
    for a in range(start - 60, start + 1):        # the forward candidates of `design` with a 60 bp window
        for length in range(18, 26):
            got = PD.candidate(twin.doc.sequence(a, a + length).upper(), 60.0, PP.conditions(), float("inf"))
            if got:
                got.update(raw=a)
                side.append(got)
    side.sort(key=lambda c: c["penalty"])
    fresh = lambda cs: [dict(c, notes=list(c["notes"])) for c in cs]
    cut = fresh(side[:PD.KEEP])                   # what the old designer judged: the best KEEP by their own checks, and no others
    for c in cut:
        c["penalty"] += score(specificity_checks(twin.doc, c["seq"]))
    settled = PD.settle(twin.doc, fresh(side))
    assert min(c["penalty"] for c in cut) > settled[0]["penalty"] + 5,         "every one of the best KEEP primes in both copies here; the clean primer is the one just outside"
    every = sorted(({**c, "penalty": c["penalty"] + score(specificity_checks(twin.doc, c["seq"]))} for c in side),
                   key=lambda c: c["penalty"])[:PD.KEEP]
    assert [c["seq"] for c in settled] == [c["seq"] for c in every], "the same answer as scoring every candidate"
    scored = {"n": 0}
    real = PD.specificity_checks
    monkeypatch.setattr(PD, "specificity_checks", lambda doc, s: (scored.update(n=scored["n"] + 1), real(doc, s))[1])
    assert [c["seq"] for c in PD.settle(twin.doc, fresh(side))] == [c["seq"] for c in every] and scored["n"] < len(side),         "and it stops before scoring them all"
    assert PD.design(twin, start, start + 200, window=60, tm_tolerance=None), "pairs are still found in the repeated stretch"


def test_06_21_designed_pairs_are_listed_best_first_and_scored_by_the_pair_rule(tmp_path, monkeypatch):
    """The pairs `design` lists are best first, and each penalty is its two primers' penalties, the Tm difference and the score of
    the pair's heterodimer check: how far the ΔG is below the dimer ? limits (anywhere and at the 3' ends), plus what a ✗ costs."""
    from dnatelier_core import dimer
    import primer_design as PD
    from primer_design import design, salt
    ed = Editor(Document.new_sequence("r", random_dna(1500, 8), False), tmp_path / "r.gb")
    pairs = design(ed, 600, 800, window=40, count=10, tm_tolerance=5)
    assert len(pairs) == 10 and pairs.more, "ten listed, and more existed"

    def pair_term(f, r):   # the heterodimer's share, computed here from the two ΔG and the four limits
        anywhere, end = dimer(f["seq"], r["seq"], **salt(PP.conditions()))
        bad = end < PP.limit("dimer3_bad") or anywhere < PP.limit("dimer_bad")
        return max(0.0, PP.limit("dimer3_warn") - end) + max(0.0, PP.limit("dimer_warn") - anywhere) + (PP.BAD if bad else 0.0)
    for p in pairs:
        f, r = p["fwd"], p["rev"]
        assert p["penalty"] == pytest.approx(f["penalty"] + r["penalty"] + abs(f["tm"] - r["tm"]) + pair_term(f, r))
        assert PP.pair_check(f["seq"], r["seq"]).excess + (PP.BAD if PP.pair_check(f["seq"], r["seq"])[1] == "bad" else 0) == pytest.approx(pair_term(f, r)), \
            "the check the PCR panel shows for the pair is the one that ranks it"
    # --- the Tm window of a search around the target is the setting (5 °C by default), not a fixed number ---
    assert [(p["fwd"]["seq"], p["rev"]["seq"]) for p in PD.design_region(ed.doc, 600, 800, window=40)] == [(p["fwd"]["seq"], p["rev"]["seq"]) for p in pairs[:5]]
    asked = []
    monkeypatch.setattr(PD, "limit", lambda key: 2.5 if key == "tm_window" else PP.limit(key))
    monkeypatch.setattr(PD, "design", lambda *a, **k: asked.append(k["tm_tolerance"]) or [])
    PD.design_region(ed.doc, 600, 800, window=40), PD.design_region(ed.doc, 600, 800, window=0)
    assert asked == [2.5, None], "the setting when a window is searched; any Tm on a fixed place"
    monkeypatch.undo()
    penalties = [p["penalty"] for p in pairs]
    assert penalties == sorted(penalties) and penalties[0] < penalties[-1], "lowest first, and not all alike"

    # --- the 3' cross-dimer term on its own: on a template where no pair's 3' ends stick (min dimer3 -1.9, limit -5.0 kcal/mol)
    # the term is 0 and there is no note; plant the same GC-rich 8-mer in both primer ends (the forward primers end inside it, the
    # reverse primers start inside it) and the pairs that stick pay limit - dimer3 on top of the two primers and the Tm difference ---
    base = random_dna(1500, 8)
    plain = design(Editor(Document.new_sequence("p", base, False), tmp_path / "p.gb"), 300, 400, window=0, count=500, tm_tolerance=None)
    assert plain and not any("cross-dimer" in n for p in plain for n in p["notes"])
    assert all(p["penalty"] == pytest.approx(p["fwd"]["penalty"] + p["rev"]["penalty"] + abs(p["fwd"]["tm"] - p["rev"]["tm"])) for p in plain)
    planted = base[:313] + "GCGCCGCG" + base[321:379] + "GCGCCGCG" + base[387:]
    stuck = design(Editor(Document.new_sequence("s", planted, False), tmp_path / "s.gb"), 300, 400, window=0, count=500, tm_tolerance=None)
    found = [p for p in stuck if any("cross-dimer" in n for n in p["notes"])]
    assert found, "some pairs now stick at the 3' ends"
    for p in found:
        without_term = p["fwd"]["penalty"] + p["rev"]["penalty"] + abs(p["fwd"]["tm"] - p["rev"]["tm"])
        assert p["penalty"] == pytest.approx(without_term + pair_term(p["fwd"], p["rev"])) and p["penalty"] > without_term + 0.1
    assert any(PP.pair_check(p["fwd"]["seq"], p["rev"]["seq"])[1] == "bad" and p["penalty"] >= PP.BAD for p in found), "a ✗ pair pays the ✗"
    # the 18 nt + 18 nt pair, worked by hand: dimer3 = -7.5, so the term is -5.0 - (-7.5) = 2.5 on top of 14.25 (its other costs)
    both18 = next(p for p in found if len(p["fwd"]["seq"]) == len(p["rev"]["seq"]) == 18)
    assert both18["penalty"] - (both18["fwd"]["penalty"] + both18["rev"]["penalty"] + abs(both18["fwd"]["tm"] - both18["rev"]["tm"])) == pytest.approx(2.5, abs=0.05)
    assert any(n.startswith("cross-dimer ΔG") and "(3′ end -7.5)" in n for n in both18["notes"]), "the note is the check's own text"
