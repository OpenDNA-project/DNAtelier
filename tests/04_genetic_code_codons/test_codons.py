"""Codon work: recoding a CDS for a codon usage table without ever changing the protein, reading a CDS under two genetic
codes, and the usage tables themselves (the built-in tables counted from RefSeq, CSV in and out, tables of your own, the adaptation
index). The tables a test makes up are made up."""

import os
import random
import re
import tempfile
from pathlib import Path
from types import SimpleNamespace

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ["DNATELIER_DATA_DIR"] = tempfile.mkdtemp(prefix="dnatelier_test_")

import pytest
import dnatelier_core
from dnatelier_core import Document
import checkup
import codon_tools as ct
import codon_usage as cu
import genetic_code
from sequence_view import cds_codons
from assembly_panel import FragmentEditor
from editor import Editor, reverse_complement
from enzymes import COMMON, Enzyme, find_cuts
from sample_files import PLASMID

BY_NAME = {e.name: e for e in COMMON}
AVOID = [BY_NAME[n] for n in ("EcoRI", "BsaI", "BsmBI", "HindIII", "NcoI", "XbaI", "BamHI", "KpnI")]


def uneven_table(seed=7):
    """A made-up host: every codon between 1 and 40 per thousand, so there is always a clear best codon."""
    rng = random.Random(seed)
    return cu._table("uneven", {c: rng.uniform(1, 40) for c in cu.CODONS})


def flat(name="flat", **changes):
    """A table where every codon is used 15.625 per thousand, except the codons in `changes`."""
    freq = {c: 15.625 for c in cu.CODONS}
    freq.update(changes)
    return cu._table(name, freq)


def make_editor():
    return FragmentEditor(Document(PLASMID), Path("t.gb"))


def cds(ed, label=None, strand=None):
    """A real CDS of the demo plasmid (the one called `label`, or the first one on `strand`), selected."""
    f = next(f for f in ed.features if f.kind == "CDS" and (label is None or f.label == label) and (strand is None or f.strand == strand))
    ed.select_feature(f.index)
    return f


def forward(ed, src):
    """The CDS as the coding strand now reads in the document."""
    bases = ed.doc.sequence(src.start, src.end)
    return bases if src.strand > 0 else reverse_complement(bases)


@pytest.fixture
def clean():
    """No table of yours; the table in use left as found."""
    for p in cu.folder().glob("*.json"):
        p.unlink()
    saved = cu.active_name()
    yield
    cu.set_active(saved)
    for p in cu.folder().glob("*.json"):
        p.unlink()


# ---- recoding -------------------------------------------------------------------------------------------------------


def test_04_01_recoding_preserves_the_protein_and_obeys_the_constraints():
    """The one thing that must never be wrong: the same protein, on either strand and with either method. On top of
    that the recoded CDS carries none of the forbidden sites (its two edges included), stays inside the GC window, keeps
    its runs short and holds no RBS — and a rule that cannot be met is reported with where, not hidden."""
    # --- same protein, either strand, either method ---
    for strand in (1, -1):
        for method in (ct.MATCHED, ct.HIGHEST):
            ed = make_editor()
            cds(ed, strand=strand)
            src = ct.cds_source(ed)
            result = ct.recode(src.seq, genetic_code.codon_map(src.table), uneven_table(), method=method)
            assert result.seq != src.seq and len(result.seq) == len(src.seq), (strand, method)
            assert dnatelier_core.translate(result.seq, src.table) == dnatelier_core.translate(src.seq, src.table), (strand, method)

    # --- forbidden sites, the GC window, the run limit and the RBS ---
    # both strands (the CDS read as stored on the top strand or as the reverse complement) and a second genetic table
    # (the CDS's own table, then the same bases read under table 13, ascidian mitochondrial, where AGA/AGG are Gly and TGA is Trp).
    # The top-strand gene has GC pockets that no synonymous choice brings under 60 %, so it gets the window 30-68 (the
    # bottom-strand gene keeps 40-60); the window is only meaningful if the same recoding WITHOUT the rules breaks it.
    for strand in (-1, 1):
        for table_id in (None, 13):
            ed = make_editor()
            cds(ed, strand=strand)
            src = ct.cds_source(ed)
            assert src.strand == strand
            table = table_id or src.table
            lo, hi = (40, 60) if strand < 0 else (30, 68)
            result = ct.recode(src.seq, genetic_code.codon_map(table), uneven_table(), avoid=AVOID, gc_range=(lo, hi), window=50,
                               max_run=5, rbs=True, left=src.left, right=src.right)
            where = (strand, table)
            free = ct.recode(src.seq, genetic_code.codon_map(table), uneven_table(), rbs=False, max_run=99, left=src.left, right=src.right)
            free_gc = [ct.gc(free.seq[i:i + 50]) for i in range(len(free.seq) - 49)]
            assert min(free_gc) < lo or max(free_gc) > hi, ("without the GC rule the window is broken", where)
            if strand > 0 and table == src.table:   # the top-strand gene under its own table: sites and a run of 6 appear unless the rules stop them
                assert find_cuts(src.left + free.seq + src.right, False, AVOID), where
                assert max(len(run) for run in re.findall(r"A+|C+|G+|T+", free.seq)) > 5, where
            assert result.unmet == [], where
            assert sorted(set(find_cuts(src.left + result.seq + src.right, False, AVOID))) == [], ("also across the CDS's two edges", where)
            assert ct.RBS not in result.seq, where
            assert max(len(run) for run in re.findall(r"A+|C+|G+|T+", result.seq)) <= 5, where
            windows = [ct.gc(result.seq[i:i + 50]) for i in range(len(result.seq) - 49)]
            assert min(windows) >= lo and max(windows) <= hi, where
            assert dnatelier_core.translate(result.seq, table) == dnatelier_core.translate(src.seq, table), where

    # --- the RBS rule on a made-up gene: Arg-Arg is read AGG AGG when the table prefers AGG, and the rule removes that Shine-Dalgarno ---
    greedy = flat(AGG=40, AGA=1, CGT=1, CGC=1, CGA=1, CGG=1)
    rbs_gene = "GCT" + "CGTCGT" + "GCT"
    assert ct.RBS in ct.recode(rbs_gene, genetic_code.codon_map(1), greedy, method=ct.HIGHEST, rbs=False, max_run=99).seq
    kept = ct.recode(rbs_gene, genetic_code.codon_map(1), greedy, method=ct.HIGHEST, rbs=True, max_run=99)
    assert ct.RBS not in kept.seq and dnatelier_core.translate(kept.seq, 1) == "ARRA"

    # --- a rule that cannot be met: Met-Trp has one codon each, so ATGTGG cannot be silently removed ---
    site = Enzyme("Impossible", "ATGTGG", ((1, 5),), False)
    result = ct.recode("GCT" + "ATGTGG" + "GCT", genetic_code.codon_map(1), uneven_table(), avoid=[site], rbs=False)
    assert result.unmet == ["Impossible site at bases 4–9"]
    assert dnatelier_core.translate(result.seq, 1) == "AMWA"


def test_04_02_codon_choice_follows_the_table_and_the_edit_is_one_undo_step():
    """Highest frequency always takes the most used codon, frequency-matched follows the table's shares, a codon the
    table never uses is avoided unless it is the only one; the same seed gives the same gene and another seed another
    one; a selection that is not whole codons is refused; applying a recoding is one edit that undo puts back, and a
    locked DNA refuses it."""
    code = genetic_code.codon_map(1)
    table = uneven_table()
    # --- highest frequency ---
    seq = "".join(random.Random(1).choices([c for c in sorted(code) if code[c] != "*"], k=300))   # (an internal stop is read through: kept as written)
    result = ct.recode(seq, code, table, method=ct.HIGHEST, rbs=False, max_run=99)
    best = {aa: max((c for c in code if code[c] == aa), key=lambda c: table.per_thousand[c]) for aa in set(code.values())}
    assert all(best[code[result.seq[i:i + 3]]] == result.seq[i:i + 3] for i in range(0, len(seq), 3))

    # --- frequency-matched: Leucine's six codons come out close to their share ---
    leu = cu._table("t", {"CTG": 50, "CTA": 10, "CTC": 10, "CTT": 10, "TTA": 10, "TTG": 10})
    result = ct.recode("CTG" * 3000, code, leu, rbs=False, max_run=99)
    share = {c: sum(result.seq[i:i + 3] == c for i in range(0, 9000, 3)) / 3000 for c in ("CTG", "CTA")}
    assert share["CTG"] == pytest.approx(0.5, abs=0.04) and share["CTA"] == pytest.approx(0.1, abs=0.03)

    # --- a codon the table never uses is not chosen unless it is the only choice ---
    never = cu._table("t", {c: 10 for c in cu.CODONS} | {"CTG": 0})
    out = ct.recode("CTG" * 200, code, never, rbs=False, max_run=99)
    assert "CTG" not in {out.seq[i:i + 3] for i in range(0, 600, 3)}
    only = cu._table("t", {c: 10 for c in cu.CODONS} | {"TGG": 0})   # Trp has no other codon
    assert ct.recode("TGG" * 10, code, only, rbs=False, max_run=99).seq == "TGG" * 10

    # --- the same seed gives the same gene; a sequence that is not whole codons is refused ---
    ed = make_editor()
    cds(ed, strand=1)
    src = ct.cds_source(ed)
    scode = genetic_code.codon_map(src.table)
    assert ct.recode(src.seq, scode, table, seed=3).seq == ct.recode(src.seq, scode, table, seed=3).seq
    assert ct.recode(src.seq, scode, table, seed=3).seq != ct.recode(src.seq, scode, table, seed=4).seq
    with pytest.raises(ValueError, match="whole number of codons"):
        ct.recode("ATGAA", code, table)

    # --- a long recoding can be stopped between two trials (Cancel in the window); asking changes nothing in the answer ---
    asked = []
    rules = dict(gc_range=(60, 70), window=30, seed=5)   # a random gene is far from this: the repair loop works on many trials
    plain = ct.recode(seq, code, table, **rules)
    assert ct.recode(seq, code, table, stop=lambda: asked.append(1) or False, **rules).seq == plain.seq and len(asked) > 10
    with pytest.raises(ct.Stopped):
        ct.recode(seq, code, table, stop=lambda: len(asked) > 0, **rules)

    # --- what the selection is read as ---
    ed.select(0, 10)
    assert "whole number of codons" in ct.cds_source(ed)
    ed.select(5, 5)
    assert "Select a CDS" in ct.cds_source(ed)
    ed.select(0, 30)
    picked = ct.cds_source(ed)
    assert picked.seq == ed.doc.sequence(0, 30) and picked.strand == 1 and picked.start == 0

    # --- applying is one edit, undo puts the bases back, and the features stay where they were ---
    ed = make_editor()
    cds(ed, strand=-1)
    before, features = ed.doc.sequence(), [(g.kind, g.location, g.label) for g in ed.features]
    src = ct.cds_source(ed)
    result = ct.recode(src.seq, genetic_code.codon_map(src.table), table, avoid=AVOID)
    assert ed.overwrite_bases(src.start, reverse_complement(result.seq))
    assert ed.doc.sequence() != before and len(ed.doc.sequence()) == len(before)
    assert forward(ed, src) == result.seq
    assert [(g.kind, g.location, g.label) for g in ed.features] == features
    assert ed.undo() and ed.doc.sequence() == before

    # --- a CDS through the origin of a circle is read and written whole, and Undo of the write is one step ---
    gene = "ATGAAACCCGGGTAA"   # M K P G *; the ring holds it as gene[8:] + 6 other bases + gene[:8], so codon 3 (CCC) straddles the origin
    ring = Editor(Document.new_sequence("ring", gene[8:] + "TTTTTT" + gene[:8], True), "ring.gb")
    ring.add_features([("CDS", "join(14..21,1..7)", [("label", "oc")])])
    f = ring.features[0]
    assert "".join(aa for _, aa, _, _ in cds_codons(ring.doc, f)) == "MKPG*"
    assert [(c[0], c[2], c[3]) for c in cds_codons(ring.doc, f)][2] == (20, 19, 22), "the codon over the origin ends past the length"
    src = ct.cds_source(ring)
    assert (src.seq, src.start, src.end) == (gene, 13, 28)
    ring_before, steps = ring.doc.sequence(), len(ring.doc.history()[0])
    assert ring.overwrite_bases(src.start, "ATGAAGCCAGGCTGA")
    new = "ATGAAGCCAGGCTGA"
    assert ring.doc.sequence() == new[8:] + "TTTTTT" + new[:8]
    assert ring.features[0].location == "join(14..21,1..7)" and len(ring.doc.history()[0]) == steps + 1
    assert ring.undo() and ring.doc.sequence() == ring_before and len(ring.doc.history()[0]) == steps

    # --- a CDS read from its 2nd or 3rd base (/codon_start): the bases before the first codon are among the neighbours on its left ---
    body = "ACGTACGTACGTAC" + "GG" + "ATGAAACCCTAA" + "TTTTGGGGCCCCAA"
    for strand, text in ((1, body), (-1, ct.reverse_complement(body))):
        at = (14, 28) if strand > 0 else (len(body) - 28, len(body) - 14)
        framed = ct.stretch_source(Document.new_sequence("f", text, False), *at, strand, "x", 11, 2)
        assert (framed.seq, framed.left, framed.right) == ("ATGAAACCCTAA", "GTACGTACGTAC" + "GG", "TTTTGGGGCCCC"), strand

    # --- a locked DNA refuses it ---
    ed.dna_locked = True
    assert not ed.overwrite_bases(ed.start, ed.doc.sequence(ed.start, ed.end))
    assert ed.doc.sequence() == before


def test_04_03_comparing_a_cds_under_two_genetic_codes():
    """TGA is a stop in the standard code and Trp in Mycoplasma (table 4): a gene written for Mycoplasma is cut short in
    E. coli. The final stop is not counted as internal, equal codes differ nowhere, and the drawn comparison numbers its
    rows and marks the differences."""
    seq = "ATG" + "TGA" + "GCT" + "TAA"
    standard, mycoplasma = genetic_code.codon_map(1), genetic_code.codon_map(4)
    moved = ct.compare(seq, mycoplasma, standard)
    assert (moved.a, moved.b) == ("MWA*", "M*A*")
    assert moved.gained == [2] and moved.lost == [] and moved.differ == [2]
    back = ct.compare(seq, standard, mycoplasma)
    assert back.lost == [2] and back.gained == []
    # the final stop is not an internal one, and two codes that say the same thing differ nowhere
    same = ct.compare("ATGGCTTGA", genetic_code.codon_map(1), genetic_code.codon_map(11))
    assert same.differ == [] and same.gained == [] and same.lost == []
    final = ct.compare("ATGGCTTGA", genetic_code.codon_map(1), genetic_code.codon_map(4))
    assert final.differ == [3] and final.gained == []   # the last codon: a stop became Trp, not an internal stop
    # the drawing numbers the rows, marks the differences and shows the stops
    html = ct.comparison_html(ct.compare("ATG" + "TGA" * 12 + "TAA", genetic_code.codon_map(4), genetic_code.codon_map(1)),
                              "Code 4", "Code 1")
    assert "Code 4" in html and "Code 1" in html and "▲" in html and "*" in html
    assert "  14\n" in html, "the row is numbered by the codon it ends on (14 codons)"
    short = ct.comparison_html(ct.compare("ATG" + "TGA" * 12 + "TAA", genetic_code.codon_map(4), genetic_code.codon_map(1)), "Code 4", "Code 1", per_line=5)
    assert all(f"  {n}\n" in short for n in (5, 10, 14)), "five codons a row: numbered 5, 10, 14"


def test_04_04_recoding_into_another_genetic_code_keeps_the_protein():
    """Moving a gene to a host with another genetic code must not change the protein: the codons are chosen under the target code, so a TGA read
    as Trp (table 4) is written TGG in the standard code, a codon the target reads as a stop is never used for an amino acid, and the final stop
    is still a stop."""
    code1, code4, code11 = (genetic_code.codon_map(t) for t in (1, 4, 11))
    # --- code 4 -> 1: TGA (Trp in 4) must become TGG, the only Trp codon of the standard code
    seq = "ATG" + "TGA" + "GCT" + "TGA" + "TAA"
    r = ct.recode(seq, code4, uneven_table(), target=code1)
    assert r.seq[3:6] == "TGG" and r.seq[9:12] == "TGG" and r.seq[:3] == "ATG"
    assert ct.translate(r.seq, code1) == ct.translate(seq, code4) == "MWAW*" and r.differ == []
    # --- code 1 -> 4 and 11, both methods: same protein, no stop codon of the target inside, a stop at the end
    ed = make_editor()
    cds(ed, strand=1)
    src = ct.cds_source(ed)
    assert src.table == 1, "the loop below reads the source under the standard code"
    trp = "ATG" + "TGG" * 30 + "TAA"
    for method in (ct.MATCHED, ct.HIGHEST):
        for target in (code4, code11):
            for dna in (src.seq, trp):
                r = ct.recode(dna, code1, uneven_table(), method=method, target=target)
                want = ct.translate(dna, code1)
                assert ct.translate(r.seq, target) == want
                assert all(target[r.seq[i:i + 3]] != "*" for i in range(0, len(dna) - 3, 3))
                assert target[r.seq[-3:]] == "*"
    # TGA is Trp in code 4 and the best codon here: the highest-frequency method takes it for every Trp
    best = cu._table("tga", {**{c: 1.0 for c in cu.CODONS}, "TGA": 30.0})
    assert ct.recode(trp, code1, best, method=ct.HIGHEST, target=code4).seq == "ATG" + "TGA" * 30 + "TAA"
    # --- a protein with an amino acid the target has no codon for is refused with a sentence
    with pytest.raises(ValueError, match="no codon for W"):
        ct.recode(trp, code1, uneven_table(), target={c: a for c, a in code1.items() if a != "W"})


def test_04_05_recoding_warns_when_a_codon_that_cannot_change_is_a_stop_in_the_new_code():
    """A codon the source code removed (X, TAG in Syn61) cannot be recoded, so it stays as written; if the target code reads it as a stop the gene
    would be cut short and the window must say so in red (the final stop is no warning), while the other codons are still recoded for the target."""
    seq = "ATG" + "TAG" + "GCT" + "TAA"
    code61, code1 = genetic_code.codon_map(101), genetic_code.codon_map(1)
    r = ct.recode(seq, code61, uneven_table(), target=code1)
    assert r.seq[3:6] == "TAG" and r.kept == [2] and (r.a, r.b) == ("MXA*", "M*A*") and r.gained == [2]
    s = SimpleNamespace(table=101, index=None)
    notes = ct.summary(s, r, 1)
    assert any(level == "bad" and "cut short" in text for text, level in notes)
    assert ct.would_change(SimpleNamespace(table=101, index=0), r, 1)
    html = ct.comparison_html(r, "Protein, code 101", "Protein, code 1")
    assert "DNA before" in html and "DNA after" in html and "Protein, code 1" in html and "▲" in html and "TAG" in html


def test_04_06_recoding_a_cds_with_transl_except_keeps_that_codon_and_updates_transl_table():
    """A selenocysteine codon (/transl_except) must never be rewritten silently: it stays as written and is reported, the CDS is only read when the dialog asks
    for it (the command line still refuses it), and Apply writes the other codons and the CDS's /transl_table as one undo step."""
    seq = "ATG" + "TGA" + "GCT" + "GCT" + "TAA"
    doc = Document.new_sequence("t", seq, False)
    doc.add_features([("CDS", "1..15", [("label", "sec"), ("transl_except", "(pos:4..6,aa:Sec)")])])
    ed = FragmentEditor(doc, Path("t.gb"))
    ed.select_feature(ed.features[0].index)
    assert isinstance(ct.cds_source(ed), str), "refused unless the caller allows it"
    s = ct.cds_source(ed, allow_exceptions=True)
    assert s.exceptions == {1: "U"} and s.index == ed.features[0].index
    r = ct.recode_source(s, uneven_table(), 4, method=ct.HIGHEST)
    assert r.kept == [2] and r.seq[3:6] == "TGA" and r.differ == []
    assert any("kept as written" in text for text, _ in ct.summary(s, r, 4))
    steps = len(ed.doc.history()[0])
    assert ct.apply_recode(ed, s, r, 4)
    assert ed.doc.sequence() == r.seq and dict(ed.features[0].qualifiers)["transl_table"] == "4"
    assert len(ed.doc.history()[0]) == steps + 1, "the bases and the qualifier are one step"
    ed.undo()
    assert "transl_table" not in dict(ed.features[0].qualifiers) and ed.doc.sequence() == seq, "one Undo takes back both"
    assert ed.redo() and ed.doc.sequence() == r.seq and dict(ed.features[0].qualifiers)["transl_table"] == "4"
    ed.undo()


# ---- the usage tables and the genetic codes --------------------------------------------------------------------------


def test_04_07_usage_tables_their_files_and_what_they_say_about_a_gene(clean, tmp_path, monkeypatch):
    """The built-in tables are complete, read-only and the default; a table (with the genetic code beside it) survives a CSV round trip and bad files are
    refused; tables of yours live in the data folder and one that cannot be written is reported, not lost; the adaptation
    index and the rare codons follow the table, and so do the checkup's notes; a recoded code reads its removed codons
    as X."""
    import fileio
    # --- the built-in tables: 64 codons adding up to 1000, E. coli as counted, read-only, and the table in use by default ---
    assert len(cu.builtin_tables()) >= 10 and cu.DEFAULT in cu.builtin_tables() and cu.user_tables() == {}
    assert {tb.code for tb in cu.builtin_tables().values()} <= {1, 11}   # each says its genetic code
    assert ct.code_for_table(SimpleNamespace(code=11), 1) == 11 and ct.code_for_table(SimpleNamespace(code=None), 4) == 4   # a table of yours keeps the box's code
    for b in cu.builtin_tables().values():
        assert len(b.per_thousand) == 64 and sum(b.per_thousand.values()) == pytest.approx(1000, abs=0.5) and "NCBI RefSeq GCF_" in b.source
    ecoli = cu.builtin_tables()[cu.DEFAULT]   # counted over 4297 CDS, 1,331,587 codons of NC_000913.3 (genetic code 11)
    assert [ecoli.per_thousand[c] for c in ("ATG", "GCG", "CTG", "AGG")] == pytest.approx([27.91, 34.00, 53.29, 1.08], abs=0.01)
    assert cu.active_name() == "" and cu.active().name == cu.DEFAULT   # a fresh data folder: Recode and Compare have a table
    with pytest.raises(ValueError, match="built-in"):
        cu.save_user(cu.duplicate(ecoli, cu.DEFAULT))
    with pytest.raises(ValueError, match="built-in"):
        cu.delete_user(cu.DEFAULT)
    assert cu.DEFAULT in cu.all_tables() and cu.user_tables() == {}
    assert checkup.codon_notes("ATG" + "CTG" * 20 + "TAA") == []   # all best codons of the default table: nothing to say

    # --- CSV in and out, and the files that are refused ---
    t = flat(AAA=40.0)
    t.name, t.source = "My organism", "a paper"
    cu.write_csv(t, tmp_path / "t.csv")
    back = cu.read_csv(tmp_path / "t.csv")
    assert back.name == "My organism" and back.source == "a paper" and back.per_thousand["AAA"] == 40.0 and len(back.per_thousand) == 64
    pairs = tmp_path / "pairs.txt"   # a plain list of codon, frequency (U accepted for T, no header)
    pairs.write_text("\n".join(f"{c.replace('T', 'U')}\t{i}" for i, c in enumerate(cu.CODONS)), encoding="utf-8")
    assert cu.read_csv(pairs).per_thousand["TTT"] == 0 and cu.read_csv(pairs).per_thousand["GGG"] == 63
    short = tmp_path / "short.csv"
    short.write_text("codon,aa,per_thousand\nTTT,F,10\n", encoding="utf-8")
    with pytest.raises(ValueError, match="64 codons"):
        cu.read_csv(short)
    bad = tmp_path / "bad.csv"
    bad.write_text("codon,aa,per_thousand\nTTT,F,10\nXYZ,F,10\n", encoding="utf-8")
    with pytest.raises(ValueError, match="not a codon"):
        cu.read_csv(bad)
    rows = "\n".join(f"{c},{'B' if c == 'TTT' else 'F'},15.6" for c in cu.CODONS)
    (tmp_path / "aa.csv").write_text("codon,aa,per_thousand\n" + rows, encoding="utf-8")
    with pytest.raises(ValueError, match="not an amino acid"):
        cu.read_csv(tmp_path / "aa.csv")
    plain = tmp_path / "plain.csv"
    plain.write_text("codon,per_thousand\n" + "\n".join(f"{c},{15.625}" for c in cu.CODONS), encoding="utf-8")
    assert cu.read_csv(plain).aas is None, "a file with no amino-acid column is still just a usage table"
    # `nan` and `inf` are numbers to Python, not frequencies: refused when typed and when read from a file
    assert cu.frequency(" 12.5 ") == 12.5 and cu.frequency("1e1") == 10.0
    for text in ("nan", "inf", "-inf", "Infinity", "twelve", ""):
        with pytest.raises(ValueError):
            cu.frequency(text)
    (tmp_path / "nan.csv").write_text("codon,per_thousand\n" + "\n".join(f"{c},{'nan' if c == 'TTT' else 15.625}" for c in cu.CODONS), encoding="utf-8")
    with pytest.raises(ValueError, match="No frequency for codon TTT"):
        cu.read_csv(tmp_path / "nan.csv")

    # --- one CSV carries the usage table and the genetic code shown beside it ---
    aas, starts = genetic_code.recoded(11, ["AGA", "AGG"])
    code_id = genetic_code.save_code("Export test code", aas, starts)
    try:
        both = flat("Export test host", CTG=50.0, CTA=0.5)
        path = tmp_path / "both.csv"
        cu.write_csv(both, path, genetic_code.TABLES[code_id])
        text = path.read_text(encoding="utf-8")
        assert "# code: Export test code" in text and "codon,aa,per_thousand,start" in text
        assert "AGA,X," in text and "ATG,M," in text   # the removed codon and the start codon travel too
        read = cu.read_csv(path)
        assert read.aas == aas and read.starts == starts and read.code_name == "Export test code"
        assert read.per_thousand["CTG"] == 50.0 and read.per_thousand["CTA"] == 0.5
    finally:
        genetic_code.delete_code(code_id)

    # --- tables of yours live in the data folder ---
    mine = cu.duplicate(flat("Original"), "Recoded host")
    cu.save_user(mine)
    assert (cu.folder() / "Recoded_host.json").is_file() and cu.folder().parent == Path(os.environ["DNATELIER_DATA_DIR"])
    assert list(cu.user_tables()) == ["Recoded host"] and cu.all_tables()["Recoded host"].note == "Copy of Original."
    with pytest.raises(ValueError, match="needs a name"):
        cu.save_user(cu.duplicate(mine, "  "))
    (cu.folder() / "broken.json").write_text("{not json", encoding="utf-8")
    assert list(cu.user_tables()) == ["Recoded host"]   # a stray file is ignored
    cu.set_active("Recoded host")
    assert cu.active().name == "Recoded host"
    cu.delete_user("Recoded host")
    assert cu.user_tables() == {} and cu.active_name() == "" and cu.active().name == cu.DEFAULT   # the table in use went
    # two names that differ only by punctuation are two tables, each saved again and deleted in its own file
    cu.save_user(flat("Host A/B", CTG=1.0))
    cu.save_user(flat("Host A:B", CTG=2.0))
    cu.save_user(flat("Host A:B", CTG=3.0))
    assert {n: t.per_thousand["CTG"] for n, t in cu.user_tables().items()} == {"Host A/B": 1.0, "Host A:B": 3.0}
    cu.delete_user("Host A/B")
    assert list(cu.user_tables()) == ["Host A:B"]
    cu.delete_user("Host A:B")
    # a project's table of a name already here with other numbers is kept beside it, and so is the next project's
    cu.save_user(flat("Lab", CTG=1.0))
    saved_with = lambda ctg: {"name": "Lab", "per_thousand": flat("Lab", CTG=ctg).per_thousand}
    for ctg, name in ((2.0, "Lab (from project)"), (3.0, "Lab (from project 2)"), (2.0, "Lab (from project)"), (1.0, "Lab")):
        cu.adopt(saved_with(ctg))
        assert (cu.active_name(), cu.active().per_thousand["CTG"]) == (name, ctg)
    assert sorted(cu.user_tables()) == ["Lab", "Lab (from project 2)", "Lab (from project)"]
    for name in list(cu.user_tables()):
        cu.delete_user(name)
    assert cu.user_tables() == {}

    # --- a table that cannot be written is reported, not lost ---
    def locked(tmp, target, *a, **k):
        raise PermissionError(13, "being used by another process")
    monkeypatch.setattr(fileio, "replace", locked)
    with pytest.raises(ValueError, match="could not be saved.*being used by another process"):
        cu.save_user(flat("Mine"))
    assert cu.user_tables() == {}
    aas, starts = genetic_code.recoded(11, ["AGA"])
    with pytest.raises(ValueError, match="could not be saved"):
        genetic_code.save_code("A code of mine", aas, starts)
    assert not any(t.name == "A code of mine" for t in genetic_code.TABLES.values())
    monkeypatch.undo()

    # --- the adaptation index and the rare codons follow the table ---
    code = genetic_code.codon_map(1)
    table = flat(CTG=50.0, CTA=1.0)   # Leu: CTG is the best codon, CTA is used 1/50 as much
    assert cu.cai("CTGCTGCTG", table, code) == pytest.approx(1.0)
    assert cu.cai("CTACTA", table, code) == pytest.approx(1 / 50)
    mixed = cu.cai("CTGCTA", table, code)
    assert 1 / 50 < mixed < 1 and mixed == pytest.approx((1 / 50) ** 0.5)   # the geometric mean
    assert cu.cai("ATGTGGTAA", table, code) is None   # Met, Trp and the stop have no synonym: nothing to score
    assert cu.rare_codons("ATGCTGCTAGGT", table, code) == [(3, "CTA")]
    assert cu.cai("CTA", flat(CTA=0.0, CTG=10.0), code) == pytest.approx(0.01)   # never used counts as 0.01, not 0
    removed_free = cu.adaptiveness(flat(CTA=0.0), code)
    assert removed_free["CTA"] == 0 and "TAA" not in removed_free

    # --- the checkup's note about a poor adaptation ---
    cu.save_user(flat("Host", CTG=50.0, CTA=0.5))
    cu.set_active("Host")
    assert checkup.codon_notes("ATG" + "CTG" * 20 + "TAA") == []   # all best codons: nothing to say
    notes = checkup.codon_notes("ATG" + "CTA" * 20 + "TAA")
    assert len(notes) == 1 and "adaptation index 0.01 for Host" in notes[0] and "20 rare codons (CTA)" in notes[0]
    cu.set_active("Missing table")   # a table that is gone: another one is used, never an error
    fallback = checkup.codon_notes("ATG" + "CTA" * 20 + "TAA")
    assert len(fallback) == 1 and f"for {cu.DEFAULT}" in fallback[0] and "20 rare codons (CTA)" in fallback[0]   # judged by the default table

    # --- recoded genetic codes: the removed codons read as X, and codes of yours live in the data folder ---
    assert genetic_code.removed_codons(101) == ["TCA", "TCG", "TAG"] and len(genetic_code.removed_codons(102)) == 7
    assert dnatelier_core.translate("ATGTCGTAGTCATAA", 101) == "MXXX*"   # TCG, TAG, TCA are not used; TAA still stops
    assert genetic_code.table_id() in genetic_code.TABLES
    aas, starts = genetic_code.recoded(11, ["AGA"])
    code_id = genetic_code.save_code("Test recoded host", aas, starts, note="made in a test")
    try:
        assert code_id >= genetic_code.FIRST_USER and f"{code_id} – Test recoded host" in genetic_code.LABELS
        assert (genetic_code.folder() / f"{code_id}.json").is_file()
        assert dnatelier_core.translate("AGAAGG", code_id) == "XR"   # AGA removed, AGG still arginine in table 11
        with pytest.raises(ValueError, match="already a genetic code"):
            genetic_code.save_code("test RECODED host", aas, starts)
        with pytest.raises(ValueError, match="built-in"):
            genetic_code.save_code("Edit a built-in", aas, starts, id=101)
        with pytest.raises(ValueError, match="64"):
            genetic_code.save_code("Short", "FFLL", "----")
    finally:
        genetic_code.delete_code(code_id)
    assert code_id not in genetic_code.TABLES and not (genetic_code.folder() / f"{code_id}.json").exists()

    # --- and the checkup flags the codons the chosen code does not use ---
    import tool_settings
    saved = tool_settings.value(genetic_code.TOOL, "table")
    try:
        tool_settings.set_value(genetic_code.TOOL, "table", next(x for x in genetic_code.LABELS if x.startswith("101 ")))
        assert "uses codons this genetic code does not use: TCA, TCG" in checkup.protein_problems("ATGTCGAAATCATAA")
        tool_settings.set_value(genetic_code.TOOL, "table", genetic_code.DEFAULT_LABEL)
        assert checkup.protein_problems("ATGTCGAAATCATAA") == []
    finally:
        tool_settings.set_value(genetic_code.TOOL, "table", saved)
