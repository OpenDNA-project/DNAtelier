"""What the user types or imports (no window involved): the range box, pasted protein text, names and the NCBI key, primers and
primer lists. Each bad input is refused with a reason and never reaches the database."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest
import validate
from editor import clean_pasted_protein
from main import parse_range, selection_name, selection_range
from range_boxes import grouped
import primer_db
from primer_db import PrimerDB, add_primers, db, primer_problem
from primer_panel import import_primer_file, parse_primer_list


def test_01_08_typed_or_imported_text_is_parsed_or_refused_with_a_reason(tmp_path, monkeypatch):
    """The range box reads the usual ways of writing a stretch (and refuses the rest); pasted protein text is cleaned or refused;
    names and the NCBI key are checked; a primer and a primer list are checked line by line, every refused line named with its
    number and reason, and nothing invalid reaches the primer database whichever way it comes (a list, add_primers, update);
    a primer's note survives export and re-import, and a third column counts as a note only when its header says so."""
    monkeypatch.setattr(primer_db, "_db", PrimerDB(tmp_path / "primers.tsv"))   # (a database of its own, not the shared one)
    # --- the range box
    assert parse_range("101..200", 3780, True) == (100, 200)
    assert parse_range(" 101-200 ", 3780, True) == parse_range("101 to 200", 3780, True) == parse_range("200..101", 3780, False)
    assert parse_range("1,000..2,000", 3780, True) == (999, 2000)
    assert parse_range("3700..50", 3780, True) == (3699, 3830), "through the origin of a circular sequence"
    assert parse_range("3700..50", 3780, False) == (49, 3700), "a linear one: the two ends in order"
    assert parse_range("42", 3780, True) == (42, 42), "one number: the cursor after that base"
    for bad in ("", "abc", "1..2..3", "0..10", "100..4000"):
        with pytest.raises(ValueError):
            parse_range(bad, 3780, True)
    # the From / To boxes show the selection so that typing it back gives the same selection
    assert selection_range(100, 200, 3780) == (101, 200) and selection_range(5, 5, 3780) == (None, None)
    assert selection_range(3699, 3830, 3780) == (3700, 50), "through the origin: the last base is below the first"
    assert selection_name("p", 100, 200, 3780) == "p:101-200" and selection_name("p", 3699, 3830, 3780) == "p:3700-50", "an exported label: through the origin the end wraps"
    assert grouped("") == "" and grouped("7") == "7" and grouped("1234567") == "1,234,567" and grouped("0042") == "42"
    assert parse_range(f"{grouped('1234')}..{grouped('2500')}", 3780, True) == (1233, 2500), "the boxes' own commas are read back"
    for start, end in ((0, 3780), (0, 1), (100, 200), (3779, 3780), (3699, 3830)):
        first, last = selection_range(start, end, 3780)
        assert parse_range(f"{first}..{last}", 3780, True) == (start, end)

    # --- pasted protein text: header, numbers and spaces dropped, anything else refused
    assert clean_pasted_protein(">p\nMKT AYI\n10 AKQ") == "MKTAYIAKQ"
    with pytest.raises(ValueError):
        clean_pasted_protein("MKT123?!")

    # --- names and the NCBI key
    assert validate.text_problem("fine name", "name", 20) == ""
    assert "control character" in validate.text_problem("a\tb", "name", 20) and "too long" in validate.text_problem("x" * 30, "name", 20)
    assert validate.api_key_problem("0123abcdef") == "" and "letters and digits" in validate.api_key_problem("abc-def!")

    # --- one primer: each problem named
    for name, seq, expect in [
        ("", "ACGTACGTAC", "name"),
        ("a\tb", "ACGTACGTAC", "control character"),
        ("ok_short", "ACGTAC", "at least 8"),
        ("ok_long", "A" * 201, "at most"),
        ("ok_bad", "ACGTACGTXX", "not DNA"),
    ]:
        assert expect in primer_problem(name, seq), (name, expect)

    # --- a bogus primer list: only real primers get in, every refused line named
    bogus = tmp_path / "bogus.tsv"
    bogus.write_text("name\tsequence\n"
                     "good1\tACGTACGTACGTACGTACGT\n"
                     "words\thello world, this is not dna\n"
                     "short\tACGT\n"
                     "just one column with no separator\n"
                     "\tACGTACGTACGTACGT\n"
                     "uracil\tACGUACGUACGUACGU\n"
                     "\n# a comment\n"
                     "good2,acgtacgtacgtACGTAC\n", encoding="utf-8")
    rejected = []
    report = import_primer_file(str(bogus), None, rejected)
    assert db().find("good1") and db().find("good2")
    assert [n for n, _, _ in rejected] == [3, 4, 5, 6, 7], rejected
    reasons = dict((n, why) for n, _, why in rejected)
    assert "not DNA" in reasons[3] and "at least 8" in reasons[4] and "No tab, comma or semicolon" in reasons[5]
    assert "name" in reasons[6].lower() and "U" in reasons[7]
    assert "5 lines not imported" in report and "line 3" in report
    for name in ("words", "short", "uracil"):
        assert db().find(name) is None

    # --- a FASTA list, and a binary file
    rejected = []
    out = parse_primer_list(">fa1 desc\nACGTACGT\nACGTAC\n>fa2\nACGT-XYZ-ACGT\n>\nACGTACGTACGT\n", rejected)
    assert out == [("fa1", "ACGTACGTACGTAC")]
    assert [n for n, _, _ in rejected] == [4, 6] and "not DNA" in rejected[0][2]
    binary = tmp_path / "x.tsv"
    binary.write_bytes(b"name\tsequence\nab\x00cd\tACGTACGTACGT\n")
    with pytest.raises(ValueError, match="not a text file"):
        import_primer_file(str(binary))

    # --- the database itself refuses what the list would refuse
    assert add_primers(None, [("tab\there", "ACGTACGTACGT")])["invalid"] and add_primers(None, [("ok_name", "ACGTXX")])["invalid"]
    report = add_primers(None, [("fine_one", "ACGTACGTACGT"), ("bad\tone", "ACGTACGTACGT"), ("toolong", "A" * 500)])
    assert report["added"] == 1 and [n for n, _ in report["invalid"]] == ["bad\tone", "toolong"]
    assert add_primers(None, [("noted", "ACGTACGTACGT", "forward")])["added"] == 1 and db().find("noted")["note"] == "forward"   # a third item is the note
    why = primer_problem("badnote", "ACGTACGTACGT", "a\tb")
    assert why and add_primers(None, [("badnote", "ACGTACGTACGT", "a\tb")])["invalid"] == [("badnote", why)], "a row refused only for its note says why"
    # --- the note survives export then import (the database's own export, read back by the list parser, into a fresh database)
    exported = tmp_path / "all.tsv"
    db().export(exported)
    kept = {r["name"]: r["note"] for r in db().rows}
    assert kept["noted"] == "forward"
    other = PrimerDB(tmp_path / "other.tsv")
    other._add_many(parse_primer_list(exported.read_text(encoding="utf-8")))
    assert {r["name"]: r["note"] for r in other.rows} == kept
    # a third column is a note only when the header names a note column; a quoted CSV note keeps its comma
    assert parse_primer_list("Name,Sequence,Scale,Purification\nidt1,ACGTACGTACGT,25nm,STD\n") == [("idt1", "ACGTACGTACGT")], "an order sheet has no note"
    assert parse_primer_list("idt2,ACGTACGTACGT,25nm\n") == [("idt2", "ACGTACGTACGT")], "no header: extra columns are ignored"
    # the plate order sheet this program writes (the well first) is read back: the name and the sequence where the header says
    short, swapped = [], []
    assert parse_primer_list("Well Position,Name,Sequence,Scale,Purification\nA1,p1,ACGTACGTACGT,25nm,STD\nB1,p2,TTTTGGGGCCCC,25nm,STD\nC1,p3\n", short) == [
        ("p1", "ACGTACGTACGT"), ("p2", "TTTTGGGGCCCC")]
    assert [(n, why) for n, _, why in short] == [(4, "Fewer columns than the first line names.")]
    assert parse_primer_list("Sequence;Name\nACGTACGTACGT;swapped\n", swapped) == [("swapped", "ACGTACGTACGT")] and not swapped
    assert parse_primer_list('name,sequence,note,added\nq1,ACGTACGTACGT,"forward, 5\' tail",2026-01-01\n') == [("q1", "ACGTACGTACGT", "forward, 5' tail")]
    assert parse_primer_list("primer;seq;added;Comment\nq2;ACGTACGTACGT;2026-01-01;for lacZ\n") == [("q2", "ACGTACGTACGT", "for lacZ")], "any column, any order"
    with pytest.raises(ValueError):
        db().update("fine_one", "fine_one", "NOT DNA AT ALL", "")
