"""Feature locations: every form of the GenBank location grammar, one test case each.

A location says which bases a feature covers, and getting one wrong moves an annotation onto the wrong bases without any
error. This holds the whole grammar in one table, used for three questions at once: does the text parse to the right bases,
is it written back as it came in, and does Biopython read our file the same way.

It replaces the two tables that used to check this separately (test_core_formats' LOCATION_FORMS, which tested parsing but
not saving, and test_roundtrip's shorter LOCATIONS, which tested saving on a third of the forms).

The sequence is always a 200 bp circle, so a location may run through the origin: such a feature is held as ONE range
whose end is past the length, and written as the usual join(...) only when the file is saved.
"""

import os
import tempfile
from pathlib import Path
import pytest

os.environ.setdefault("DNATELIER_DATA_DIR", tempfile.mkdtemp(prefix="dnatelier_test_"))
ROOT = Path(__file__).resolve().parents[2]

from dnatelier_core import Document
import units
from genbank_check import bio_parts, bio_read
from sample_files import EDGE_CASES

# Biopython warns about the width of the LOCUS line we write for short names; the parse itself is right.
pytestmark = pytest.mark.filterwarnings("ignore::Bio.BiopythonParserWarning")

BASES = "ACGT" * 50          # 200 bp, circular
# (given text, how we write it, the ranges it holds, its strand). A range past 200 runs through the origin.
LOCATION_FORMS = [
    ("10..20", "10..20", [(9, 20)], 1),
    ("5", "5", [(4, 5)], 1),
    ("5..5", "5", [(4, 5)], 1),
    ("1..200", "1..200", [(0, 200)], 1),
    ("complement(10..20)", "complement(10..20)", [(9, 20)], -1),
    ("join(1..5,10..20)", "join(1..5,10..20)", [(0, 5), (9, 20)], 1),
    ("order(1..5,10..20)", "order(1..5,10..20)", [(0, 5), (9, 20)], 1),
    ("complement(join(1..5,10..20))", "complement(join(1..5,10..20))", [(0, 5), (9, 20)], -1),
    ("complement(order(1..5,10..20))", "complement(order(1..5,10..20))", [(0, 5), (9, 20)], -1),
    ("join(complement(10..20),complement(1..5))", "join(complement(10..20),complement(1..5))", [(0, 5), (9, 20)], -1),   # reading order, descending steps: no origin, listed lowest first
    ("join(complement(1..5),complement(10..20))", "complement(join(10..20,1..5))", [(9, 20), (200, 205)], -1),   # reading order, ascending steps: crosses the origin, a gap keeps the parts apart
    ("<10..20", "<10..20", [(9, 20)], 1),
    ("10..>20", "10..>20", [(9, 20)], 1),
    ("<1..>20", "<1..>20", [(0, 20)], 1),
    ("complement(<10..20)", "complement(<10..20)", [(9, 20)], -1),
    ("10^11", "10^11", [(10, 10)], 1),                                                     # the gap is where base 11 starts
    ("200^1", "200^1", [(0, 0)], 1),                                                       # across the origin of the 200 bp circle
    # across the origin of the 200 bp circle: ONE range past the length in memory, the usual join(...) in the text
    ("join(190..200,1..20)", "join(190..200,1..20)", [(189, 220)], 1),
    ("complement(join(190..200,1..20))", "complement(join(190..200,1..20))", [(189, 220)], -1),
    ("join(complement(1..20),complement(190..200))", "complement(join(190..200,1..20))", [(189, 220)], -1),   # the bottom strand's own order
    ("join(190..195,1..20)", "join(190..195,1..20)", [(189, 195), (200, 220)], 1),                 # a gap before the origin: two parts, only the tail passes it
    ("join(<190..200,1..>20)", "join(<190..200,1..>20)", [(189, 220)], 1),
    ("190..220", "join(190..200,1..20)", [(189, 220)], 1),                                         # already unwrapped text is understood too
    ("one-of(5,8)", "one-of(5,8)", [(4, 5), (7, 8)], 1),
    ("bond(1..5,10..20)", "bond(1..5,10..20)", [(0, 5), (9, 20)], 1),
    ("join(1..5,J00194.1:100..202)", "join(1..5,J00194.1:100..202)", [(0, 5)], 1),          # a part on another record
    ("join(1..5,gap(10),20..30)", "join(1..5,gap(10),20..30)", [(0, 5), (19, 30)], 1),      # a gap of 10 bases
]
IDS = [text for text, *_ in LOCATION_FORMS]
# Forms Biopython cannot be asked about: a part on another record and a gap() have no bases of their own here, and
# one-of / bond are not locations Biopython models the way we do.
NO_BIOPYTHON = ("J00194", "gap(", "one-of", "bond")
EDGE_LOCATIONS = [
    "1..400", "join(10..20,30..40)", "complement(join(60..70,80..90))", "<100..>120", "<150..180", "200..>230",
    "order(250..260,300..310)", "join(240..250,260..270,280..290)", "complement(320..330)",
    "join(330..340,complement(350..360))", "340^341", "370", "complement(320..390)",
    "join(380..400,1..20)", "complement(join(390..400,1..30))", "join(385..400,1..10,30..40)", "1..400", "1..20",
]


@pytest.mark.parametrize("text,written,spans,strand", LOCATION_FORMS, ids=IDS)
def test_01_09_a_location_parses_is_written_back_and_survives_a_save(text, written, spans, strand, tmp_path):
    """The three things a location must do: parse to the right bases and strand, be written in the form it came in (so a
    file we save is not quietly rewritten), and come back the same after a save and a reload. The written form must also
    parse to itself, or saving twice would keep changing the file."""
    doc = Document.new_sequence("l", BASES, True)
    doc.add_features([("misc_feature", text, [("label", "x")])])
    f = doc.features()[-1]
    assert (f.location, f.spans, f.strand) == (written, spans, strand), text
    doc.add_features([("misc_feature", f.location, [("label", "y")])])        # the written form is a fixed point
    g = doc.features()[-1]
    assert (g.location, g.spans, g.strand) == (f.location, f.spans, f.strand), text
    index = doc.set_feature(None, "gene", text, [])                           # set_feature takes the same text
    assert doc.features()[index].location == written, text

    # --- through a file and back
    one = Document.new_sequence("l", BASES, True)
    one.add_features([("misc_feature", text, [("label", "x")])])
    out = tmp_path / "loc.gb"
    one.save_genbank(out)
    (after,) = Document(out).features()
    assert (after.location, after.spans, after.strand) == (written, spans, strand), text
    if "gap(" in written:
        # gap(10) covers no base of ours (spans hold only 1..5 and 20..30) but its text is kept in the file, so a save does not
        # drop it; Biopython cannot read a gap(), so it has no location for the feature at all (nothing to compare)
        assert "join(1..5,gap(10),20..30)" in out.read_text(), "the gap(10) is written to the file as it came in"
        assert bio_read(out).features[0].location is None, "Biopython does not understand gap(): no location"
        return
    if written == "200^1":
        # The gap between the last base and the first one is the origin itself: we put it before base 1 and Biopython
        # after base 200, which on a circle is the same point. Nothing to compare.
        assert bio_parts(bio_read(out).features[0]) == [(200, 200)], text
        assert bio_read(out).features[0].location.strand == strand, text
        return
    if not any(skip in written for skip in NO_BIOPYTHON):
        # (a part's own strand is Biopython's only: a join can mix them, so only the positions are compared)
        assert bio_parts(bio_read(out).features[0]) == sorted(units.pieces(after, 200, True)), text
        assert bio_read(out).features[0].location.strand == strand, f"{text}: Biopython reads the same strand"

    # --- the same form on a LINEAR record, where nothing may run through the origin
    if max(e for _, e in spans) <= 200:
        flat = Document.new_sequence("l", BASES, False)
        flat.add_features([("misc_feature", text, [("label", "x")])])
        linear_out = tmp_path / "linear.gb"
        flat.save_genbank(linear_out)
        (after,) = Document(linear_out).features()
        assert (after.location, after.spans, after.strand) == (written, spans, strand), f"{text} (linear)"


def test_01_10_locations_outside_the_sequence_or_not_locations_are_refused(tmp_path):
    """A location that names bases the sequence does not have, or is not a location at all, is refused and leaves nothing
    behind: half-added features would be worse than none. A feature kind with a space in it is refused too (GenBank keys
    are one word)."""
    doc = Document.new_sequence("l", BASES, True)
    for bad in ("10..300", "0..5", "20..10", "bad", ""):
        with pytest.raises((OSError, ValueError)):
            doc.add_features([("misc_feature", bad, [])])
    assert len(doc.features()) == 0, "a refused feature leaves nothing behind"
    with pytest.raises(OSError):
        doc.add_features([("two words", "1..5", [])])


def test_01_11_a_fuzzy_end_range_is_kept_word_for_word(tmp_path):
    """`10..(20.30)` means the end is somewhere between 20 and 30. We do not model that, but it must never be cut down to
    its first base: the text is kept exactly, the feature is drawn over the widest extent the numbers allow, and the
    numbers move with the bases when the sequence is edited. A part on another record is kept in the file and the user is
    told it is not drawn."""
    gb = ("LOCUS       t                        200 bp    DNA     circular UNK 01-JAN-1980\n"
          "FEATURES             Location/Qualifiers\n"
          "     misc_feature    10..(20.30)\n                     /label=\"f\"\n"
          "     misc_feature    join(1..5,(10.20)..(30.40))\n                     /label=\"g\"\n"
          "     misc_feature    (10.20)..30\n                     /label=\"h\"\n"
          "     misc_feature    J00194.1:100..202\n                     /label=\"r\"\n"
          "ORIGIN\n        1 " + "acgt" * 50 + "\n//\n")
    src = tmp_path / "fz.gb"
    src.write_text(gb)
    doc = Document(str(src))
    shown = ["10..(20.30)", "join(1..5,(10.20)..(30.40))", "(10.20)..30", "J00194.1:100..202"]
    assert [f.location for f in doc.features()] == shown
    assert [f.spans for f in doc.features()] == [[(9, 30)], [(0, 40)], [(9, 30)], []]
    assert doc.notes == ["1 feature points to another record (J00194.1): kept in the file, not shown"]
    out = tmp_path / "fz2.gb"
    doc.write_genbank(str(out))
    assert [f.location for f in Document(str(out)).features()] == shown
    doc.replace(0, 0, "TT")   # the numbers of an ambiguous location move with the bases
    assert doc.features()[2].location == "(12.22)..32" and doc.features()[2].spans == [(11, 32)]
    with pytest.raises(OSError, match="outside"):
        doc.add_features([("misc_feature", "10..(20.300)", [])])


def test_01_12_the_edge_case_file_still_holds_every_form():
    """demo/edge_cases.gb is the file the format tests lean on: one circular record carrying every odd location form, kept
    as a file so it can be opened in the program and looked at, instead of being built inside a test. If an edit to it
    loses a form, the tests that read it would quietly get easier, so its contents are pinned here.

    Biopython must also read the awkward ones the way we do: a partial end is a Before/AfterPosition, a complement join is
    on the minus strand, and a join that mixes strands keeps one strand per part (which is why `genbank_check` compares
    part positions and only compares strands when the parts agree)."""
    doc = Document(EDGE_CASES)
    assert [f.location for f in doc.features()] == EDGE_LOCATIONS
    assert doc.circular and doc.length == 400
    by_label = {f.qualifiers.get("label", [""])[0]: f for f in bio_read(EDGE_CASES).features}
    assert type(by_label["fuzzy both ends"].location.start).__name__ == "BeforePosition"
    assert type(by_label["fuzzy both ends"].location.end).__name__ == "AfterPosition"
    assert type(by_label["fuzzy start"].location.start).__name__ == "BeforePosition"
    assert type(by_label["fuzzy end"].location.end).__name__ == "AfterPosition"
    assert by_label["complement of a join"].location.strand == -1
    assert [p.strand for p in by_label["mixed strands"].location.parts] == [1, -1]
    assert {p.strand for p in by_label["across the origin, complement"].location.parts} == {-1}
