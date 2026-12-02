"""Qualifier text: what a /note, /product or /translation holds after a trip through a file.

This is where a GenBank writer loses data quietly. A value may contain quotes, be too long for a line, or hold characters
the format never expected, and the file gives no sign that something was dropped or that a space appeared in the middle of
a word. It matters here beyond tidiness: a primer's whole sequence lives in a /note="sequence: ...", so a bad wrap is a
corrupted primer.

The awkward values live in demo/edge_cases.gb (one feature carrying all of them), so they can be opened in the program
rather than read as Python strings. The rules they check, all from document.rs `unwrap_text`:

  * a run of whitespace (spaces, tabs, line breaks) becomes ONE space -- a value cannot keep its own line breaks, because
    the format wraps long values over lines and a reader joins them back with a space;
  * in a /translation every whitespace is removed instead: a protein has no spaces;
  * a " inside a value is written doubled ("") and read back as one;
  * lines wrap at spaces, but a word longer than a line is never cut (cutting would insert a space when read back);
  * a flag such as /pseudo has no value and is written without "=".
"""

import os
import random
import tempfile
from pathlib import Path
import pytest

os.environ.setdefault("OPENDNA_DATA_DIR", tempfile.mkdtemp(prefix="opendna_test_"))
ROOT = Path(__file__).resolve().parents[2]

from opendna_core import Document
from genbank_check import bio_qualifiers, bio_read
from sample_files import EDGE_CASES

# Biopython warns about the width of the LOCUS line we write for short names; the parse itself is right.
pytestmark = pytest.mark.filterwarnings("ignore::Bio.BiopythonParserWarning")

WORD = "x" * 300                                     # longer than any line: never cut
LONG = " ".join(f"word{i}" for i in range(70))       # about 500 characters: wraps at spaces
UNICODE = ("é ü ñ 日本語 µ → ✓ " * 12).strip()
# What the feature labelled "awkward qualifiers" in edge_cases.gb must hold once read: the canonical form of what was
# written into it. Pinned here so an edit to the file that loses a case fails instead of weakening the test.
AWKWARD = [
    ("label", "awkward qualifiers"),
    ("note", 'say "hi" and ""twice"" here'),                      # quotes are doubled in the file, one again when read
    ("note", '"starts and ends with quotes"'),
    ("note", '"'),                                                # a lone quote: written as """"
    ("note", "line one line two line three and a tab"),           # the line breaks and the tab became single spaces
    ("note", LONG),
    ("note", UNICODE),
    ("note", "abc " * 14 + 'x"y "z" ""' + " end"),                # quotes right at the wrapping column
    ("note", f"before {WORD} after"),
    ("note", WORD),
    ("product", "x=y; /z=(1..2) [brackets] {braces}"),            # the /z= inside quotes is not a new qualifier
    ("translation", "MKVLLAGGT*"),                                # "MKV LLA\nGGT*" with every space removed
    ("pseudo", None),                                             # a flag: no value
]


@pytest.fixture(scope="module")
def edge():
    if not EDGE_CASES.exists():
        pytest.skip("no edge_cases.gb")
    doc = Document(EDGE_CASES)
    return doc, next(f for f in doc.features() if f.label == "awkward qualifiers")


def test_01_16_awkward_qualifier_text_is_read_in_its_canonical_form(edge):
    """Every awkward value in the file comes back as the canonical form of what was written, in the same order, with
    duplicate /note keys kept apart (a dictionary would lose them)."""
    _, feature = edge
    assert feature.qualifiers == AWKWARD


def test_01_17_biopython_reads_the_same_values(edge):
    """Biopython joins wrapped lines with a space, which is exactly the canonical form, so it must agree value for value.
    If it does not, the file says something different to other programs than it says to us."""
    doc, feature = edge
    got = bio_qualifiers(bio_read(EDGE_CASES).features[feature.index])
    assert got["note"] == [v for k, v in AWKWARD if k == "note"]
    assert got["translation"] == ["MKVLLAGGT*"]
    assert got["pseudo"] == [""]                                   # a flag reads as an empty value
    assert got["product"] == ["x=y; /z=(1..2) [brackets] {braces}"]


def test_01_18_the_file_is_written_inside_the_page_width_and_saving_again_changes_nothing(edge, tmp_path):
    """Lines stay inside the page (80 bytes, counted as bytes because a character such as 日 takes three), a flag is
    written bare, unicode survives as itself, and a word longer than a line runs past the margin rather than being cut.
    Saving the reloaded file must produce the same bytes, or every save would keep changing the file."""
    doc, _ = edge
    out = tmp_path / "q.gb"
    doc.save_genbank(out)
    text = out.read_text(encoding="utf-8")
    assert "日本語" in text and "/pseudo\n" in text
    assert WORD in text, "the 300-character word is on one line, not cut"
    assert all(len(line.encode()) <= 80 or WORD in line for line in text.splitlines())
    again = tmp_path / "q2.gb"
    Document(out).save_genbank(again)
    assert again.read_bytes() == out.read_bytes()
    (back,) = [f for f in Document(out).features() if f.label == "awkward qualifiers"]
    assert back.qualifiers == AWKWARD, "and the values are unchanged by the trip"


@pytest.mark.parametrize("n", range(40, 90))
def test_01_19_a_value_that_fills_the_last_line_keeps_no_trailing_space(n, tmp_path):
    """A primer's sequence is held in a /note, and for some lengths it ends exactly at the margin, leaving just enough
    room for the closing quote. That case used to come back with a space on the end, which would change the primer. Every
    length around the page width is tried so the full-last-line case is certainly hit, instead of hoping one length hits
    it."""
    rng = random.Random(n)
    note = "sequence: " + "".join(rng.choice("ACGT") for _ in range(n))
    doc = Document.new_sequence("w", "ACGT" * 20, False)
    doc.add_features([("primer_bind", "1..10", [("label", "p"), ("note", note)])])
    out = tmp_path / "w.gb"
    doc.save_genbank(out)
    assert Document(out).features()[0].qualifiers[1] == ("note", note)       # our own reader
    assert bio_read(out).features[0].qualifiers["note"] == [note], n         # and Biopython: no trailing space
    # a line is at most 79 wide, but a single unbreakable word (and the closing quote after it) may be longer
    assert all(len(line) <= 79 or " " not in line.strip() for line in out.read_text().splitlines()), n
