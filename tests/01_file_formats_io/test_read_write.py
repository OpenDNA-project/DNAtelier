"""Every sequence file of demo/ read and written again, one test per file.

This is the guard that opening a file and saving it never changes what it holds. It replaces the two loops that used to do
this over two different hand-picked subsets of demo/ (test_roundtrip's "real files" and "every demo file" tests) and the
file half of test_core_formats' location test: one list of files (sample_files.SEQUENCE_FILES), every check on every file,
one pass/fail line each.

Nothing is written next to the demo files: the copies in sample_files are read, everything written goes to tmp_path.
"""

import os
import tempfile
from pathlib import Path
import pytest

os.environ.setdefault("OPENDNA_DATA_DIR", tempfile.mkdtemp(prefix="opendna_test_"))
ROOT = Path(__file__).resolve().parents[2]

from opendna_core import Document
import multigb
from genbank_check import assert_biopython_agrees, bio_read, snap
from sample_files import SEQUENCE_FILES, crosses_origin

# Biopython warns about the width of the LOCUS line we write for short names; the parse itself is right.
pytestmark = pytest.mark.filterwarnings("ignore::Bio.BiopythonParserWarning")

# What each file holds. A file that quietly loses a feature on the way in still round trips with itself, so what is read
# is pinned here; these numbers also say, at a glance, what each demo file is for.
EXPECTED = {
    "plasmid_gb": dict(length=5936, circular=True, features=19, across=1),       # 1 primer site across the origin
    "plasmid2_gb": dict(length=3780, circular=True, features=42, across=4),      # 2 primer sites + the 2 test_feature_ori_*
    "plasmid2_dna": dict(length=3780, circular=True, features=72, across=4),     # the same plasmid, the binary file
    "edge_cases": dict(length=400, circular=True, features=18, across=3),        # the odd locations and qualifiers
    "vector": dict(length=1834, circular=True, features=3, across=0),
    "insert": dict(length=700, circular=False, features=2, across=0),
    "terminator": dict(length=220, circular=False, features=1, across=0),
    "genome": dict(length=4631469, circular=True, features=10092, across=0),     # 29 minus-strand joins
    "vibrio": {"NC_002505": dict(length=2961149, circular=True, features=5412, across=0),
               "NC_002506": dict(length=1072315, circular=True, features=2034, across=0)},
}
IDS = [fid for fid, _, _ in SEQUENCE_FILES]


def documents(path, kind):
    """[(record name, Document)] of a file: one record, or each record of a file that holds several."""
    if kind != "multi":
        return [(None, Document(path))]
    with pytest.raises(OSError, match="GenBank records"):
        Document(path)                        # one Document is one record: the app reads such a file a record at a time
    return [(name, multigb.read_record(path, name)) for name, _, _ in multigb.records(path)]


def assert_holds(doc, expected, what):
    assert doc.length == expected["length"], what
    assert doc.circular == expected["circular"], what
    assert len(doc.features()) == expected["features"], what
    assert sum(1 for f in doc.features() if crosses_origin(f, doc)) == expected["across"], what


@pytest.mark.parametrize("fid,path,kind", SEQUENCE_FILES, ids=IDS)
def test_01_20_a_file_read_and_written_again_holds_the_same(fid, path, kind, tmp_path):
    """Read the file, write it as GenBank, read that: same name, definition, topology, bases (case as typed) and every
    feature (kind, location text, ranges, strand, qualifiers). Writing the reloaded file again is byte-identical, so a save
    is a fixed point and not a slow drift. A reloaded document has nothing to save."""
    if not path.exists():
        pytest.skip(f"{fid}: file not in demo/")
    for name, doc in documents(path, kind):
        what = fid if name is None else f"{fid}#{name}"
        expected = EXPECTED[fid] if name is None else EXPECTED[fid][name]
        assert_holds(doc, expected, what)
        before = snap(doc)
        assert before["features"], f"{what}: the file should have annotations to make this meaningful"
        first, second, third = (tmp_path / f"{n}.gb" for n in ("1", "2", "3"))
        doc.save_genbank(first)
        back = Document(first)
        assert snap(back) == before, what
        assert [f.spans for f in back.features()] == [f.spans for f in doc.features()], what
        assert [f.strand for f in back.features()] == [f.strand for f in doc.features()], what
        assert not back.modified, f"{what}: a file just read has nothing to save"
        assert_holds(back, expected, what)
        back.save_genbank(second)
        Document(second).save_genbank(third)
        assert first.read_bytes() == second.read_bytes() == third.read_bytes(), what


@pytest.mark.parametrize("fid,path,kind", SEQUENCE_FILES, ids=IDS)
def test_01_21_biopython_reads_the_file_and_our_copy_the_same_way(fid, path, kind, tmp_path):
    """Biopython is the independent reader. It must find in the ORIGINAL file what we found (bases, every feature, part and
    qualifier) -- otherwise a reader that drops a qualifier on open would still agree with itself after a save -- and the
    same again in the file WE wrote, with every location written as the original has it (the ones across the origin and the
    minus-strand joins included). A .dna file has no GenBank text to compare the original with, and a file of several
    records is not one SeqIO record: those are checked on what we write from them."""
    if not path.exists():
        pytest.skip(f"{fid}: file not in demo/")
    for name, doc in documents(path, kind):
        what = fid if name is None else f"{fid}#{name}"
        if kind == "genbank":
            assert_biopython_agrees(path, doc)
        out = tmp_path / f"{what.replace('#', '_')}.gb"
        doc.save_genbank(out)
        assert_biopython_agrees(out, doc)
        if kind == "genbank":
            assert [str(f.location) for f in bio_read(out).features] == [str(f.location) for f in bio_read(path).features], what


def test_01_22_the_demo_files_together_cover_what_the_readers_must_handle():
    """The checks above are only worth as much as the files they run on: the set must keep a feature across the origin on
    each strand, a minus-strand join, a circular and a linear file, and a file of several records. Removing a demo file
    that is the last of its kind fails here instead of quietly weakening every test above."""
    present = [(fid, path, kind) for fid, path, kind in SEQUENCE_FILES if path.exists()]
    assert len(present) >= 8, "most of demo/ is missing"
    across_plus, across_minus, minus_joins, circular, linear, multi = 0, 0, 0, 0, 0, 0
    for fid, path, kind in present:
        multi += kind == "multi"
        for _, doc in documents(path, kind):
            circular += doc.circular
            linear += not doc.circular
            for f in doc.features():
                if crosses_origin(f, doc):
                    across_plus += f.strand >= 0
                    across_minus += f.strand < 0
                minus_joins += f.strand < 0 and len(f.spans) > 1
    assert across_plus >= 2 and across_minus >= 2, (across_plus, across_minus)
    assert minus_joins >= 1 and circular >= 2 and linear >= 2 and multi >= 1
