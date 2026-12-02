"""The text exports: GFF3, BED, the NCBI feature table, protein FASTA and sequence FASTA.

An export is how the work leaves this program for another one, so the numbers in it are read by software that cannot ask
what was meant. Each format counts positions its own way (GFF3 is 1-based and includes its end, BED is 0-based and does
not), the minus strand is written differently in each, and a CDS split over several parts carries a phase that depends on
the parts read before it. Getting any of that wrong puts a gene in the wrong place in somebody else's analysis.

The detailed checks below are on documents built here, where every base is known. The parametrized test after them runs
every format over every file of demo/, which is how an export that only breaks on a real file (a feature across the
origin, a minus-strand join, a record of a multi-record file) gets caught.
"""

import os
import tempfile
from pathlib import Path
import pytest

os.environ.setdefault("DNATELIER_DATA_DIR", tempfile.mkdtemp(prefix="dnatelier_test_"))
ROOT = Path(__file__).resolve().parents[2]

from dnatelier_core import Document
import exports
import multigb
import units
from editor import Editor, reverse_complement
from sample_files import SEQUENCE_FILES, crosses_origin

DEMO = ROOT / "demo" / "demo_vector.gb"
IDS = [fid for fid, _, _ in SEQUENCE_FILES]


# ---- every format, every file -------------------------------------------------------------------------------------------------

def documents(path, kind):
    """[(record name, Document)] of a file: one record, or each record of a file that holds several."""
    if kind != "multi":
        return [(None, Document(path))]
    return [(name, multigb.read_record(path, name)) for name, _, _ in multigb.records(path)]


def test_01_03_the_export_formats_write_the_coordinates_each_one_expects(tmp_path):
    """The text exports of a document (GFF3, BED, NCBI feature table with minus-strand parts as start > stop, proteins of a CDS
    on each strand, GFF3 phases of multi-part CDS, FASTA wrapped at 70, the submission pair). The project file (.dnatelier) is in
    test_project_file.py."""
    ed = Editor(Document(str(DEMO)), DEMO)
    # --- GFF3, BED, feature table, proteins
    gff = exports.gff3_text(ed)
    assert gff.startswith("##gff-version 3") and gff.count("\n") >= len(ed.features) + 2
    cds = exports.cds_features(ed)
    assert cds, "the demo vector has a CDS"
    f = cds[0]
    line = next(l for l in gff.splitlines() if l.split("\t")[2:3] == ["CDS"])
    assert line.split("\t")[6] == ("+" if f.strand > 0 else "-")
    assert len(exports.bed_text(ed).splitlines()) == sum(len(f.spans) for f in ed.features)
    tbl = exports.tbl_text(ed).splitlines()
    assert tbl[0] == f">Feature {exports.seq_id(ed)}"
    first = next(l for l in tbl if l.endswith("\tCDS"))
    a, b = (int(x.strip("<>")) for x in first.split("\t")[:2])
    assert (a < b) == (f.strand > 0), "the table lists minus-strand parts as start > stop"
    assert not any("ApEinfo" in l or "\tlabel\t" in l for l in tbl)
    assert exports.proteins_fasta(ed).startswith(">")
    gene = "ATGAAACCCGGGTAA"   # a real CDS on each strand (the demo files are random sequences)
    built = Editor(Document.new_sequence("t", "TT" + gene + "TT" + reverse_complement(gene) + "TT", False), "t.gb")
    built.add_features([("CDS", "3..17", [("label", "fwd")]), ("CDS", "complement(20..34)", [("label", "rev")])])
    assert [exports.protein_of(built, f) for f in exports.cds_features(built)] == ["MKPG", "MKPG"]
    lines = exports.tbl_text(built).splitlines()
    assert "3\t17\tCDS" in lines and "34\t20\tCDS" in lines and "\t\t\tnote\trev" in lines
    # GFF3 (1-based, end inclusive) and BED (0-based start, end exclusive) coordinates by hand for CDS 3..17 and
    # complement(20..34), and the bases at each GFF3 line are the CDS on its strand
    sid = exports.seq_id(built)
    body = [l for l in exports.gff3_text(built).splitlines() if not l.startswith("#")]
    assert body == [f"{sid}\tDNAtelier\tCDS\t3\t17\t.\t+\t0\tID=f0;Name=fwd", f"{sid}\tDNAtelier\tCDS\t20\t34\t.\t-\t0\tID=f1;Name=rev"]
    # the CDS phase of each part is counted from the bases of the parts read before it (the rightmost first on the minus strand), a CDS
    # through the origin is read as one stretch: join(56..60,1..7) is 5 + 7 bases, so its second line starts one base into a codon
    circle = Editor(Document.new_sequence("c", "ACGT" * 15, True), "c.gb")
    circle.add_features([("CDS", "join(56..60,1..7)", [("label", "oc")]), ("CDS", "complement(join(3..10,20..26))", [("label", "m")]),
                         ("CDS", "join(3..10,20..25)", [("label", "s"), ("codon_start", "2")])])
    phases = [(l.split("\t")[3], l.split("\t")[4], l.split("\t")[7]) for l in exports.gff3_text(circle).splitlines() if "\tCDS\t" in l]
    assert phases == [("56", "60", "0"), ("1", "7", "1"), ("3", "10", "2"), ("20", "26", "0"), ("3", "10", "1"), ("20", "25", "2")]
    assert exports.bed_text(built).splitlines() == [f"{sid}\t2\t17\tfwd\t0\t+", f"{sid}\t19\t34\trev\t0\t-"]
    whole = built.doc.sequence()
    for l in body:
        _, _, _, start, end, _, strand, _, _ = l.split("\t")
        got = whole[int(start) - 1:int(end)]
        assert (got if strand == "+" else reverse_complement(got)) == gene, l
    assert exports.translate("ATGAAATAA") == "MK*"
    assert exports.fasta_text("x", "A" * 75).splitlines()[1:] == ["A" * 70, "A" * 5]
    # --- the submission pair
    fsa, tbl_file = exports.write_submission(ed, tmp_path / "sub.tbl")
    assert fsa.read_text().startswith(f">{exports.seq_id(ed)}") and tbl_file.exists()


@pytest.mark.parametrize("fid,path,kind", SEQUENCE_FILES, ids=IDS)
def test_01_04_every_format_writes_every_demo_file(fid, path, kind, tmp_path):
    """Each format, over every file of demo/. The detailed tests above use documents built here; this one is what catches
    an export that only goes wrong on a real file -- a feature running through the origin, a minus-strand join, a record
    taken out of a multi-record file, or the 4.6 Mb genome.

    What must hold for every file: GFF3 and BED write one line per drawable part and never a `source` or `primer_bind`
    feature (the window leaves those out of its lists, so the exports must agree); every position named is inside the
    sequence; the feature table names the record; the FASTA holds the bases; and a CDS exports a protein."""
    for name, doc in documents(path, kind):
        what = fid if name is None else f"{fid}#{name}"
        ed = Editor(doc, tmp_path / "x.gb")
        drawable = [f for f in doc.features() if f.kind not in ("source", "primer_bind") and f.spans]
        parts = sum(len(units.pieces(f, doc.length, doc.circular)) for f in drawable)

        gff = exports.gff3_text(ed)
        assert gff.startswith("##gff-version 3"), what
        body = [l for l in gff.splitlines() if not l.startswith("#")]
        bed = exports.bed_text(ed).splitlines()
        assert len(body) == parts and len(bed) == parts, what
        # A feature between two bases (`340^341`, an insertion site) covers no base, and both formats write it as a
        # zero-length site: start == end. Its own test below pins that; here it only has to stay inside the sequence.
        empty = {p[0] for f in drawable for p in units.pieces(f, doc.length, doc.circular) if p[0] == p[1]}
        for line in body:                                     # GFF3: 1-based, end included, inside the sequence
            cols = line.split("\t")
            start, end = int(cols[3]), int(cols[4])
            assert cols[6] in ("+", "-"), (what, line)
            assert start <= end <= doc.length, (what, line)
            assert start >= 1 or (start == end == 0), (what, line)   # 0 only for a site before the very first base
        for line in bed:                                      # BED: 0-based start, end excluded
            cols = line.split("\t")
            start, end = int(cols[1]), int(cols[2])
            assert 0 <= start <= end <= doc.length, (what, line)
            assert start < end or start in empty, (what, line)

        tbl = exports.tbl_text(ed).splitlines()
        assert tbl[0] == f">Feature {exports.seq_id(ed)}", what
        assert not any("ApEinfo" in l for l in tbl), f"{what}: the drawing colours are ours, not part of a submission"

        fasta = exports.fasta_text(exports.seq_id(ed), doc.sequence())
        assert "".join(fasta.splitlines()[1:]) == doc.sequence(), what
        assert all(len(l) <= 70 for l in fasta.splitlines()[1:]), what
        if exports.cds_features(ed):
            assert exports.proteins_fasta(ed).startswith(">"), what


def test_01_05_a_feature_across_the_origin_is_exported_as_its_pieces(tmp_path):
    """A feature running through the origin covers two stretches of the file's bases, and neither GFF3 nor BED can say
    "this wraps". Each piece must therefore be written on its own, inside the sequence, never as one line running past
    the end, which a reader would silently clip or drop.

    Every demo file is searched rather than taken one at a time, so the test can insist it really found some: a run that
    checked nothing would otherwise look just like a run that passed."""
    checked = []
    for fid, path, kind in SEQUENCE_FILES:
        for name, doc in documents(path, kind):
            across = [f for f in doc.features() if crosses_origin(f, doc) and f.kind not in ("source", "primer_bind")]
            if not across:
                continue
            ed = Editor(doc, tmp_path / "x.gb")
            bed = exports.bed_text(ed).splitlines()
            gff = [l.split("\t") for l in exports.gff3_text(ed).splitlines() if not l.startswith("#")]
            for f in across:
                pieces = units.pieces(f, doc.length, doc.circular)
                # GFF3 (1-based, end included): a line per piece, inside the sequence, start <= end, the feature's strand, and
                # together exactly the feature's bases (the lines of this feature share its ID)
                lines = [c for c in gff if f"ID=f{f.index};" in c[8] + ";"]
                assert len(lines) == len(pieces), (fid, f.location)
                covered = set()
                for c in lines:
                    start, end = int(c[3]), int(c[4])
                    assert 1 <= start <= end <= doc.length, (fid, f.location, c)
                    assert c[6] == ("+" if f.strand > 0 else "-"), (fid, f.location, c)
                    covered |= set(range(start, end + 1))
                assert covered == {b % doc.length + 1 for a, e in f.spans for b in range(a, e)}, (fid, f.location)   # spans run past the end: read modulo the length
                assert sum(int(c[4]) - int(c[3]) + 1 for c in lines) == len(covered), "no base is written twice"
                # at least two: the tail before the origin and the head after it (a join may bring parts of its own)
                assert len(pieces) >= 2, (fid, f.location)
                assert all(0 <= a < b <= doc.length for a, b in pieces), (fid, f.location, pieces)
                for start, end in pieces:
                    assert any(l.split("\t")[1:3] == [str(start), str(end)] for l in bed), (fid, f.location, (start, end))
                checked.append((fid, f.location))
    assert len(checked) >= 5, checked        # the pFG051 pair on both strands, and the three in edge_cases.gb
    assert {fid for fid, _ in checked} >= {"plasmid2_gb", "plasmid2_dna", "edge_cases"}, checked


def test_01_06_a_feature_between_two_bases_is_written_as_a_zero_length_site(tmp_path):
    """A `340^341` feature marks the gap between two bases (an insertion site): it covers no base at all.

    Counting its start the usual way would write start = end + 1, which the GFF3 spec forbids (start must be <= end) and
    which lets a strict parser refuse the whole file over one line. GFF3's own form for a site between bases is
    start == end, read as "to the right of that base", so base 340 for the gap between 340 and 341. BED writes the same
    thing as a zero-length interval.

    A one-base feature is a different thing and is written normally by both."""
    doc = Document.new_sequence("gap", "ACGT" * 100, True)
    doc.add_features([("misc_feature", "340^341", [("label", "between")]),
                      ("misc_feature", "370", [("label", "one base")])])
    ed = Editor(doc, tmp_path / "x.gb")
    gff = {dict(kv.split("=", 1) for kv in l.split("\t")[8].split(";"))["Name"]: l.split("\t")[3:5]
           for l in exports.gff3_text(ed).splitlines() if not l.startswith("#")}
    bed = {l.split("\t")[3]: l.split("\t")[1:3] for l in exports.bed_text(ed).splitlines()}
    assert gff["between"] == ["340", "340"], "start == end, the site to the right of base 340"
    assert bed["between"] == ["340", "340"], "zero length"
    # (BED has no quoting, so a name with a space in it is written with underscores)
    assert gff["one base"] == ["370", "370"] and bed["one_base"] == ["369", "370"], "a real base is written normally"
    tbl = exports.tbl_text(ed).splitlines()
    assert "370\t370\tmisc_feature" in tbl, "the feature table writes a real base as start = stop"

    # the gap between the last base and the first one of the circle (`400^1`) is the origin itself, and it too is a site, not a base
    doc.add_features([("misc_feature", "400^1", [("label", "origin site")])])
    assert doc.features()[-1].spans == [(0, 0)]
    bed = {l.split("\t")[3]: l.split("\t")[1:3] for l in exports.bed_text(Editor(doc, tmp_path / "x.gb")).splitlines()}
    assert bed["origin_site"] == ["0", "0"], "BED: a zero-length interval at the origin"

    # a site before the very first base is the one case where GFF3 writes 0: there is no base to its left
    edge = Document.new_sequence("edge", "ACGT" * 10, False)
    edge.add_features([("misc_feature", "0^1", [("label", "before the start")])])
    first = next(l for l in exports.gff3_text(Editor(edge, tmp_path / "e.gb")).splitlines() if not l.startswith("#"))
    assert first.split("\t")[3:5] == ["0", "0"]
