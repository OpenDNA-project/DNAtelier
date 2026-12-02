"""File round trips: GenBank / .dna / FASTA files written by us read back the same (by us and by Biopython), odd content
survives, and the real demo files keep everything through a save.

Real files (copies of demo/, see sample_files.py) are used when present (skipped otherwise); everything is written in tmp_path.
The reading, writing and agreement with Biopython of the demo files is in files/."""

import os
import random
import tempfile
from collections import Counter
from pathlib import Path
import pytest

os.environ["DNATELIER_DATA_DIR"] = tempfile.mkdtemp(prefix="dnatelier_test_")
ROOT = Path(__file__).resolve().parents[2]

from Bio import SeqIO
from dnatelier_core import Document, Fasta
import primer_db
import units
from editor import arrow, is_directional, reverse_complement
from genbank_check import bio_read, snap
from sample_files import PLASMID2, DNA_FILE as PLASMID_DNA   # copies

# Biopython warns about the width of the LOCUS line we write for short names; the parse itself is right.
pytestmark = pytest.mark.filterwarnings("ignore::Bio.BiopythonParserWarning")


@pytest.fixture(autouse=True)
def private_primer_db(tmp_path, monkeypatch):
    monkeypatch.setattr(primer_db, "_db", primer_db.PrimerDB(tmp_path / "primers.tsv"))


def dna(n, seed):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def fasta_text(records, width=60, eol="\n", final=True, blank_after=0):
    """records: [(header, bases)] -> text wrapped at `width`."""
    lines = []
    for header, bases in records:
        lines.append(">" + header)
        lines += [bases[i:i + width] for i in range(0, len(bases), width)]
    return eol.join(lines) + (eol if final else "") + eol * blank_after


def write(path, text):
    path.write_bytes(text.encode("utf-8"))
    return path

RECORDS = [("chr1 first one", dna(250, 1)), ("chr2", dna(130, 2)), ("chr3 last", dna(61, 3)), ("empty_one", "")]
FA = ">chr1 first\nACGTACGTAC\nGTAC\n>chr2\nTTTTTTTTTT\nTT\n"


def test_01_25_real_features_across_the_origin_on_both_strands(tmp_path):
    """pFG051_Chlor carries two 100 bp annotations across the origin, one per strand, in both the .gb and the .dna file. Each is
    held as ONE range past the length, written back as join(...) / complement(join(...)) unchanged, and covers the bases the
    plasmid's end and start really hold."""
    for path in (PLASMID2, PLASMID_DNA):
        doc = Document(path)
        seq = doc.sequence().upper()
        assert doc.length == 3780
        wanted = {"test_feature_ori_F": ("join(3731..3780,1..50)", [(3730, 3830)], 1, seq[3730:] + seq[:50]),
                  "test_feature_ori_R": ("complement(join(3761..3780,1..80))", [(3760, 3860)], -1,
                                         reverse_complement(seq[3760:] + seq[:80]))}
        out = tmp_path / (path.stem + "_saved.gb")
        doc.save_genbank(out)
        back, rec = Document(out), bio_read(out)
        for label, (location, spans, strand, bases) in wanted.items():
            for d in (doc, back):
                (f,) = [x for x in d.features() if x.label == label]
                assert (f.kind, f.location, f.spans, f.strand) == ("misc_feature", location, spans, strand), (path.name, label)
                assert "".join(units.read_dna(d, f)).upper() == (bases if strand > 0 else reverse_complement(bases)), (path.name, label)   # read_dna: the top strand
            (bio,) = [x for x in rec.features if x.qualifiers.get("label") == [label]]
            assert str(bio.extract(rec.seq)).upper() == bases, (path.name, label)


def test_01_26_a_dna_file_matches_its_genbank_export():
    """The two pFG051_Chlor files are the same plasmid saved twice, so one is the oracle for the other: the bases, the 15 primers
    of the .dna file, and the direction of its features."""
    dna_doc, gb = Document(PLASMID_DNA), Document(PLASMID2)
    assert dna_doc.length == gb.length == 3780 and dna_doc.circular and gb.circular
    assert dna_doc.sequence().upper() == gb.sequence().upper()
    assert len(dna_doc.primers()) == 15, "the .dna file's primer list"
    feats = dna_doc.features()
    cds = [f for f in feats if f.kind == "CDS"]
    assert cds and all(arrow(f) != 0 for f in cds), "CDSs keep their arrow"
    assert any(arrow(f) == 0 for f in feats if f.kind == "misc_feature"), "a .dna file marks features without direction"
    assert not is_directional("misc_feature", []) and is_directional("CDS", [])
    assert is_directional("misc_feature", [("directional", "yes")]) and not is_directional("promoter", [("directional", "no")])

    # --- the feature sets are NOT the same (the .dna file holds 72, the .gb 42), so they are compared as they really are:
    # by (kind, location, strand), counting repeats
    by = lambda d: Counter((f.kind, f.location, f.strand) for f in d.features())
    in_dna, in_gb = by(dna_doc), by(gb)
    assert (len(feats), len(gb.features())) == (72, 42)
    assert sum((in_gb & in_dna).values()) == 39, "39 of the .gb's 42 features are in the .dna file with the same kind, location and strand"
    assert sorted((in_gb - in_dna).elements()) == [("CDS", "1690..3120", 1), ("misc_feature", "1474..1492", 1),
                                                   ("promoter", "complement(1058..1265)", -1)], "the 3 the .dna file does not have as written"
    assert sum((in_dna - in_gb).values()) == 33, "and 33 of the .dna file's features are not in the .gb"
    kinds_dna, kinds_gb = Counter(f.kind for f in feats), Counter(f.kind for f in gb.features())
    assert kinds_dna == {"misc_feature": 41, "primer_bind": 15, "CDS": 5, "misc_signal": 4, "terminator": 2, "rep_origin": 1,
                         "-10_signal": 1, "promoter": 1, "gene": 1, "-35_signal": 1}
    assert kinds_gb == {"misc_feature": 18, "primer_bind": 15, "misc_signal": 3, "terminator": 2, "CDS": 2, "rep_origin": 1, "promoter": 1}
    assert set(kinds_dna) - set(kinds_gb) == {"gene", "-10_signal", "-35_signal"}, "kinds the .dna file has and the .gb has none of"
    assert not set(kinds_gb) - set(kinds_dna), "every kind of the .gb is in the .dna file"
    assert in_gb[("CDS", "1690..3120", 1)] == 1 and not in_dna[("CDS", "1690..3120", 1)], "the .gb has one CDS 1690..3120 ..."
    assert all(in_dna[("CDS", loc, 1)] == 1 for loc in ("1690..1693", "1694..1700", "1702..3120")) and in_dna[("gene", "1702..3120", 1)] == 1, \
        "... where the .dna file has three CDS pieces of it and a gene over the last one"


def test_01_27_an_edit_inside_a_feature_is_saved_and_undone(tmp_path):
    """Inserting inside a real feature of the .dna file moves the feature; saved as GenBank, Biopython agrees; undo puts it back."""
    doc = Document(PLASMID_DNA)
    target = next(f for f in doc.features() if f.kind != "source" and len(f.spans) == 1
                  and f.spans[0][1] - f.spans[0][0] > 20)
    start, end = target.spans[0]
    doc.insert(start + 10, "GATTACA")
    assert doc.features()[target.index].spans == [(start, end + 7)] and doc.modified
    out = tmp_path / "edited.gb"
    doc.save_genbank(out)
    assert not doc.modified
    rec = SeqIO.read(out, "genbank")
    assert str(rec.seq) == doc.sequence().upper() and len(rec.features) == len(doc.features())
    bio = rec.features[target.index]
    assert (int(bio.location.start), int(bio.location.end)) == (start, end + 7)
    assert doc.undo() and doc.features()[target.index].spans == [(start, end)]


def test_01_28_sequences_at_the_edges_of_the_format_round_trip(tmp_path):
    """Topology and its toggle (one undo step); one-base, tiny and empty sequences in both topologies; a gap letter; lower and
    mixed case kept as typed, written in 10-base blocks, the same on every save; an EMBL file, read and saved as GenBank."""
    first, second = tmp_path / "first.gb", tmp_path / "second.gb"
    # --- topology, and a toggle after loading (one undo step)
    for circular in (True, False):
        doc = Document.new_sequence("topo", "ACGTACGTTTGACCA" * 7, circular)
        out = tmp_path / "t.gb"
        doc.save_genbank(out)
        assert (" circular " in out.read_text()) == circular and (" linear " in out.read_text()) != circular
        back = Document(out)
        assert back.circular is circular and back.sequence() == doc.sequence()
        back.set_topology(not circular)
        back.save_genbank(out)
        assert Document(out).circular is (not circular)
        assert back.undo() and back.circular is circular

    # --- one base and other tiny sequences, both topologies
    for bases in ("A", "g", "N", "AC", "acgtNRYKMSWBDHVU"):
        for circular in (False, True):
            doc = Document.new_sequence("tiny", bases, circular)
            doc.add_features([("misc_feature", f"1..{len(bases)}", [("label", "all of it")])])
            out = tmp_path / "tiny.gb"
            doc.save_genbank(out)
            back = Document(out)
            assert (back.sequence(), back.length, back.circular, back.name) == (bases, len(bases), circular, "tiny"), (bases, circular)
            assert snap(back) == snap(doc), (bases, circular)
            rec = bio_read(out)
            assert str(rec.seq) == bases.upper() and len(rec.features) == 1, (bases, circular)
    # an empty sequence, and one edited down to nothing
    for circular in (False, True):
        doc = Document.new_sequence("empty", "", circular)
        out = tmp_path / "empty.gb"
        doc.save_genbank(out)
        back = Document(out)
        assert (back.length, back.sequence(), back.circular, back.name) == (0, "", circular, "empty"), circular
    # edited down to nothing: the file written holds no bases (not the 4 it had), reloads empty, Biopython reads 0 bases
    for circular in (False, True):
        doc = Document.new_sequence("shrunk", "ACGT", circular)
        doc.delete(0, 4)
        out = tmp_path / "s.gb"
        doc.save_genbank(out)
        assert out.exists() and not doc.modified and doc.length == 0
        back = Document(out)
        assert (back.length, back.sequence(), back.circular, back.name) == (0, "", circular, "shrunk"), circular
        text = out.read_text(encoding="utf-8")
        assert "ORIGIN" in text and not any(c in "ACGTacgt" for c in text.split("ORIGIN", 1)[1]), circular
        assert len(bio_read(out).seq) == 0, circular

    # --- a gap letter
    doc = Document.new_sequence("gap", "ACGT-ACGT", False)
    out = tmp_path / "gapletter.gb"
    doc.save_genbank(out)
    assert Document(out).sequence() == "ACGT-ACGT"

    # --- lower and mixed case bases kept as typed, written in 10-base blocks, the same on every save
    src = tmp_path / "case.gb"
    src.write_text(
        "LOCUS       case                      60 bp    DNA     linear UNK 01-JAN-1970\n"
        "FEATURES             Location/Qualifiers\n"
        "     misc_feature    5..20\n"
        '                     /label="x"\n'
        "ORIGIN      \n"
        "        1 acgtacgtac GTACGTACGT nnnnRYKMac gtACGTacgt ACGTACGTac gtacgtacgt\n"
        "//\n")
    doc = Document(src)
    assert doc.sequence() == "acgtacgtacGTACGTACGTnnnnRYKMacgtACGTacgtACGTACGTacgtacgtacgt"
    assert doc.sequence(8, 14) == "acGTAC"                              # slices keep the case too
    doc.save_genbank(first)
    assert Document(first).sequence() == doc.sequence()
    origin = first.read_text().split("ORIGIN")[1].splitlines()[1]
    assert origin.split()[1:] == ["acgtacgtac", "GTACGTACGT", "nnnnRYKMac", "gtACGTacgt", "ACGTACGTac", "gtacgtacgt"]
    Document(first).save_genbank(second)
    assert first.read_bytes() == second.read_bytes()
    assert str(bio_read(first).seq) == doc.sequence().upper()
    doc.insert(0, "TTT")
    assert doc.sequence()[:6] == "TTTacg", "an edit keeps the case of what was typed"

    # --- an EMBL file (the sample of the format definition) is read, features and bases as Biopython reads them, and saved as GenBank
    embl = tmp_path / "s.embl"
    embl.write_text("ID   HQ324066; SV 1; linear; genomic DNA; STD; PLN; 84 BP.\nXX\n"
                    "DE   Trinia glauca tRNA-Leu (trnL) gene, intron; chloroplast.\nXX\n"
                    "FH   Key             Location/Qualifiers\nFH\n"
                    "FT   source          1..84\nFT                   /organism=\"Trinia glauca\"\n"
                    "FT   gene            <1..>84\nFT                   /gene=\"trnL\"\n"
                    "FT                   /note=\"tRNA-Leu; tRNA-Leu(UAA)\"\nXX\n"
                    "SQ   Sequence 84 BP; 35 A; 16 C; 20 G; 13 T; 0 other;\n"
                    "     gggcaatcct gagccaaatc ctattttaca aaaacaaaca aaggcccaga aggtgaaaaa        60\n"
                    "     aggataggtg cagagactca atgg                                               84\n//\n")
    got, ref = Document(embl), SeqIO.read(embl, "embl")
    assert (got.length, got.circular, got.sequence().upper()) == (84, False, str(ref.seq).upper())
    assert [(f.kind, f.location) for f in got.features()] == [("source", "1..84"), ("gene", "<1..>84")]
    assert dict(got.features()[1].qualifiers) == {"gene": "trnL", "note": "tRNA-Leu; tRNA-Leu(UAA)"}
    got.save_genbank(tmp_path / "s.gb")
    assert Document(tmp_path / "s.gb").sequence() == got.sequence()


# ---- FASTA -----------------------------------------------------------------------------------------------------------------


def test_01_23_fasta_files_are_read_like_biopython(tmp_path):
    """The multi-record FASTA index reads each record (pieces across line breaks, ends clipped, index written and reused);
    line-ending, blank-line, case and byte-order-mark variants all give the same bases; each record opens as a document."""
    # --- the multi-record index reads each record
    path = write(tmp_path / "multi.fa", fasta_text(RECORDS))
    fa = Fasta(path)
    assert fa.sequences() == [("chr1", 250), ("chr2", 130), ("chr3", 61), ("empty_one", 0)]
    bio = {r.id: str(r.seq) for r in SeqIO.parse(path, "fasta")}
    for name, length in fa.sequences():
        assert fa.fetch(name, 0, length) == bio[name]
        assert fa.fetch(name, 0, 10_000) == bio[name], "an end past the sequence is clipped"
        assert Document.from_fasta(path, name).sequence() == bio[name], "each record opens as its own document"
    for start, end in [(0, 1), (59, 61), (55, 130), (249, 250), (119, 121), (0, 250)]:   # across line breaks, first and last base
        assert fa.fetch("chr1", start, end) == bio["chr1"][start:end]
    doc = Document.from_fasta(path, "chr2")
    assert (doc.name, doc.length, doc.circular) == ("chr2", 130, False)
    assert (tmp_path / "multi.fa.fai").exists(), "the index is written beside the file"
    assert Fasta(path).sequences() == fa.sequences(), "and reused on the next open"

    # --- line ending and case variants give the same bases
    bases = {"chr1": dna(150, 7), "chr2": dna(77, 8)}
    records = list(bases.items())
    variants = {
        "crlf": fasta_text(records, eol="\r\n"),
        "no final newline": fasta_text(records, final=False),
        "trailing blank lines": fasta_text(records, blank_after=3),
        "lower case": fasta_text([(h, b.lower()) for h, b in records]),
        "crlf no final newline": fasta_text(records, eol="\r\n", final=False),
        "crlf blank lines": fasta_text(records, eol="\r\n", blank_after=2),
        "mixed case": fasta_text([(h, b[:50] + b[50:].lower()) for h, b in records]),
        "one long line": fasta_text(records, width=10_000),
    }
    for i, (variant, text) in enumerate(variants.items()):
        path = write(tmp_path / f"v{i}.fa", text)                       # one file per variant: no stale index from the last one
        fa = Fasta(path)
        bio = {r.id: str(r.seq) for r in SeqIO.parse(path, "fasta")}
        assert fa.sequences() == [("chr1", 150), ("chr2", 77)], variant
        for name, length in fa.sequences():
            got = fa.fetch(name, 0, length)
            assert got.upper() == bases[name] and got == bio[name], f"{variant}: no \\r, no blank line in the bases; case as in the file"
            assert Document.from_fasta(path, name).sequence() == got, variant
        assert fa.fetch("chr1", 148, 152) == bio["chr1"][148:150], variant

    # --- a byte order mark before the first header
    path = tmp_path / "bom.fa"
    path.write_bytes(b"\xef\xbb\xbf" + FA.encode())
    fasta = Fasta(str(path))
    assert fasta.sequences() == [("chr1", 14), ("chr2", 12)]
    assert fasta.fetch("chr1", 0, 14) == "ACGTACGTACGTAC" and fasta.fetch("chr2", 0, 4) == "TTTT"
    assert Document.from_fasta(str(path), "chr1").sequence() == "ACGTACGTACGTAC"


def test_01_24_fasta_writing_is_the_string_edit_of_the_file(tmp_path):
    """Writing a FASTA after an edit equals the string edit of the file (to another file and in place, replacing the index),
    Biopython reads the export with the same ids; the other records are copied byte for byte, with CRLF or a byte order mark
    kept; exporting does not mark the document saved."""
    # --- the export is read by Biopython with the same ids and sequences
    src = write(tmp_path / "src.fa", fasta_text(RECORDS))
    doc = Document.from_fasta(src, "chr2")
    dst = tmp_path / "export.fa"
    doc.insert(10, "GATTACA")
    doc.write_fasta(src, dst)
    recs = {r.id: r for r in SeqIO.parse(dst, "fasta")}
    assert list(recs) == ["chr1", "chr2", "chr3", "empty_one"] and recs["chr1"].description == "chr1 first one"
    assert str(recs["chr2"].seq) == doc.sequence()
    for header, bases in (RECORDS[0], RECORDS[2]):
        assert str(recs[header.split()[0]].seq) == bases
    assert doc.modified, "exporting does not mark the document saved (the caller does)"

    # --- equals the string edit of the file
    records = [(h, b) for h, b in RECORDS if b]
    text = fasta_text(records)
    src = write(tmp_path / "genome.fa", text)
    doc = Document.from_fasta(src, "chr2")
    doc.insert(5, "GGGGGGG")
    doc.delete(100, 110)
    doc.replace(0, 3, "tt")
    new_chr2 = RECORDS[1][1]                                            # the same edits on a plain string, in the same order
    new_chr2 = new_chr2[:5] + "GGGGGGG" + new_chr2[5:]
    new_chr2 = new_chr2[:100] + new_chr2[110:]
    new_chr2 = "tt" + new_chr2[3:]
    assert doc.sequence() == new_chr2
    expected = fasta_text([(h, new_chr2 if h.startswith("chr2") else b) for h, b in records])
    dst = tmp_path / "edited.fa"
    doc.write_fasta(src, dst)
    assert dst.read_bytes() == expected.encode() and src.read_bytes() == text.encode(), "to another file: the source is untouched"
    Fasta(src)                                                          # make the index first, so there is an old one to replace
    doc.write_fasta(src, src)                                           # in place, as File > Save does
    assert src.read_bytes() == expected.encode()
    fa = Fasta(src)
    assert fa.fetch("chr2", 0, 10_000) == new_chr2 and fa.fetch("chr1", 0, 10_000) == RECORDS[0][1]
    assert fa.fetch("chr3", 0, 10_000) == RECORDS[2][1]
    assert not list(tmp_path.glob("*.tmp"))

    # --- the other records are untouched with CRLF, and the edited one is written with CRLF too
    text = fasta_text(RECORDS[:3], eol="\r\n")
    src = write(tmp_path / "crlf.fa", text)
    doc = Document.from_fasta(src, "chr2")
    doc.insert(0, "AAAA")
    doc.write_fasta(src, src)
    out, raw = src.read_bytes(), text.encode()
    before, after = raw[:raw.index(b">chr2")], raw[raw.index(b">chr3"):]
    assert out.startswith(before + b">chr2") and out.endswith(after), "chr1 and chr3 are copied byte for byte"
    assert Fasta(src).fetch("chr2", 0, 999) == "AAAA" + RECORDS[1][1]
    assert {r.id: str(r.seq) for r in SeqIO.parse(src, "fasta")} == {
        "chr1": RECORDS[0][1], "chr2": "AAAA" + RECORDS[1][1], "chr3": RECORDS[2][1]}
    path = tmp_path / "crlf2.fa"
    path.write_bytes(FA.replace("\n", "\r\n").encode())
    out = tmp_path / "out.fa"
    Document.new_sequence("chr2", "G" * 70, False).write_fasta(str(path), str(out))
    data = out.read_bytes()
    assert b"\n" not in data.replace(b"\r\n", b""), "every line ends with CRLF"
    assert data.startswith(b">chr1 first\r\nACGTACGTAC\r\nGTAC\r\n>chr2\r\n" + b"G" * 60 + b"\r\n" + b"G" * 10 + b"\r\n")

    # --- a byte order mark on the first header is kept when that record is replaced
    path = tmp_path / "bom.fa"
    path.write_bytes(b"\xef\xbb\xbf" + FA.encode())
    Document.new_sequence("chr1", "GGGG", False).write_fasta(str(path), str(out))
    assert out.read_bytes() == b"\xef\xbb\xbf>chr1 first\nGGGG\n>chr2\nTTTTTTTTTT\nTT\n"
