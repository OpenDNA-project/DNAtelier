"""Files of several records (a GenBank file of several LOCUS records, a multi-FASTA): one record is read and saved back among the
others unchanged; records are added, reordered and removed with every other record copied byte for byte."""

import re
from types import SimpleNamespace
from tempfile import TemporaryDirectory

import pytest


from dnatelier_core import Document, Fasta
import add_record
import fileio
import multigb
from editor import Editor, reverse_complement
from main import other_records_note
from track_check import match_contig, pick_contig
from reference import split_genbank
from sample_files import DNA_FILE, PLASMID, PLASMID2, VIBRIO


EMBL_RECORD = """ID   {name}; SV 1; linear; DNA; STD; UNC; 10 BP.
DE   a record whose first line starts with ID, not LOCUS
SQ   Sequence 10 BP;
     {bases}                                                                 10
//
"""


def three_records(folder):
    """A GenBank file of three records: the two demo plasmids and a copy of the first named "copy"."""
    first = PLASMID.read_text(encoding="utf-8").rstrip("\n") + "\n"
    copy = first.replace(Document(str(PLASMID)).name, "copy", 1)
    path = folder / "three.gb"
    path.write_bytes((first + PLASMID2.read_text(encoding="utf-8").rstrip("\n") + "\n" + copy).encode("utf-8"))   # "\n" endings
    return path


def chunks(path):
    """{name: the bytes of the record} of a GenBank file."""
    data = path.read_bytes()
    _, spans = multigb.record_spans(path)
    return {n: data[s:e] for n, s, e in spans}


def names(path):
    return [n for n, *_ in multigb.records(path)]


def test_01_13_one_record_is_read_and_saved_in_place(tmp_path, monkeypatch):
    """A GenBank file of several records is recognised and listed in file order; a record reads as its own document; saving one
    record (with an edit) changes only that record; a save whose final rename fails leaves the file exactly as it was; a track's
    contig name matches ignoring chr and case; saving one record of a FASTA as GenBank says the others stay behind; the real
    two-chromosome Vibrio file lists both."""
    path = three_records(tmp_path)
    a, b, c = names(path)
    # --- recognised and listed
    assert multigb.is_multi_genbank(path) and not multigb.is_multi_genbank(PLASMID)
    assert [(n, length) for n, length, _ in multigb.records(path)] == [
        (a, Document(str(PLASMID)).length), (b, Document(str(PLASMID2)).length), ("copy", Document(str(PLASMID)).length)]
    assert multigb.read_record(path, b).sequence() == Document(str(PLASMID2)).sequence()
    with pytest.raises(OSError, match="no record named"):
        multigb.read_record(path, "nope")

    # --- saving one record changes only that one
    before = chunks(path)
    doc = multigb.read_record(path, a)
    seq = doc.sequence()
    doc.insert(10, "ACGTACGT")
    multigb.save_document(path, a, doc)
    assert multigb.read_record(path, a).sequence() == seq[:10] + "ACGTACGT" + seq[10:]
    after = chunks(path)
    assert after[b] == before[b] and after[c] == before[c], "the other records are untouched"
    assert names(path) == [a, b, c] and not list(tmp_path.glob("*.saving"))

    # --- a save that cannot replace the file leaves it as it was
    saved = path.read_bytes()

    def locked(tmp, target, *args, **kwargs):
        raise PermissionError(13, "The process cannot access the file because it is being used by another process")
    with monkeypatch.context() as m:
        m.setattr(fileio, "replace", locked)
        doc.insert(0, "TTTT")
        with pytest.raises(PermissionError):
            multigb.save_document(path, a, doc)
    assert doc.modified, "a record that could not be written is still unsaved"
    assert path.read_bytes() == saved and not list(tmp_path.glob("*.saving")), "nothing half written, no stray file"

    # --- a Windows file (CRLF): the records that were not saved keep every byte, the saved one the file's line endings.
    # (A file whose bytes are not UTF-8 is written again whole instead: test_01_49.)
    raw = chunks(path)
    seq_a, seq_b = (multigb.read_record(path, n).sequence() for n in (a, b))
    win = tmp_path / "win.gb"
    win.write_bytes((raw[a] + raw[b] + raw[c]).replace(b"\n", b"\r\n"))
    doc = multigb.read_record(win, a)
    doc.insert(0, "A")
    multigb.save_document(win, a, doc)
    after = chunks(win)
    assert after[b] == raw[b].replace(b"\n", b"\r\n") and after[c] == raw[c].replace(b"\n", b"\r\n")
    assert b"\n" not in after[a].replace(b"\r\n", b"") and multigb.read_record(win, a).sequence().startswith("A" + seq[:10])

    # --- a record runs from its LOCUS line to the next, for the list and for the readers alike: a file whose `//` lines say
    # otherwise (one at the start of a line inside a comment, none between two records) listed records that could not be read
    first, second = raw[a].decode(), raw[b].decode()
    for label, text in (("// in a comment", first.replace("FEATURES ", "COMMENT     see\n// not the end\nFEATURES ", 1) + second),
                        ("no // between", first.rstrip("\n").removesuffix("//") + second),
                        ("no // at the end", first + second.rstrip("\n").removesuffix("//"))):
        odd = tmp_path / "odd.gb"
        odd.write_text(text, encoding="utf-8")
        assert names(odd) == [a, b], label
        assert [multigb.read_record(odd, n).sequence() for n in (a, b)] == [seq_a, seq_b], label
        assert add_record.files_records([odd]) == [(a, seq_a), (b, seq_b)], label

    # --- a record whose LOCUS line carries no name: the list, the opener and the save must call it the same thing, or the
    # save cannot find the record the list offered (they said "record2" and "" respectively)
    noname = tmp_path / "noname.gb"
    noname.write_bytes(raw[a] + b"LOCUS\nORIGIN\n//\n")
    assert names(noname) == [a, "record2"] == [n for n, _, _ in multigb.record_spans(noname)[1]]
    multigb.write_record(noname, "record2", first)   # the save finds it; the record is replaced by a named one
    assert names(noname) == [a, a]

    # --- an EMBL file of several records is listed, read and split like a GenBank one: its records start with ID, not LOCUS,
    # and the readers knew only LOCUS, so File > Open, FILE#NAME, split and Add Records refused the file
    embl = tmp_path / "two.embl"
    embl.write_text("".join(EMBL_RECORD.format(name=n, bases=s) for n, s in (("ONE", "acgtacgtac"), ("TWO", "ttttggggcc"))),
                    encoding="utf-8")
    assert multigb.is_multi_genbank(embl) and names(embl) == ["ONE", "TWO"]
    assert [n for n, _, _ in multigb.record_spans(embl)[1]] == ["ONE", "TWO"]
    assert [multigb.read_record(embl, n).sequence() for n in ("ONE", "TWO")] == ["acgtacgtac", "ttttggggcc"]
    assert [(r.name, r.length) for r in add_record.source_records(embl)] == [("ONE", 10), ("TWO", 10)]
    with TemporaryDirectory() as folder:
        assert [Document(str(p)).sequence() for p in split_genbank(embl, folder)] == ["acgtacgtac", "ttttggggcc"]
    one = tmp_path / "one.embl"
    one.write_text(EMBL_RECORD.format(name="ONE", bases="acgtacgtac"), encoding="utf-8")
    assert not multigb.is_multi_genbank(one), "one record is not a multi-record file"

    # --- contig names of tracks; the note when one record of a FASTA is saved alone
    assert match_contig(["chr1", "chr2"], "chr2") == "chr2"
    assert match_contig(["1", "2"], "chr2") == "2" and match_contig(["Chr1", "Chr2"], "chr1") == "Chr1"
    assert match_contig(["1", "chr1"], "chrX") is None and match_contig(["chr1", "1"], "chr1") == "chr1"
    assert match_contig(["chr7"], "chr1") is None
    # the pick the window, a project's tracks and the command line share: given, else the document's or FASTA record's name, else the only one
    on = lambda name, record=None: SimpleNamespace(doc=SimpleNamespace(name=name), fasta_record=record)
    assert pick_contig(["x", "chr2"], on("p", "chr2")) == "chr2" and pick_contig(["x", "chr2"], on("p", "chr2"), given="x") == "x"
    assert pick_contig(["x"], on("p")) == "x" and pick_contig(["x"], on("p"), only=False) is None and pick_contig(["x", "y"], on("p")) is None
    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\nACGT\n>chr2\nGGCC\n>chr3\nTTAA\n")
    ed = Editor(Document.from_fasta(str(fa), "chr1"), fa)
    ed.fasta_record = "chr1"
    assert other_records_note(ed, 3).startswith(" (only chr1: the other 2 sequences of g.fa")
    assert other_records_note(ed, 1) == ""

    # --- the real two-chromosome file
    assert multigb.is_multi_genbank(VIBRIO)
    assert [(n, length) for n, length, _ in multigb.records(VIBRIO)] == [("NC_002505", 2961149), ("NC_002506", 1072315)]

    # --- the record count reads the file in 4 MB blocks: a second record line cut by a block boundary still counts, and so
    # does a first one behind a byte order mark
    from reference import BOM, has_several_records
    for k in range(7):   # the line break before the second LOCUS 6 bytes before the boundary ... on it
        cut = tmp_path / f"cut{k}.gb"
        cut.write_bytes(b"LOCUS a\n" + b"x" * ((1 << 22) - 8 - 6 + k) + b"\nLOCUS b\n")
        assert has_several_records(cut), k
    assert not has_several_records(PLASMID)
    marked = tmp_path / "marked.gb"
    marked.write_bytes(BOM + b"LOCUS a\n//\nLOCUS b\n//\n")
    assert has_several_records(marked)
    marked.write_bytes(BOM + b"LOCUS a\n//\n")
    assert not has_several_records(marked)


def test_01_14_records_are_added_reordered_and_removed_byte_for_byte(tmp_path, monkeypatch):
    """Records are reordered and removed with each copied byte for byte (GenBank, and FASTA with a byte order mark, CRLF, no final
    line ending and a stale index), and bad orders are refused; a new record gets a free name; a plasmid added to a one-record
    GenBank file keeps the first byte for byte (a .dna source brings its primers as primer_bind features); FASTA sequences are
    added with the file's own line endings, the old last line ended and the index rebuilt; a name repeated in a source
    file is told apart."""
    # --- reorder and remove (GenBank)
    path = three_records(tmp_path)
    before = chunks(path)
    a, b, c = names(path)
    multigb.rewrite_records(path, [c, a, b])
    assert names(path) == [c, a, b] and chunks(path) == before
    multigb.rewrite_records(path, [c, b])
    assert names(path) == [c, b] and chunks(path) == {c: before[c], b: before[b]}
    for bad in ([], [c, c], [c, "nope"]):
        with pytest.raises(OSError):
            multigb.rewrite_records(path, bad)
    assert names(path) == [c, b] and not list(tmp_path.glob("*.saving"))

    # --- reorder and remove (FASTA)
    fa = tmp_path / "g.fa"
    fa.write_bytes(b"\xef\xbb\xbf>chr1 one\r\nACGT\r\nAC\r\n>chr2\r\nGGGG\r\n>chr3\r\nTT")
    Fasta(str(fa))
    multigb.rewrite_records(fa, ["chr3", "chr1", "chr2"])
    assert fa.read_bytes() == b"\xef\xbb\xbf>chr3\r\nTT\r\n>chr1 one\r\nACGT\r\nAC\r\n>chr2\r\nGGGG\r\n"
    assert [n for n, _ in Fasta(str(fa)).sequences()] == ["chr3", "chr1", "chr2"]
    assert Document.from_fasta(str(fa), "chr1").sequence() == "ACGTAC"
    multigb.rewrite_records(fa, ["chr2"])
    assert dict(Fasta(str(fa)).sequences()) == {"chr2": 4}

    # --- free record names
    assert multigb.record_name(" chr 1 ") == "chr_1"
    assert multigb.record_name("", ["sequence"]) == "sequence_2"
    assert multigb.record_name("a", ["a", "a_2"]) == "a_3"

    # --- a GenBank file gets a second record (the same plasmid: "_2"), and a .dna one with its primers
    one = tmp_path / "one.gb"
    one.write_bytes(PLASMID.read_bytes())
    original = one.read_bytes()
    first = Document(str(one)).name
    (src,) = add_record.source_records(PLASMID)
    name = multigb.record_name(src.name, add_record.current_names(Editor(Document(str(one)), one)))
    assert name == f"{first}_2"
    multigb.append_genbank(one, [multigb.renamed_genbank(src.load(), name)])
    assert names(one) == [first, name] and one.read_bytes().startswith(original), "the record already there is unchanged"
    assert multigb.read_record(one, name).sequence() == Document(str(PLASMID)).sequence()
    assert Document(str(PLASMID)).name == first, "renaming the copy leaves the source document alone"
    dna = Document(str(DNA_FILE))
    primers = Editor(dna, DNA_FILE).file_primer_features()   # what the Add Records window writes for a .dna source
    assert len(primers) == len(dna.primers()) == 15, "one site for each of the file's primers"
    multigb.append_genbank(one, [multigb.renamed_genbank(dna, "from_dna", primers)])
    assert names(one) == [first, name, "from_dna"]
    assert any(f.kind == "primer_bind" for f in multigb.read_record(one, "from_dna").features())
    # every record's bases are read in one pass over the file (read_record starts from the top of the file at each one)
    expected = [(n, multigb.read_record(one, n).sequence()) for n in names(one)]
    with monkeypatch.context() as m:
        m.setattr(multigb, "read_record", lambda *a: pytest.fail("a record read on its own: the file is read again from the start"))
        assert add_record.files_records([one]) == expected and [n for n, _, _ in add_record.files_records([one], True)] == names(one)
    # Every primer comes back, in order, with its name, location and sequence (not just one of them), those of the top strand and
    # those of the bottom strand (complement(...), some across the origin): read from the saved record, the bases at each location
    # are the end of the primer itself (its 3' end, read straight on the top strand, or as the reverse complement on the bottom one).
    rec = multigb.read_record(one, "from_dna")
    got = [(f.label, f.location, dict(f.qualifiers).get("note")) for f in rec.features() if f.kind == "primer_bind"]
    assert got == [(q[0][1], loc, q[1][1]) for _, loc, q in primers]
    assert sorted(n for n, _ in dna.primers()) == sorted(n for n, _, _ in got)
    seq, bottom = rec.sequence().upper(), 0
    for name_, loc, note in got:
        under = "".join(seq[int(x) - 1:int(y)] for x, y in re.findall(r"(\d+)\.\.(\d+)", loc))   # (join(a..n,1..b): in the order written)
        primer = note[len("sequence: "):].upper()
        if loc.startswith("complement("):
            bottom += 1
            under = reverse_complement(under)
        assert under and primer.endswith(under), (name_, loc)
    assert 0 < bottom < len(got), "both strands are covered"
    assert [f.strand for f in rec.features() if f.kind == "primer_bind"] == [-1 if loc.startswith("complement(") else 1 for _, loc, _ in got]

    # --- FASTA sequences added: the file's line endings, the old last line ended, the index rebuilt
    target = tmp_path / "genome.fa"
    target.write_bytes(b">chrA first\r\n" + b"ACGT" * 30 + b"\r\n>chrB\r\n" + b"GGCC" * 10)   # no line ending at the end
    Fasta(str(target))   # writes genome.fa.fai, which must not be used afterwards
    source = tmp_path / "more.fasta"
    source.write_text(">p1 plasmid one\n" + "A" * 70 + "\n>p2\n" + "C" * 5 + "\n>chrA\n" + "T" * 8 + "\n")
    assert [(r.name, r.length) for r in add_record.source_records(source)] == [("p1", 70), ("p2", 5), ("chrA", 8)]
    repeated = tmp_path / "dup.fa"   # a name the file repeats three times is told apart (it once looped for ever)
    repeated.write_text(">x\nAC\n>x\nAC\n>x\nAC\n")
    assert [n for n, _ in add_record.files_records([repeated])] == ["x", "x (dup)", "x (dup) 2"]
    taken = [n for n, _ in Fasta(str(target)).sequences()]
    picked = [r for r in add_record.source_records(source) if r.name != "p2"]   # p2 unticked
    added = []
    for r in picked:
        added.append((multigb.record_name(r.name, taken + [n for n, _ in added]), r.load()))
    multigb.append_fasta(target, added)
    assert dict(Fasta(str(target)).sequences()) == {"chrA": 120, "chrB": 40, "p1": 70, "chrA_2": 8}
    data = target.read_bytes()
    assert b"\n" not in data.replace(b"\r\n", b""), "only Windows line endings"
    assert b">p1\r\n" + b"A" * 60 + b"\r\n" + b"A" * 10 + b"\r\n" in data   # 60 bases a line
    assert Document.from_fasta(str(target), "chrB").sequence() == "GGCC" * 10, "the old last line was ended, not joined"


def test_01_49_saving_one_record_of_a_file_that_is_not_utf_8_writes_the_whole_file_as_utf_8(tmp_path, monkeypatch):
    """The records a save does not touch are copied byte for byte, which is right for a UTF-8 file and wrong for one that is not:
    the saved record comes back as UTF-8 and the others stay Windows-1252, leaving a file in two encodings that no reader can
    get right. A file that was not UTF-8 is therefore written whole, once; after that it is UTF-8 and the byte-for-byte copy
    takes over again.

    It is written as UTF-8 by the save itself, in the one copy the save makes: a save that fails leaves the file as it was,
    still in its old encoding (it used to be converted first, by a rename of its own, whatever happened to the save)."""
    from dnatelier_core import decode_text
    one = PLASMID.read_text(encoding="utf-8").rstrip("\n") + "\n"
    two = one.replace(Document(str(PLASMID)).name, "copy", 1)
    path = tmp_path / "two.gb"
    said = lambda text, which: text.replace("FEATURES ", f"DEFINITION  it’s the {which} one\nFEATURES ", 1)
    windows = (said(one, "first") + said(two, "second")).encode("cp1252")
    path.write_bytes(windows)

    name = multigb.records(path)[0][0]

    # --- a save that cannot replace the file changes nothing: not one byte, and no stray file
    def locked(tmp, target, *args, **kwargs):
        raise PermissionError(13, "The process cannot access the file because it is being used by another process")
    with monkeypatch.context() as m:
        m.setattr(fileio, "replace", locked)
        with pytest.raises(PermissionError):
            multigb.save_document(path, name, multigb.read_record(path, name))
    assert path.read_bytes() == windows and not list(tmp_path.glob("*.saving"))

    # --- the save that works writes every record as UTF-8
    doc = multigb.read_record(path, name)
    multigb.save_document(path, name, doc)

    path.read_text(encoding="utf-8")   # raises if any record was left in Windows-1252
    assert [multigb.read_record(path, n).definition for n, *_ in multigb.records(path)] \
        == ["it’s the first one", "it’s the second one"], "both records keep their text"

    before = path.read_bytes()
    multigb.save_document(path, name, multigb.read_record(path, name))
    assert path.read_bytes() == before, "the file is UTF-8 now: saving again changes nothing"

    # --- the other two ways a file is written again: records reordered, a record added
    for change in (lambda: multigb.rewrite_records(path, ["copy", name]),
                   lambda: multigb.append_genbank(path, [multigb.renamed_genbank(Document(str(PLASMID)), "third")])):
        path.write_bytes(windows)
        change()
        text = path.read_text(encoding="utf-8")   # raises if a record was left in Windows-1252
        assert "it’s the first one" in text and "it’s the second one" in text

    # --- a file holding a byte Windows-1252 does not define: the records the save copies are read as Latin-1, their 0x92 too.
    # Their encoding is decided on the whole file, as the core decides it on a whole text, never block by block.
    path.write_bytes(windows.replace(b"the second one", b"the \x81 one"))
    multigb.save_document(path, name, multigb.read_record(path, name))
    text = path.read_text(encoding="utf-8")
    assert "the \u0081 one" in text and "it\u0092s the \u0081 one" in text
    # and Python's cp1252, which the save recodes with, refuses the bytes the core reads as Latin-1 and reads the others as the
    # core does, for every byte there is
    for b in range(128, 256):
        raw = bytes([b])
        try:
            ours = (raw.decode("cp1252"), "Windows-1252")
        except UnicodeDecodeError:
            ours = (raw.decode("latin-1"), "Latin-1")
        assert ours == decode_text(raw), hex(b)
