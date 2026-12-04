"""Files that must not be damaged, and files that must be refused.

Two halves of the same promise. A save that fails part way (a bad primer site, a missing folder, a name a folder already
has) must leave the user's file exactly as it was, with nothing half-written beside it and the document still marked
unsaved, so the next save still has something to write. And a file we cannot read -- truncated, corrupt, foreign, or
holding several records -- must be an error with a message, never a crash and never a document holding half the data.

The autosave copy belongs here too: it is the one thing that writes without the user asking, so it must go to the data
folder and never touch the original.
"""

import os
import random
import threading
import time
from pathlib import Path
from types import SimpleNamespace
import pytest

ROOT = Path(__file__).resolve().parents[2]

from dnatelier_core import Document
import autosave
import fileio
from autosave import autosave_path
from editor import Editor
from sample_files import DNA_FILE as PLASMID_DNA

DEMOS = sorted((ROOT / "demo").glob("demo_*.gb"))   # the made-up demo files


def rich_document():
    rng = random.Random(3)
    doc = Document.new_sequence("rich", "".join(rng.choice("ACGT") for _ in range(400)), True)
    doc.add_features([("CDS", "join(10..20,30..40)", [("label", "joined")]),
                      ("misc_feature", "<100..>120", [("label", "fuzzy")])])
    return doc


# ---- saving never damages a file --------------------------------------------------------------------------------------------

def test_01_01_saving_never_damages_the_original(tmp_path):
    """A failed GenBank save (bad primer site, missing folder, a folder in the way) leaves the original file, the document's
    modified flag and no temporary file behind, and the real save afterwards works; a failed FASTA write leaves the source alone;
    a failed save in the editor keeps the path and the flag; the final rename waits for a reader to let go (Windows) but not when
    waiting cannot help; the autosave copy goes in the data folder, never beside the file, and does not count as a save."""
    # --- a failed GenBank save
    out = tmp_path / "keep.gb"
    doc = rich_document()
    doc.save_genbank(out)
    original = out.read_bytes()
    doc.insert(5, "GATTACA")                                            # unsaved edit
    with pytest.raises(OSError):                                        # a primer site that does not fit: refused before writing
        doc.save_genbank(out, [("primer_bind", "1..99999", [("label", "bad")])])
    assert out.read_bytes() == original and not list(tmp_path.glob("*.tmp"))
    assert doc.modified, "a failed save does not mark the document saved"
    with pytest.raises(OSError):                                        # a folder that does not exist: nothing created
        doc.save_genbank(tmp_path / "no_such_folder" / "x.gb")
    assert not (tmp_path / "no_such_folder").exists() and doc.modified
    folder = tmp_path / "taken.gb"                                      # a name taken by a folder: the folder is untouched
    folder.mkdir()
    (folder / "inside.txt").write_text("x")
    with pytest.raises(OSError):
        doc.save_genbank(folder)
    assert folder.is_dir() and (folder / "inside.txt").read_text() == "x" and doc.modified
    assert not list(tmp_path.glob("*.tmp")), "no half-finished file is left beside it"
    doc.save_genbank(out)                                               # the real save afterwards works
    assert out.read_bytes() != original and not doc.modified and Document(out).sequence() == doc.sequence()

    # --- a failed FASTA write leaves the source alone
    text = ">chr1 first\nACGTACGTAC\nGTAC\n>chr2\nTTTTTTTTTT\nTT\n"
    src = tmp_path / "g.fa"
    src.write_text(text)
    with pytest.raises(OSError, match="no sequence named"):
        Document.new_sequence("not_in_the_file", "ACGT", False).write_fasta(src, src)
    assert src.read_text() == text and not list(tmp_path.glob("*.tmp"))
    ok = Document.from_fasta(src, "chr1")
    with pytest.raises(OSError):
        ok.write_fasta(src, tmp_path / "no_such_folder" / "x.fa")
    blocked = tmp_path / "blocked.fa"
    blocked.mkdir()
    with pytest.raises(OSError):
        ok.write_fasta(src, blocked)
    assert src.read_text() == text and not list(tmp_path.glob("*.tmp"))

    # --- a failed save in the editor keeps the path and the modified flag
    ed = Editor(Document.new_sequence("ed", "ACGT" * 10, False), tmp_path / "ed.gb")
    ed.set_cursor(0)
    assert ed.paste("GATTACA") and ed.doc.modified
    with pytest.raises(OSError):
        ed.save(tmp_path / "no_such_folder" / "ed.gb")
    assert ed.path == tmp_path / "ed.gb" and ed.doc.modified
    ed.save(tmp_path / "ed.gb")
    assert not ed.doc.modified and Document(tmp_path / "ed.gb").sequence() == "GATTACA" + "ACGT" * 10

    # --- the rename over a file another reader holds waits for it (Windows refuses it at once)
    target, tmp = tmp_path / "a.gb", tmp_path / "a.gb.tmp"
    target.write_text("old")
    tmp.write_text("new")
    reader = open(target, "rb")   # on Windows this blocks the rename (opened without delete sharing)
    threading.Timer(0.5, reader.close).start()
    start = time.time()
    fileio.replace(tmp, target)
    assert target.read_text() == "new" and not tmp.exists()
    assert os.name != "nt" or time.time() - start >= 0.4, "it did wait on Windows"
    # ... but a folder in the way is an error at once, not after 5 s
    tmp.write_text("new")
    start = time.time()
    with pytest.raises(OSError):
        fileio.replace(tmp, folder)
    assert time.time() - start < 2

    # --- the autosave copy: in the data folder (one per FASTA sequence, one per full path), never the original, not a save
    plasmid, other = tmp_path / "plasmid.dna", tmp_path / "sub" / "plasmid.dna"
    other.parent.mkdir()
    one, two = autosave_path(plasmid), autosave_path(other)
    assert one.parent == autosave.folder() and one.name.startswith("plasmid.dna-") and one.name.endswith(".autosave.gb")
    assert one != two, "the same file name in another folder has a copy of its own"
    assert autosave_path(tmp_path / "genome.fa", "chr2").name.startswith("genome.fa.chr2-")
    # a record's name is any text: a slash is not taken for a folder, and two names that differ only there keep a copy each
    slash, plain = autosave_path(tmp_path / "reads.fa", "read1/1"), autosave_path(tmp_path / "reads.fa", "read1_1")
    assert slash.parent == autosave.folder() and slash.name.startswith("reads.fa.read1_1-") and slash != plain
    assert not list(tmp_path.glob("*.autosave.gb")), "nothing is written beside the user's files"
    saved = out.read_bytes()
    doc.insert(0, "CCC")
    doc.write_genbank(str(autosave_path(out)))                          # what autosave writes
    assert out.read_bytes() == saved and doc.modified, "the user's file is only written by Save"
    assert Document(autosave_path(out)).sequence() == doc.sequence()

    # --- the start-up sweep: only a copy that is old AND whose file is gone
    plasmid.write_bytes(b"a file that exists")
    gone = tmp_path / "gone.gb"
    copies = {}
    for name, source in (("gone", gone), ("here", plasmid)):
        copies[name] = autosave_path(source)
        copies[name].write_bytes(b"x")
        autosave.remember_source(copies[name], source)
    for c in copies.values():
        os.utime(c, (1, 1))                                             # 1970
    fresh = autosave_path(tmp_path / "fresh_gone.gb")
    fresh.write_bytes(b"x")
    autosave.remember_source(fresh, tmp_path / "fresh_gone.gb")         # its file is gone but it is new
    autosave.sweep()
    assert not copies["gone"].exists() and not copies["gone"].with_suffix(".src").exists()
    assert copies["here"].exists() and fresh.exists(), "a copy of a file that is still there, or a recent one, is kept"
    autosave.drop_all(plasmid)
    assert not copies["here"].exists()


# ---- corrupt and truncated files -------------------------------------------------------------------------------------------

def test_01_02_corrupt_and_truncated_files_are_a_clear_error(tmp_path):
    """A truncated .dna or GenBank file is an OSError with a message or the whole record, never a crash or a silent partial
    document; corrupt and foreign files (a damaged .dna too) are refused with a message; a GenBank file of two records is refused
    as one document instead of silently dropping one, saying what to do."""
    assert DEMOS, "demo/demo_*.gb is missing"
    # --- truncated at every point near the end and across the file
    for label, source in (("dna", PLASMID_DNA), ("genbank", DEMOS[0])):
        data = source.read_bytes()
        full = Document(source)
        path = tmp_path / ("cut" + source.suffix)
        errors = 0
        for cut in sorted({*range(1, 40), *range(40, len(data), max(1, len(data) // 120))}):
            path.write_bytes(data[:len(data) - cut])
            try:
                doc = Document(path)
            except OSError as e:                                            # the only kind of failure: a normal Python error
                errors += 1
                assert str(e), "with a message"
            else:                                                           # opened: then it must be the whole record
                assert doc.sequence() == full.sequence() and len(doc.features()) == len(full.features()), (label, cut)
        assert errors > 100, label

    # --- corrupt and foreign files
    cases = {
        "empty.gb": b"",
        "empty.dna": b"\x09",
        "text.gb": b"hello world\nthis is not a sequence file\n",
        "binary.gb": bytes(range(256)) * 4,
        "locus_only.gb": b"LOCUS       x                 10 bp    DNA     linear UNK 01-JAN-1970\n",
        "fasta_as.gb": b">a\nACGT\n",
        "bad_packet.dna": b"\x09\x00\x00\x00\x10" + b"\xff" * 5,
    }
    for name, content in cases.items():
        path = tmp_path / name
        path.write_bytes(content)
        with pytest.raises(OSError) as err:
            Document(path)
        assert str(err.value).strip(), name
    with pytest.raises(FileNotFoundError):
        Document(tmp_path / "missing.gb")
    data = bytearray(PLASMID_DNA.read_bytes())
    for i in range(100, len(data), 53):
        data[i] = 0xFF
    bad = tmp_path / "scrambled.dna"
    bad.write_bytes(bytes(data))
    with pytest.raises(OSError):
        Document(bad)

    # --- two GenBank records in one file are not one document
    one = DEMOS[0].read_text()
    path = tmp_path / "two.gb"
    path.write_text(one + one)
    with pytest.raises(OSError, match="2 GenBank records") as err:
        Document(path)
    assert "reference genome" in str(err.value), "the message says what such a file can be used for"


GENBANK_1252 = """LOCUS       TEST                      10 bp    DNA     linear   UNA 01-JAN-2026
DEFINITION  {}
FEATURES             Location/Qualifiers
ORIGIN
        1 acgtacgtac
//
"""

EMBL_1252 = """ID   TEST; SV 1; linear; DNA; STD; UNC; 10 BP.
DE   {}
SQ   Sequence 10 BP;
     acgtacgta c                                                           10
//
"""


@pytest.mark.parametrize("fmt, ext", [(GENBANK_1252, ".gb"), (EMBL_1252, ".embl")])
def test_01_48_a_file_that_is_not_utf_8_is_read_and_the_user_is_told(tmp_path, fmt, ext):
    """A file written by a Windows program holds bytes that are not UTF-8 (a right single quote is one byte, 0x92). Such a file
    used to be refused whole, or -- for EMBL -- read with the byte quietly replaced. It is now decoded (UTF-8, then Windows-1252,
    then Latin-1, the first that works) and a note tells the user, because the next save writes the file as UTF-8.

    The last case is a byte Windows-1252 itself does not define (0x81): the decode must still not fail, or one odd byte would
    again cost the user the whole file."""
    path = tmp_path / ("quote" + ext)
    path.write_bytes(fmt.format("it’s mine").encode("cp1252"))
    doc = Document(str(path))
    assert "it’s mine" in doc.definition, "the right single quote is the character, not the byte"
    assert any("1252" in n for n in doc.notes), doc.notes

    utf8 = tmp_path / ("utf8" + ext)
    utf8.write_bytes(fmt.format("it’s mine").encode("utf-8"))
    doc = Document(str(utf8))
    assert "it’s mine" in doc.definition
    assert not any("1252" in n for n in doc.notes), "a UTF-8 file is read as it always was, with nothing to tell"

    undefined = tmp_path / ("odd" + ext)
    undefined.write_bytes(fmt.format("one odd X byte").replace("X", "\u0081").encode("latin-1"))
    assert "\u0081" in Document(str(undefined)).definition, "a byte Windows-1252 has no character for still reads"


def test_01_52_every_text_file_the_user_gives_is_decoded_the_same_way(tmp_path):
    """The files a user brings -- a BED of regions, a primer list from Excel, an aligned FASTA -- are text, and each reader had
    its own idea of a byte that is not UTF-8: most replaced it with U+FFFD, losing the character, and where the reader writes
    the text out again (a multi-record file split into one file per record) the loss went into a file. They now all go through
    the core's one chain, `fileio.read_text`.

    Names matter most, because two readers must agree on them: a FASTA record is found in its file by the name the core's index
    gives it, so a name read one way in the core and another way in Python means the record cannot be found at all."""
    from dnatelier_core import Fasta
    import msa
    import multigb
    import primer_db
    import reference
    from sample_files import PLASMID
    from track_layout import read_regions_bed

    acute = "modifi\u00e9"   # one byte (0xE9) in a file from a Windows program, two in UTF-8

    def written(name, text):
        path = tmp_path / name
        path.write_bytes(text.encode("cp1252"))
        return path

    # --- the helper itself: the chain, and a byte order mark dropped (what `utf-8-sig` did)
    for raw, want in [("caf\u00e9".encode("cp1252"), "caf\u00e9"),      # Windows-1252
                      ("caf\u00e9".encode("utf-8"), "caf\u00e9"),       # UTF-8, the usual case
                      (b"\xef\xbb\xbfcaf\xc3\xa9", "caf\u00e9"),      # UTF-8 with a byte order mark
                      (b"\x81", "\u0081")]:                           # a byte Windows-1252 does not define
        p = tmp_path / "t.txt"
        p.write_bytes(raw)
        assert fileio.read_text(p) == want, raw

    # --- a FASTA whose record name has an accent: the core's index and the Python side must give the SAME name, or the
    # record cannot be found in its file to be reordered or replaced.
    fa = written("win.fa", f">{acute}\nACGT\n>second\nGGGG\n")
    assert [n for n, _ in Fasta(str(fa)).sequences()] == [acute, "second"]
    assert [n for n, *_ in multigb.record_spans(fa)[1]] == [acute, "second"], "the span scanner agrees with the index"
    multigb.rewrite_records(fa, ["second", acute])
    assert [n for n, _ in Fasta(str(fa)).sequences()] == ["second", acute]

    # --- a multi-record GenBank file split into one file per record: each record was read with replacement and written out
    # again as UTF-8, which put the loss into a file.
    one = PLASMID.read_bytes().replace(b"FEATURES ", "COMMENT     caf\u00e9\n".encode("cp1252") + b"FEATURES ", 1)
    gb = tmp_path / "two.gb"
    gb.write_bytes(one + one.replace(Document(str(PLASMID)).name.encode(), b"copy", 1))
    parts = [part.read_bytes() for part in reference.split_genbank(gb, tmp_path)]   # (each is deleted after it is yielded)
    assert len(parts) == 2 and b"caf\xe9" in parts[0], "the record keeps its bytes"

    # --- a primer list saved by Excel, a BED of regions, an aligned FASTA
    tsv = written("primers.tsv", f"name\tsequence\n{acute}\tACGTACGTACGTACGTAC\n")
    assert [r["name"] for r in primer_db.PrimerDB(tsv).rows] == [acute]
    regions, unread = read_regions_bed(fileio.read_text(written("r.bed", f"chr1\t0\t4\t{acute}\n")), 10)
    assert [r.name for r in regions] == [acute] and not unread
    assert msa.read_aligned(fileio.read_text(written("a.fa", f">{acute}\nAC-T\n>b\nACGT\n"))).names == [acute, "b"]


def test_01_53_a_file_in_a_format_we_cannot_write_is_saved_through_save_as(tmp_path):
    """The program reads EMBL and SnapGene `.dna` files and writes neither: a document is always written as GenBank. `.dna` was
    sent to Save As for that reason; EMBL was not, so Save wrote GenBank text into the user's `.embl` file, which then held a
    record no EMBL reader can read, under a name that promises one.

    `save` is called here without a window, on a stand-in holding only what it looks at, so the branch it takes is the one the
    real window takes."""
    import main

    class Stub:
        """What `MainWindow.save` touches, and which of its four ways out it took."""

        def __init__(self, name, **editor):
            self.editor = SimpleNamespace(**{"path": Path(name), "untitled": False, "fasta_record": None,
                                             "multi_genbank": False, "features": [], **editor})
            self.took = None

        def _way(self, name):
            self.took = name
            return True

        save_as = lambda self: self._way("save_as")
        _write_record = lambda self: self._way("record")
        _write_fasta = lambda self: self._way("fasta")
        _write = lambda self, path: self._way("write")

    def took(name, **editor):
        s = Stub(name, **editor)
        main.MainWindow.save(s)
        return s.took

    assert took("p.embl") == "save_as", "there is no EMBL writer: saving must not put GenBank in a .embl file"
    assert took("p.EMBL") == "save_as" and took("p.DNA") == "save_as", "whatever the case of the name"
    assert took("p.dna") == "save_as" and took("p.gb", untitled=True) == "save_as"
    assert took("p.gb") == "write" and took("p.gbk") == "write"
    assert took("g.fa", fasta_record="chr1") == "fasta"
    assert took("two.gb", fasta_record="rec", multi_genbank=True) == "record"
    assert took("two.embl", fasta_record="ONE", multi_genbank=True) == "save_as", \
        "a record of a multi-record EMBL file is read, never written back into it"

    # why: the one writer we have writes GenBank, whatever the name of the file it is given
    embl = tmp_path / "p.embl"
    embl.write_bytes(EMBL_1252.format("a test").encode("utf-8"))
    Document(str(embl)).write_genbank(str(embl), None)
    assert embl.read_text(encoding="utf-8").startswith("LOCUS"), "which is what Save As is for"


def _document(path):
    doc = Document(str(path))
    return doc.name, doc.definition, doc.sequence(), doc.circular


def _fasta(path):
    from dnatelier_core import Fasta
    found = Fasta(str(path)).sequences()
    return found, [Document.from_fasta(str(path), name).sequence() for name, _ in found]


def _track(path):
    from dnatelier_core import Track
    track = Track(str(path))
    return [(seq, track.query(seq, 0, 10_000, 100)[0]) for seq, _ in track.sequences()], track.notes


def _signal(path):
    from dnatelier_core import Signal
    signal = Signal(str(path))
    return [(seq, length, signal.stats(seq, 0, length)) for seq, length in signal.sequences()], signal.notes


def _alignment(path):
    import msa
    aligned = msa.read_aligned(fileio.read_text(path))
    return aligned.names, aligned.rows


def _primers(path):
    from primer_panel import parse_primer_list
    return parse_primer_list(fileio.read_text(path))


def _records(path):
    import multigb
    names = [name for name, *_ in multigb.records(path)]
    read = [(doc.name, doc.definition, doc.sequence()) for doc in (multigb.read_record(path, name) for name in names)]
    return multigb.is_multi_genbank(path), names, read, [name for name, *_ in multigb.record_spans(path)[1]]


def _hub(path):
    import track_hub
    return track_hub.stanzas(track_hub.read_text(path))


def _protein(path):
    import ncbi
    return ncbi.protein_of(path)


def _parts(path):
    import parts_library
    return parts_library._meta_and_rows(path)


# Every text format the program reads, as the smallest file that says something: (file name, its text, how it is read, what an
# empty file gives). Each text holds `é`, the character a Windows program writes as one byte. A new format is a new row.
TEXT_READERS = [
    ("genbank.gb", GENBANK_1252.format("modifié"), _document, OSError),
    ("embl.embl", EMBL_1252.format("modifié"), _document, OSError),
    ("fasta.fa", ">modifié a plasmid\nACGTRYKMN-\nacgt\n>second\nGGGG\n", _fasta, ([], [])),   # (the window says "no sequence in this FASTA file")
    ("track.bed", "chr1\t0\t10\tmodifié\t0\t-\nchr1\t20\t30\tplain\n", _track, OSError),
    ("track.gff3", "##gff-version 3\nchr1\tsrc\tgene\t10\t100\t.\t+\t.\tID=g1;Name=modifié\nchr2\tsrc\tgene\t5\t60\t.\t-\t.\tID=g2\n", _track, OSError),
    ("track.gtf", 'chr1\tsrc\tgene\t10\t100\t.\t+\t.\tgene_id "g1"; gene_name "modifié"\nchr1\tsrc\tgene\t200\t300\t.\t-\t.\tgene_id "g2"\n', _track, OSError),
    ("track.vcf", "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\nchr1\t100\tmodifié\tA\tG\t50\nchr1\t200\t.\tACGT\tA\t.\n", _track, OSError),
    ("signal.bedgraph", "# modifié\nchr1\t0\t10\t1.5\nchr1\t10\t20\t2\n", _signal, OSError),
    ("signal.wig", "# modifié\nfixedStep chrom=chr1 start=1 step=10 span=10\n1.5\n2\n", _signal, OSError),
    ("aligned.fasta", ">modifié\nAC-T\n>second\nACGT\n", _alignment, ValueError),
    ("primers.tsv", "name\tsequence\nmodifié\tACGTACGTACGTACGTAC\nsecond\tGGGGCCCCGGGGCCCCAA\n", _primers, []),
    ("records.gb", GENBANK_1252.format("modifié") + GENBANK_1252.format("modifié aussi").replace("TEST", "COPY"), _records, (False, [], [], [])),
    ("hub.txt", "hub demo\nshortLabel modifié\ngenomesFile genomes.txt\n\ngenome g1\ntrackDb g1/trackDb.txt\n", _hub, []),
    ("protein.faa", ">modifié a protein\nMKT\nAAA\n>second\nMM\n", _protein, IndexError),   # (the two callers catch it and say so)
    ("parts.tsv", "#title: modifié\nname\tsequence\ttype\nmodifié\tACGTACGTAC\tpromoter\n", _parts, ({}, [])),
]
COMPRESSED = ("track.bed", "track.gff3", "track.gtf", "track.vcf")   # read through a `.gz` too


@pytest.mark.parametrize("name, text, read, empty", TEXT_READERS, ids=[row[0] for row in TEXT_READERS])
def test_01_54_every_text_format_reads_the_same_whatever_was_done_to_the_file(tmp_path, name, text, read, empty):
    """The same file comes back from a Windows editor with CRLF line endings, a byte order mark, its accents as single bytes or
    its last line ending gone, and from a compressor as `.gz`. None of that is content, so every reader must give exactly what
    it gives for the plain UTF-8 file. Each reader used to have its own answer: a byte order mark refused a GenBank or EMBL
    file and became part of a track's first sequence name, an accent refused a bedGraph, and a `.vcf.gz` made by `gzip` rather
    than `bgzip` stopped with "failed to fill whole buffer".

    An empty file is the one variant that is not the same file: it is an error with a message (or, for the two readers the
    window checks itself, nothing), never an empty track opened without a word."""
    import gzip
    from bam_files import bgzf

    def written(label, data, suffix=""):
        folder = tmp_path / label
        folder.mkdir()
        path = folder / (name + suffix)
        path.write_bytes(data)
        return path

    plain = text.encode("utf-8")
    want = read(written("plain", plain))
    variants = {"CRLF": plain.replace(b"\n", b"\r\n"),
                "byte order mark": b"\xef\xbb\xbf" + plain,
                "byte order mark and CRLF": b"\xef\xbb\xbf" + plain.replace(b"\n", b"\r\n"),
                "Windows-1252": text.encode("cp1252"),
                "no final line ending": plain.rstrip(b"\n")}
    assert all(data != plain for data in variants.values()), "each variant is another file"
    for label, data in variants.items():
        assert read(written(label, data)) == want, label
    if name in COMPRESSED:
        for label, data in (("gzip", gzip.compress(plain)), ("bgzip", bgzf(plain)), ("gzip of a Windows file", gzip.compress(variants["byte order mark and CRLF"]))):
            assert read(written(label, data, ".gz")) == want, label
        # compressed or not is read from the file's first bytes, not from its name
        assert read(written("gzip whose name lost .gz", gzip.compress(plain))) == want
        assert read(written("plain named .gz", plain, ".gz")) == want

    if isinstance(empty, type):
        with pytest.raises(empty):
            read(written("empty", b""))
    else:
        assert read(written("empty", b"")) == empty
