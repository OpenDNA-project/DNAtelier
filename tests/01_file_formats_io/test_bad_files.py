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
import tempfile
import threading
import time
from pathlib import Path
import pytest

os.environ.setdefault("DNATELIER_DATA_DIR", tempfile.mkdtemp(prefix="dnatelier_test_"))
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
    assert autosave.old_path(tmp_path / "reads.fa", "read1/1").parent == tmp_path
    assert not list(tmp_path.glob("*.autosave.gb")), "nothing is written beside the user's files"
    saved = out.read_bytes()
    doc.insert(0, "CCC")
    doc.write_genbank(str(autosave_path(out)))                          # what autosave writes
    assert out.read_bytes() == saved and doc.modified, "the user's file is only written by Save"
    assert Document(autosave_path(out)).sequence() == doc.sequence()

    # --- a copy an earlier version wrote beside the file moves into the data folder; the newer of two is kept
    beside = autosave.old_path(plasmid)
    beside.write_bytes(b"old copy")
    autosave.adopt_old(plasmid)
    assert not beside.exists() and one.read_bytes() == b"old copy" and one.with_suffix(".src").read_text() == str(plasmid)
    beside.write_bytes(b"older than the one in the data folder")
    os.utime(beside, (1, 1))
    autosave.adopt_old(plasmid)
    assert not beside.exists() and one.read_bytes() == b"old copy"
    # --- the start-up sweep: only a copy that is old AND whose file is gone
    autosave.drop(one)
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
