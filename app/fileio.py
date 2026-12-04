"""Reading and writing a file the safe way.

Reading: `read_text` is how every text file the user brings is read (a BED, a primer list from Excel, an aligned FASTA), so
that one byte which is not UTF-8 does not cost them the file or a character of it.

Writing: write a temporary file, then `replace` it over the real one (a crash never leaves half a file).

Every such rename in the app goes through `replace`. On Windows a rename over a file is refused (PermissionError) while another
thread still has that file open, and the app has such readers: the background search for primer sites reads the other records of
a file, a genome search reads the reference. The reader lets go in a moment, so the rename is retried for a few seconds
(core/src/document.rs does the same for the saves it makes)."""
import io
import os
import re
import time
from contextlib import contextmanager
from pathlib import Path

from dnatelier_core import decode_text


def read_text(path):
    """The whole text of a file whose encoding it does not state. Everything this program writes is UTF-8, and so is nearly
    everything it reads, but a file that has been through Excel or a Windows editor holds `é` as a single byte: `decode_text`
    (the core's one chain: UTF-8, then Windows-1252, then Latin-1) reads it rather than replacing the character or refusing the
    file. A byte order mark at the start is dropped, as `utf-8-sig` did.

    Whole: for a file that must be streamed because it can be a genome, read the bytes and decode the piece that is text (a
    record's name), so that the same bytes give the same name here and in the core."""
    return decode_text(Path(path).read_bytes())[0].removeprefix("\ufeff")


def read_rows(path):
    """`read_text` as a file-like of lines, for `csv` and for `readlines`. `newline=""` is what the csv module asks for: without
    it a value quoted across two lines is split, which is why this is one helper and not three copies of the expression."""
    return io.StringIO(read_text(path), newline="")


def replace(tmp, path, tries=50, pause=0.1):
    """os.replace(tmp, path), retried for up to ~5 s when the target is a file that is busy; any other error is raised at once."""
    for _ in range(tries - 1):
        try:
            return os.replace(tmp, path)
        except PermissionError:
            target = Path(path)
            if not target.is_file() or not os.access(target, os.W_OK):   # a folder, or read-only: waiting will not help
                break
            time.sleep(pause)
    return os.replace(tmp, path)


@contextmanager
def replacing(path):
    """The Path of a temporary file beside `path` to write: when the block ends without an error it is `replace`d over `path`. A
    crash never leaves half a file, and a write that fails leaves no temporary file behind (the error is raised)."""
    path = Path(path)
    tmp = path.with_name(path.name + ".saving")
    try:
        yield tmp
        replace(tmp, path)
    finally:
        tmp.unlink(missing_ok=True)


def write_text(path, text):
    """Write `text` (UTF-8, its line endings as given) over `path` through a temporary file (`replacing`)."""
    with replacing(path) as tmp:
        tmp.write_text(text, encoding="utf-8", newline="")


RESERVED = {"con", "prn", "aux", "nul", *(f"com{i}" for i in range(1, 10)), *(f"lpt{i}" for i in range(1, 10))}   # names Windows will not make a file of


def file_stem(name, taken=None, default="sequence"):
    """A file name (no extension) for a record name or a row's id: letters, digits, . _ - (no dot at either end, never a name Windows
    keeps for itself), and not one of `taken` (letter case ignored, as a Windows or macOS disk does); `taken` gets it. What a record
    is written as by Export as GenBank (the map's list) and the `split` command, and a row's file by the batches."""
    taken = set() if taken is None else taken
    base = re.sub(r"[^A-Za-z0-9._-]", "_", name).strip(".") or default
    base = f"_{base}" if base.split(".")[0].lower() in RESERVED else base
    out, n = base, 1
    while out.lower() in taken:
        n += 1
        out = f"{base}_{n}"
    taken.add(out.lower())
    return out
