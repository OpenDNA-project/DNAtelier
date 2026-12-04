"""A GenBank file with several records (a bacterium's two chromosomes, a genome and its plasmids), treated like a multi-FASTA
file: the map lists the records, one is open at a time, and Save puts it back in place among the others.

The Rust document holds one record, so a record is cut out of the file into a temporary one-record file and read from there
(the file is streamed: nothing but the open record is held in memory). Records are told apart by their LOCUS name.
"""
import codecs
import os
import re
import sys
import tempfile
from pathlib import Path

from dnatelier_core import Document, decode_text

import fileio
from reference import BOM, RECORD_START, closed_record, genbank_records, has_several_records, is_fasta_file, record_name_of


GENBANK_EXT = {".gb", ".gbk", ".gbff", ".genbank", ".gen", ".ape", ".embl"}


def is_multi_genbank(path):
    """True for a text GenBank or EMBL file with more than one record line (the file is streamed, and stops at the second)."""
    path = Path(path)
    if path.suffix.lower() not in GENBANK_EXT:
        return False
    try:
        return has_several_records(path)
    except OSError:
        return False


records = genbank_records   # [(name, length, circular)] of the records, in file order


def read_record(path, name):
    """The Document of record `name` of the file. The record is read as bytes, as opening a GenBank file itself does (the core
    hands the raw bytes to its parser): a byte that is not UTF-8 must reach the record unchanged, or it would come back changed
    when the record is saved. Only that record is read, from where `record_spans` finds it."""
    _, spans = record_spans(path)
    span = next(((s, e) for n, s, e in spans if n == name), None)
    if span is None:
        raise OSError(f"{Path(path).name}: no record named {name}")
    with open(path, "rb") as fh:
        fh.seek(span[0])
        record = closed_record(fh.read(span[1] - span[0]))
    handle, tmp = tempfile.mkstemp(suffix=".gb", prefix="dnatelier_record_")
    with os.fdopen(handle, "wb") as out:   # byte for byte, as the write side already does
        out.writelines(record)
    try:
        return Document(tmp)
    finally:
        Path(tmp).unlink(missing_ok=True)


def sibling_editors(editor):
    """[(name, Editor)] for the other records of the open editor's file: each is an ordinary Editor of its record, so every tool
    that works on "the open sequence" can be run on them one after the other (Detect Features, ...). Kept on `editor`
    (reading a chromosome takes a moment); `forget_siblings` drops them when the file changes."""
    from editor import Editor   # here: editor imports this module
    cache = editor.__dict__.setdefault("_siblings", {})
    out = []
    for name, _ in editor.fasta_records:
        if name == editor.fasta_record:
            continue
        if name not in cache:
            other = Editor(read_record(editor.path, name), editor.path)
            other.fasta_record, other.fasta_records, other.multi_genbank = name, editor.fasta_records, True
            cache[name] = other
        out.append((name, cache[name]))
    return out


def forget_siblings(editor):
    editor.__dict__.pop("_siblings", None)


def save_document(path, name, doc, primers=None):
    """Write `doc` (the record `name` of the multi-record file `path`) into the file, the other records unchanged."""
    handle, tmp_name = tempfile.mkstemp(suffix=".gb", prefix="dnatelier_save_")
    os.close(handle)
    tmp = Path(tmp_name)
    try:
        doc.write_genbank(str(tmp), primers)
        write_record(path, name, tmp.read_text(encoding="utf-8"))
        doc.modified = False   # only now: a file that could not be written leaves the record unsaved
    finally:
        tmp.unlink(missing_ok=True)


def save_record_of(editor):
    """Write the Document of `editor` (one record of a multi-record file) back into its file, the others unchanged."""
    save_document(editor.path, editor.fasta_record, editor.doc, editor.file_primer_features())


def record_name(name, taken=()):
    """A record name for a file: no spaces (a LOCUS / FASTA name is one word), not one of `taken` (then "_2", "_3"... is added)."""
    base = re.sub(r"\s+", "_", (name or "").strip()) or "sequence"
    taken = set(taken)
    out, n = base, 1
    while out in taken:
        n += 1
        out = f"{base}_{n}"
    return out


def new_names(names, taken=()):
    """The record names `names` take in a file that has the records `taken`: each made one word (record_name), and one already in the
    file or given to an earlier one gets "_2", "_3"... (Import as New Chromosome's first names, the `merge` command's)."""
    out, taken = [], set(taken)
    for name in names:
        out.append(record_name(name, taken))
        taken.add(out[-1])
    return out


def names_problem(names, taken=()):
    """'' if records called `names` (each one word: record_name) can be added to a file that has the records `taken`, else what is wrong."""
    seen = set()
    for name in names:
        if name in taken:
            return f"The file already has a sequence named {name}: rename it."
        if name in seen:
            return f"Two sequences are named {name}: rename one."
        seen.add(name)
    return ""


def renamed_genbank(doc, name, primers=None):
    """The GenBank text of `doc` (one record) with `name` as its LOCUS name; the document itself is not changed."""
    handle, tmp_name = tempfile.mkstemp(suffix=".gb", prefix="dnatelier_add_")
    os.close(handle)
    tmp = Path(tmp_name)
    try:
        doc.write_genbank(str(tmp), primers)
        text = tmp.read_text(encoding="utf-8")
    finally:
        tmp.unlink(missing_ok=True)
    text, count = re.subn(r"^LOCUS([ \t]+)\S+", lambda m: "LOCUS" + m.group(1) + name, text, count=1, flags=re.M)
    if not count:
        raise OSError(f"{name}: the GenBank text has no LOCUS line")
    return text if text.endswith("\n") else text + "\n"


def _write_appended(path, write_more):
    """Copy `path` to a temporary file, let `write_more(out, eol)` add to its end, then rename it over the original (a crash
    never leaves half a file). `eol` is the file's own line ending ("\\r\\n" for a Windows file), so nothing comes out mixed."""
    def write(src, out, recode):
        first = src.readline()
        eol = b"\r\n" if first.endswith(b"\r\n") else b"\n"
        out.write(recode(first))
        last = _copy(src, out, None, recode) or first
        if last and not last.endswith(b"\n"):
            out.write(eol)   # the old last line had no line ending
        write_more(out, eol)
    _rewrite(path, write)


def append_genbank(path, texts):
    """Add GenBank records (their texts, see `renamed_genbank`) at the end of the GenBank file `path`, which then holds several
    records. The records already in it are copied byte for byte."""
    def more(out, eol):
        for text in texts:
            out.write(text.replace("\r\n", "\n").replace("\n", eol.decode()).encode("utf-8"))
    _write_appended(path, more)


FASTA_WIDTH = 60
_BLOCK = FASTA_WIDTH * 100_000   # bases read from a document at a time (a chromosome is never copied whole into Python)


def append_fasta(path, records):
    """Add sequences [(name, Document)] at the end of the FASTA file `path` (only the bases: FASTA has no features). Its `.fai`
    index is deleted, so it is built again, with the new sequences, the next time the file is read."""
    def more(out, eol):
        for name, doc in records:
            header = f">{name}" + (f" {doc.definition.strip()}" if (doc.definition or "").strip() else "")
            out.write(header.encode("utf-8") + eol)
            for start in range(0, doc.length, _BLOCK):
                bases = doc.sequence(start, min(start + _BLOCK, doc.length))
                for i in range(0, len(bases), FASTA_WIDTH):
                    out.write(bases[i:i + FASTA_WIDTH].encode("ascii", "replace") + eol)
    _write_appended(path, more)
    Path(str(path) + ".fai").unlink(missing_ok=True)


def record_spans(path):
    """(bytes before the first record, [(name, start, end)]) of the records of a GenBank, EMBL or FASTA file, in file order: each
    record runs from its LOCUS / ID / '>' line to the next one (blank lines between records go with the one before). The file is
    scanned in blocks for the start of a line ("\\nLOCUS", "\\nID   ", "\\n>"), not read line by line, so a genome of gigabytes
    is quick."""
    fasta = is_fasta_file(path)
    markers = (b">",) if fasta else RECORD_START
    width = max(len(m) for m in markers)
    start_of_line = re.compile(b"\n(?:" + b"|".join(re.escape(m) for m in markers) + b")")   # one pass, whichever marker it uses
    starts = []
    with open(path, "rb") as fh:
        head = fh.read(width + len(BOM))
        bom = len(BOM) if head.startswith(BOM) else 0
        if head[bom:].startswith(markers):
            starts.append(bom)
        fh.seek(0)
        offset, tail = 0, b""
        while block := fh.read(1 << 22):
            data, base = tail + block, offset - len(tail)
            starts += [base + m.start() + 1 for m in start_of_line.finditer(data)]
            tail = data[-width:]   # a line start cut in two by the block boundary is found next time (no marker fits in it)
            offset += len(block)
        spans = []
        for k, start in enumerate(starts):
            fh.seek(start)
            line = decode_text(fh.readline(65536))[0]
            # "> chr1 x" names chr1, as the FASTA index does. A record whose line carries no name is "recordN" here too, as
            # `genbank_records` and `read_record` call it: the list, the open and the save must agree or the save cannot find it.
            name = (line[1:].split() or [""])[0] if fasta else record_name_of(line, f"record{k + 1}")
            spans.append((name, start, starts[k + 1] if k + 1 < len(starts) else offset))
    return (starts[0] if starts else offset), spans


def rewrite_records(path, names):
    """Write the file with its records in the order of `names` (record names it has; a record left out is removed). Each record
    is copied byte for byte, through a temporary file renamed over the original; a FASTA file's `.fai` is deleted (rebuilt the
    next time the file is read)."""
    path = Path(path)
    prefix, spans = record_spans(path)
    where = {n: (s, e) for n, s, e in spans}
    if len(where) != len(spans):
        raise OSError(f"{path.name}: two records have the same name")
    if not names:
        raise OSError(f"{path.name}: a file keeps at least one sequence")
    if len(set(names)) != len(names) or any(n not in where for n in names):
        raise OSError(f"{path.name}: the records do not match the file (was it changed by another program?)")
    def write(src, out, recode):
        eol = b"\r\n" if src.readline().endswith(b"\r\n") else b"\n"
        src.seek(0)
        _copy(src, out, prefix, recode)
        for name in names:
            start, end = where[name]
            src.seek(start)
            if not _copy(src, out, end - start, recode).endswith(b"\n"):
                out.write(eol)   # the old last record had no line ending: it may not be last any more
    _rewrite(path, write)
    if is_fasta_file(path):
        Path(str(path) + ".fai").unlink(missing_ok=True)


def _rewrite(path, write):
    """Write the file `path` again: `write(src, out, recode)` copies what it keeps of the open file `src` to `out`, passing every
    block it copies through `recode`, into a temporary file that is renamed over the original at the end, once. A crash or a
    save that fails changes nothing.

    The blocks are copied byte for byte, which is right for a UTF-8 file and wrong for one that is not (a file from a Windows
    program): what the save adds is UTF-8, and the file would then hold two encodings, which no reader can get right. So
    `recode` checks, as the blocks go by, that what is written is UTF-8; at the first byte that is not, the copy starts again
    with a `recode` that writes each block from Windows-1252 as UTF-8, and once more from Latin-1 at a byte Windows-1252 does
    not define: the core's `decode_text` chain, decided on the whole file as the core decides it on a whole text (Python's
    cp1252 refuses the same 5 bytes the core's table leaves undefined: test_01_49). Both are one byte per character, so a
    block never cuts one in two, and the file is never held in memory."""
    check = codecs.getincrementaldecoder("utf-8")()

    def checked(block):
        check.decode(block)   # UnicodeDecodeError: not UTF-8
        return block

    with fileio.replacing(path) as tmp:
        def run(recode):
            with open(path, "rb") as src, open(tmp, "wb") as out:
                write(src, out, recode)
        try:
            run(checked)
            check.decode(b"", True)   # a multi-byte character cut off at the end of the file
        except UnicodeDecodeError:
            try:
                run(lambda block: block.decode("cp1252").encode("utf-8"))
            except UnicodeDecodeError:
                run(lambda block: block.decode("latin-1").encode("utf-8"))


def _copy(src, out, n, recode):
    """Copy the next `n` bytes of `src` (None: all that is left) to `out` through `recode` (see `_rewrite`), in blocks (the file
    can be hundreds of Mb); returns the last block read."""
    last = b""
    n = sys.maxsize if n is None else n
    while n > 0 and (block := src.read(min(n, 1 << 22))):
        out.write(recode(block))
        n -= len(block)
        last = block
    return last


def write_record(path, name, text):
    """Replace record `name` of the file by `text` (one GenBank record, written with the file's own line endings); the others are
    copied byte for byte, or written as UTF-8 when the file was not (`_rewrite`). Written to a temporary file first and renamed
    over the original, so a crash never leaves half a file."""
    path = Path(path)
    _, spans = record_spans(path)
    span = next(((s, e) for n, s, e in spans if n == name), None)
    if span is None:
        raise OSError(f"{path.name}: no record named {name}")

    def write(src, out, recode):
        eol = "\r\n" if src.readline().endswith(b"\r\n") else "\n"
        src.seek(0)
        _copy(src, out, span[0], recode)
        out.write((text if text.endswith("\n") else text + "\n").replace("\r\n", "\n").replace("\n", eol).encode("utf-8"))
        src.seek(span[1])
        _copy(src, out, None, recode)
    _rewrite(path, write)


def distinct_name(name, stem, taken):
    """`name`, or "name (stem)" when `taken` has it (a name two files share, told apart by the file `stem`; a name the file itself
    repeats gets a number too: "name (stem) 2"...). `taken` gets the answer."""
    out, n = name, 0
    while out in taken:
        n += 1
        out = f"{name} ({stem})" + (f" {n}" if n > 1 else "")
    taken.add(out)
    return out


def append_records(path, records, fasta, primers=None):
    """Add [(name, Document)] at the end of the file `path`: FASTA (only the bases) or GenBank (record k with the primer_bind features
    `primers[k]`, see editor.file_primer_features). Import as New Chromosome and the `merge` command write the same records."""
    if fasta:
        append_fasta(path, records)
    else:
        append_genbank(path, [renamed_genbank(doc, name, p) for (name, doc), p in zip(records, primers or [None] * len(records))])
