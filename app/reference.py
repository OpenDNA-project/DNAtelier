"""The reference genome of the off-target checks (Primers, Spacer Finder): every sequence of the file, read one at a time.

A reference is a file holding one sequence (GenBank, .dna) or several (a multi-record FASTA such as a 24-chromosome genome,
or a multi-record GenBank file). `Reference.search` looks for the binding sites of a primer in each record in turn and
names the record in every hit ("chr3:1,200–1,221"), so a copy on the third chromosome is never missed. Nothing here needs Qt:
the search runs on a worker thread, reports progress and can be cancelled.

Memory: a FASTA is read through its .fai index, a record at a time, and a long linear record in windows of WINDOW bases
(that overlap, so a site on a window edge is found exactly once). A multi-record GenBank file is split into temporary
one-record files, again one at a time. Circular or linear: a GenBank / .dna record keeps its own topology, a FASTA record's is
`Fasta.circular` (its header tag, else circular for a one-record file, linear for several); a circular record's last window
is read with the first bases after it, so a site across the origin is found.
"""

import re
import tempfile
import time
from pathlib import Path

from dnatelier_core import Document, Fasta, decode_text


def short_size(bases):
    """'3.1 Gb', '4.6 Mb' or '5,386 bp'."""
    return f"{bases / 1e9:,.1f} Gb" if bases >= 1e9 else f"{bases / 1e6:,.1f} Mb" if bases >= 1e6 else f"{bases:,} bp"

FASTA_EXT = {".fa", ".fasta", ".fna", ".fas", ".ffn", ".frn", ".mfa"}
WINDOW = 32_000_000        # bases of a linear FASTA record searched in one go (memory bound: ~3 copies of this)
MAX_SECONDS = 600          # a search that takes longer stops and says how far it got
MAX_HITS = 200             # sites kept per list (the verdict only needs to know there are some)


BOM = b"\xef\xbb\xbf"   # the byte order mark a Windows editor puts before the first line: not part of it


def byte_lines(path):
    """The lines of a file as bytes (it can be a genome: only a record's own line is ever decoded), the first one without a
    byte order mark, so that the first record starts with LOCUS, ID or > like the others."""
    with open(path, "rb") as fh:
        first = fh.readline()   # (out of the loop: the mark is on this line only, and a genome has millions of the others)
        if first:
            yield first.removeprefix(BOM)
            yield from fh


def is_fasta_file(path):
    path = Path(path)
    if path.suffix.lower() in FASTA_EXT:
        return True
    try:
        with open(path, "rb") as fh:
            return fh.read(64).removeprefix(BOM).lstrip()[:1] == b">"
    except OSError:
        return False


RECORD_START = (b"LOCUS", b"ID   ")   # the first line of a GenBank record, of an EMBL one


_RECORD_LINE = re.compile(b"\n(?:" + b"|".join(re.escape(m) for m in RECORD_START) + b")")


def has_several_records(path):
    """True for a GenBank or EMBL file with more than one record line. The file is scanned in blocks for the start of a line, as
    `multigb.record_spans` does (a genome of gigabytes is quick), and the scan stops at the second."""
    found, tail = 0, b"\n"   # (the file's first line starts a line too)
    with open(path, "rb") as fh:
        block = fh.read(1 << 22).removeprefix(BOM)
        while block:
            data = tail + block
            found += len(_RECORD_LINE.findall(data))
            if found > 1:
                return True
            tail = data[-5:]   # (shorter than a match: a marker cut by the block boundary is found once, next time)
            block = fh.read(1 << 22)
    return False


def closed_record(record):
    """[the bytes of one record up to the blank lines after it (a view of `record`: a chromosome is not copied), its ending]:
    a `//` line is added when it has none (the parser asks for one). Written with `writelines`."""
    end = len(record)
    while end and record[end - 1] in b" \t\r\n":
        end -= 1
    last = record[record.rfind(b"\n", 0, end) + 1:end].lstrip()
    return [memoryview(record)[:end], b"\n" if last.startswith(b"//") else b"\n//\n"]


def record_chunks(path):
    """Each record of a GenBank or EMBL file as `closed_record` gives it, one record at a time. A record runs from its LOCUS (ID) line to
    the next one: the rule `genbank_records` counts by and `multigb.record_spans` cuts by, so that every reader agrees on what
    the records are whatever the file does with its `//` lines (one inside a comment, one missing between two records: cut at
    `//`, such a file listed records that could not be read). A record that does not end with `//` is given one, which the
    parser asks for (`closed_record`)."""
    chunk = None
    for line in byte_lines(path):
        if line.startswith(RECORD_START):
            if chunk:
                yield closed_record(b"".join(chunk))
            chunk = [line]
        elif chunk is not None:
            chunk.append(line)
    if chunk:
        yield closed_record(b"".join(chunk))


def record_words(line):
    """What a record's first line says, after LOCUS or ID: the words of a GenBank LOCUS line, the semicolon-separated fields of
    an EMBL ID line (`ID   X1; SV 1; circular; genomic DNA; STD; PRO; 84 BP.`). The name is the first of them."""
    return line.split()[1:] if line.startswith("LOCUS") else line[5:].replace(";", " ").split()


def record_name_of(raw, fallback=""):
    """The name a record is known by, from its first line (bytes or text). The one place that reads it, so the name the record
    list shows, the name a record is cut out by and the name it is saved under cannot drift apart."""
    words = record_words(decode_text(raw)[0] if isinstance(raw, bytes) else raw)
    return words[0] if words else fallback


def genbank_records(path):
    """[(name, length, circular)] of every record of a GenBank file, from the LOCUS lines, or of an EMBL file, from the ID lines.
    The file is streamed."""
    out = []
    for raw in byte_lines(path):   # only a record's own line is text, and it is decoded as the core decodes it, so the
        if not raw.startswith(RECORD_START):   # same bytes give the same name on both sides
            continue
        line = decode_text(raw)[0]
        words = record_words(line)
        name = words[0] if words else f"record{len(out) + 1}"
        if line.startswith("LOCUS"):   # LOCUS gives the length as the word after the name (`2686 bp`, and `105 aa` for a protein)
            size = int(words[1]) if len(words) > 1 and words[1].isdigit() else 0
        else:                          # EMBL ends with `84 BP.`, after fields that vary
            size = next((int(a) for a, b in zip(words, words[1:]) if b.rstrip(".").upper() == "BP" and a.isdigit()), 0)
        out.append((name, size, "circular" in line.lower()))
    return out


def split_genbank(path, folder):
    """Yield the Path of a temporary one-record file for each record of a multi-record GenBank or EMBL file, one at a time."""
    for n, chunk in enumerate(record_chunks(path), 1):
        part = Path(folder) / f"record{n}.gb"
        with open(part, "wb") as out:   # byte for byte: a decode here would write the loss into a file
            out.writelines(chunk)
        yield part
        part.unlink(missing_ok=True)


class GenomeHits:
    """What a search found. `whole`: places where the whole primer matches exactly; `hits`: where its 3' end matches
    (within the mismatches allowed). Each is (record name, start, end, strand, mismatches, record length, circular); `bases` holds
    the template's bases of each listed site, so the Primers view can show which of the primer's bases do not pair."""

    def __init__(self, total):
        self.whole, self.hits = [], []
        self.total, self.searched = total, 0   # sequences in the reference / looked at so far
        self.skipped = []                      # names of the records left out (the open sequence itself)
        self.stopped = ""                      # "" = complete, else "time" or "cancelled"
        self.n_whole = self.n_hits = 0         # real counts (the lists above stop at MAX_HITS)
        self.bases = {}                        # (name, start, end, strand) -> the template's bases there (top strand)

    @property
    def complete(self):
        return not self.stopped


class Reference:
    """A reference file: `records` = [(name, length, circular)], read lazily with `search` / `sequences`."""

    def __init__(self, path):
        self.path = Path(path)
        if not self.path.exists():
            raise OSError(f"{self.path}: no such file")
        self.fasta = is_fasta_file(self.path)
        self._doc = None
        self._cache = {}
        if self.fasta:
            fa = Fasta(str(self.path))
            self.records = [(n, int(l), fa.circular(n)) for n, l in fa.sequences()]
            if not self.records:
                raise OSError(f"{self.path.name}: no FASTA sequence found")
        elif has_several_records(self.path):   # (first: the core would parse every record before refusing the file)
            self.records = genbank_records(self.path)   # read one at a time
        else:
            self._doc = Document(str(self.path))
            self.records = [(self._doc.name, self._doc.length, self._doc.circular)]
        self.single = len(self.records) == 1

    # -- what the file is
    @property
    def count(self):
        return len(self.records)

    @property
    def length(self):
        return sum(l for _, l, _ in self.records)

    @property
    def name(self):
        return self.records[0][0] if self.single else f"{self.count} sequences"

    @property
    def circular(self):
        return self.single and self.records[0][2]

    def label(self):
        """'BW25113 (4.6 Mb)' for one sequence, '24 sequences, 3.1 Gb' for several."""
        text = short_size(self.length)
        return f"{self.records[0][0]} ({text})" if self.single else f"{self.count} sequences, {text}"

    # -- reading
    def sequences(self):
        """Yield (name, text, circular), one record at a time (the caller must not keep them: that is the memory bound)."""
        if self.fasta:
            fa = Fasta(str(self.path))
            for name, length, circular in self.records:
                yield name, fa.fetch(name, 0, length), circular
        elif self._doc is not None:
            yield self._doc.name, self._doc.sequence(0, None), self._doc.circular
        else:
            with tempfile.TemporaryDirectory() as folder:
                for part in split_genbank(self.path, folder):
                    d = Document(str(part))
                    yield d.name, d.sequence(0, None), d.circular

    def _windows(self, fa, name, length, overlap, circular=False):
        """Yield (first base owned, start of the bases, bases) pieces of a FASTA record; a piece owns [first, first + WINDOW).
        On a circular record the last piece goes on with the first bases of the record (a site across the origin)."""
        for first in range(0, max(length, 1), WINDOW):
            lo, hi = max(0, first - overlap), min(length, first + WINDOW + overlap)
            text = fa.fetch(name, lo, hi)
            if circular and hi == length:
                text += fa.fetch(name, 0, min(overlap, length))
            yield first, lo, text

    @staticmethod
    def cache_key(sequence, core_part, mismatches, seed, skip, warm):
        return sequence.upper(), core_part.upper(), mismatches, seed, skip, tuple(sorted(warm.items()))

    def search(self, sequence, core_part, mismatches, seed, skip=None, progress=None, cancel=None, seconds=MAX_SECONDS, warm=None):
        """Binding sites of the primer `sequence` (whole annealing part `core_part`, no 5' tail) in every record.
        `skip` = (name, length) of a record to leave out (the open sequence: never compared with itself).
        `progress(done bases, total bases, record name, record number, records)`; `cancel()` -> True stops the search.
        `warm`: primer_db.tm_rule(), the minimum Tm of a site (its mismatches counted) and the PCR conditions; None: no minimum."""
        warm = warm or {}
        key = self.cache_key(sequence, core_part, mismatches, seed, skip, warm)
        if key in self._cache:
            return self._cache[key]
        result = GenomeHits(self.count)
        total, done, started = self.length, 0, time.monotonic()
        overlap = max(1000, len(sequence) + 50)
        fa = Fasta(str(self.path)) if self.fasta else None
        todo = [(n, l, c) for n, l, c in self.records if (n, l) != skip]
        result.skipped = [n for n, l, _ in self.records if (n, l) == skip]
        result.total = len(todo)

        def add(name, length, circular, sites, whole, text, offset):
            for s, e, strand, mm in sites:
                result.n_whole += whole
                result.n_hits += not whole
                lst = result.whole if whole else result.hits
                if len(lst) < MAX_HITS:
                    lst.append((name, s + offset, e + offset, strand, mm, length, circular))
                    # (a site of a circular record may run through its origin)
                    result.bases[(name, s + offset, e + offset, strand)] = text[s:e] + (text[:e - len(text)] if e > len(text) else "")

        def search_text(name, length, circular, text, offset=0, keep=None, piece=False):
            """Sites in `text` (a piece of the record starting at `offset`); `keep(start)` filters to the piece's own.
            A `piece` already carries the bases past the origin, so it is searched as linear."""
            d = Document.new_sequence(name, text, circular and not piece)
            # (a site below the minimum Tm is not counted, as on the open sequence)
            for sites, whole in ((d.binding_sites(core_part, 0, len(core_part), **warm), True),
                                 (d.binding_sites(sequence, mismatches, seed, **warm), False)):
                add(name, length, circular, [(s, e, st, mm) for s, e, st, mm in sites if keep is None or keep(s + offset)],
                    whole, text, offset)

        def stop():
            if cancel is not None and cancel():
                result.stopped = "cancelled"
            elif time.monotonic() - started > seconds:
                result.stopped = "time"
            return bool(result.stopped)

        def run(name, length, circular, number):
            for first, lo, text in self._windows(fa, name, length, overlap, circular):
                if stop():
                    return
                # (p < length: a site that starts in the bases added past the origin belongs to the first piece)
                search_text(name, length, circular, text, lo, lambda p, f=first: f <= p < min(f + WINDOW, length), piece=True)
                if progress:
                    progress(done + min(first + WINDOW, length), total, name, number, len(todo))

        if self.fasta:
            for number, (name, length, circular) in enumerate(todo, 1):
                if stop():
                    break
                if progress:
                    progress(done, total, name, number, len(todo))
                run(name, length, circular, number)
                if result.stopped:
                    break
                done += length
                result.searched += 1
        else:
            wanted = {(n, l) for n, l, _ in todo}
            for number, (name, text, circular) in enumerate(self.sequences(), 1):
                if (name, len(text)) not in wanted:
                    continue
                if stop():
                    break
                if progress:
                    progress(done, total, name, number, len(todo))
                search_text(name, len(text), circular, text)
                done += len(text)
                result.searched += 1
        if result.stopped != "cancelled":   # a time-limited search is kept: running it again would stop at the same place
            self._cache[key] = result
        return result


def as_reference(ref):
    """`ref` as a Reference: a Document (an open or built sequence) becomes a one-sequence reference."""
    if ref is None or isinstance(ref, Reference):
        return ref
    return DocumentReference(ref)


class DocumentReference(Reference):
    """A Document used as a reference (tests, tools): the same interface, nothing read from a file."""

    def __init__(self, doc):
        self.path, self.fasta, self._doc, self._cache = None, False, doc, {}
        self.records = [(doc.name, doc.length, doc.circular)]
        self.single = True
