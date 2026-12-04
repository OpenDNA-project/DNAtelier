"""Reading a track file into a loaded track (the entry the Editor keeps: `Editor.add_track`), with no window: the window's
Import (main.load_track, which adds the questions) and the commands that draw or recap tracks (`print`, `recap`: `load`)
both go through here, so they read a file the same way.

A loaded track is a SimpleNamespace with `name`, `kind` ("track": GFF, GTF, BED, bigBed, VCF; "signal": bigWig, bedGraph,
wig; "bam"), `path`, `seqid` (the file's name for this sequence) and what its kind needs (see `make_entry`).
"""
from uikit import plural
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from types import SimpleNamespace

from PySide6.QtGui import QColor

from dnatelier_core import Bam, Signal, Track, is_bigwig
import track_check
import track_import

SIGNAL_EXT = (".bw", ".bigwig", ".bedgraph", ".bg", ".bdg", ".wig")


def track_kind(path):
    """How a track file is read: "bam", "signal" (bigWig by its contents, bedGraph, wig) or "track" (GFF, GTF, BED, bigBed, VCF)."""
    lower = str(path).lower()
    if lower.endswith(".bam"):
        return "bam"
    return "signal" if lower.endswith(SIGNAL_EXT) or is_bigwig(str(path)) else "track"


def read(path, kind):
    """The file read as its kind says (OSError when it cannot be)."""
    return {"bam": Bam, "signal": Signal}.get(kind, Track)(str(path))


def read_many(paths, workers=8):
    """{path: the file read (as `read` does), or the OSError it gave} for every file of `paths`, read side by side: the Rust
    readers let go of Python's lock while they open a file, so a hundred files take about as long as the slowest few."""
    def one(path):
        try:
            return read(path, track_kind(path))
        except Exception as e:   # (OSError: load_track reports it for this file alone; anything else is raised there too)
            return e
    with ThreadPoolExecutor(max_workers=max(1, min(workers, len(paths)))) as pool:
        return dict(zip(paths, pool.map(one, paths)))


def is_gff(found):
    """Do these types (Track.types) come from a GFF or GTF file, which has types to choose from (BED and VCF items have one each)?"""
    return not {kind for kind, _, _ in found} <= {"bed", "variant"}


def choose(track, types, fields):
    """(types, fields) of an annotation track to keep: `types` given (a project's list, or track_import.ALL), or None: every type
    but those whose items only name their sequence (a GFF `region` line); BED and VCF keep everything. `fields`: given, or every
    extra field the file has (None or ALL)."""
    found = track.types()
    if types == track_import.ALL or not is_gff(found):
        types = [kind for kind, _, _ in found]
    elif types is None:
        types = [kind for kind, _, whole in found if not whole]
    if fields in (None, track_import.ALL):
        fields = list(track_import.detected_fields(track))
    return types, fields


def make_entry(editor, kind, reader, path, seqid, name=None, types=None, fields=()):
    """The loaded track of a file read by `read`, on its sequence `seqid`: (entry, warning about its colours or "")."""
    name = name or Path(path).name
    if kind == "bam":
        return SimpleNamespace(name=name, kind="bam", path=str(path), bam=reader, seqid=seqid, length=dict(reader.sequences())[seqid],
                               cache=None, depth_pending=False, error=None, variants=None), ""
    if kind == "signal":
        return SimpleNamespace(name=name, kind="signal", path=str(path), signal=reader, seqid=seqid, cache={}), ""
    colors, unread = track_import.colors_of(reader) if "color" in fields else ({}, "")
    # wraps: items end past the length (they cross the origin of this circle), so drawing also looks one turn on
    return SimpleNamespace(name=name, kind="track", path=str(path), track=reader, seqid=seqid, types=types, fields=fields,
                           colors={raw: QColor(c) for raw, c in colors.items() if c}, show_notes="note" in fields,
                           wraps=editor.circular and bool(reader.query(seqid, editor.length, 1 << 62, 1)[0])), unread


def load(editor, path, name=None, seqid=None, types=None, fields=None, group=None, reader=None, warn=None, pick_seq=None,
         pick_types=None, circularize=None):
    """Load a track file onto `editor`: (entry or None, [warnings]). The window's Import (main.load_track), a project's tracks
    and the command line's --track all come here. Its sequence: `seqid` when the file has it, else the one named like this
    sequence, else `pick_seq(seqs)` (the window asks; None: not loaded, nothing said), else with no `pick_seq` its only one;
    types and fields as `choose` says, or `pick_types(reader)` for a GFF/GTF file when `types` is None ((types, fields), or
    None: not loaded); items across the origin of a linear sequence are left out, and said, unless `circularize(text)` made the
    sequence circular (then the file is read again). `reader`: the file already read (or the OSError reading it gave);
    `warn(title, text)`: each warning as it comes too (the window's messages)."""
    file_name = Path(path).name
    said = []

    def note(title, text):
        said.append(f"{file_name}: {text}")
        if warn is not None:
            warn(title, text)

    kind = track_kind(path)
    try:
        if isinstance(reader, Exception):
            raise reader
        reader = reader or read(path, kind)
    except OSError as e:
        note("Cannot Read Track", f"not read ({e})")
        return None, said
    seqs = [s for s, _ in reader.sequences()]
    if not seqs:
        note("Empty track", "no annotations in it: not loaded.")
        return None, said
    if notes := getattr(reader, "notes", None):   # (a BAM has none)
        note("Part of the track was not read", " ".join(notes))
    if seqid not in seqs:   # same name ("chr1" = "1"), else the window asks, else the only one
        seqid = track_check.match_contig(seqs, editor.doc.name, editor.fasta_record)
    if seqid is None:
        seqid = pick_seq(seqs) if pick_seq is not None else seqs[0] if len(seqs) == 1 else None
        if seqid is None:
            if pick_seq is None:
                note("Track sequence", f"none of its sequences ({', '.join(seqs[:5])}) is this one ({editor.doc.name}): not loaded.")
            return None, said
    if kind == "track":
        if types is None and pick_types is not None and is_gff(reader.types()):
            chosen = pick_types(reader)
            if chosen is None:
                return None, said
            types, fields = chosen
        types, fields = choose(reader, types, fields)
        if dropped := reader.keep(types, seqid, editor.length if editor.circular else None):
            text = (f"{plural(dropped, 'feature')} of {file_name} cross the origin (the end comes before the start), and this "
                    "sequence is linear: it is probably a circular sequence annotated as linear.")
            if circularize is not None and circularize(text):
                entry, more = load(editor, path, name, seqid, types, fields, group, warn=warn)
                return entry, said + more
            note("Features across the origin", text + " Those features were left out.")
        if not any(s == seqid for s, _ in reader.sequences()):
            note("Empty track", f"no feature of the chosen types on {seqid}: not loaded.")
            return None, said
    # Does it belong to this sequence? A warning only: the track is loaded anyway (a renamed or edited sequence is common).
    lengths = dict(reader.sequences())
    problems = track_check.mismatches(editor, reader if kind == "track" else None, seqid, None if kind == "track" else lengths[seqid],
                                      path, signal=reader if kind == "signal" else None)
    if problems:
        note("Track may not match this sequence", "may not match this sequence: " + " ".join(problems) +
             " It is loaded anyway; check that it is the right file.")
    entry, unread = make_entry(editor, kind, reader, path, seqid, name, types, fields or ())
    if unread:
        note("Track colours", unread)
    editor.add_track(entry, group)
    return entry, said
