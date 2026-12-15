"""File writers behind the Export menu (no Qt here, so tests call them directly), and the
DNAtelier Project file.

- FASTA / plain text of the sequence or the selection;
- features as GFF3 (https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md)
  or BED (one line per part of a feature);
- an NCBI submission pair: the sequence as .fsa and the features as a 5-column feature table
  (.tbl), the input of NCBI's table2asn (https://www.ncbi.nlm.nih.gov/genbank/feature_table/);
- the proteins of the CDS features (standard genetic code) as FASTA.

DNAtelier Project file (.dnatelier): a zip holding `sequence.gb` (the document, as Save writes it)
and `project.json`, what a GenBank file cannot hold and the program otherwise keeps only in
memory: the loaded tracks and BAM files (their paths, absolute and relative to the project,
since BAM files can be gigabytes) and how the Alignment view shows them (order, groups, colours: track_layout), the DNA lock, the display options and the state of the panes' views (the layout's `state` entries:
the Digest's ticked enzymes, the Sequence view's letter size and spacing). Primers are already in the GenBank part.
"""
import json
import re
import shutil
import tempfile
import zipfile
from pathlib import Path

from cut_sites import CAS9_KEY
from domains import DOMAIN_KEY
import units
from units import TU_KEY
from editor import COLOR_KEYS, annotations
import fileio
import codon_usage
import genetic_code
from sequence_view import cds_codons

PROJECT_EXT = ".dnatelier"
PROJECT_EXTS = (".dnatelier", ".odna", ".odp")   # what a project is called (lower case): the last two are what earlier versions wrote, still opened


def is_project(path):
    """Is `path` a DNAtelier Project (by its extension, whatever the case)?"""
    return str(path).lower().endswith(PROJECT_EXTS)
PROJECT_VERSION = 1


def seq_id(editor):
    """The sequence's name with no spaces (FASTA / GFF / table2asn ids)."""
    return re.sub(r"[^A-Za-z0-9_.:|-]", "_", editor.fasta_record or editor.doc.name or "sequence") or "sequence"


def sequence_fasta(editor):
    """The whole sequence as FASTA, `[topology=circular]` in the header of a circle (what Export > DNA > FASTA, the `export` command
    and the table2asn pair write)."""
    return fasta_text(seq_id(editor), editor.doc.sequence(), "[topology=circular]" if editor.circular else "")


def fasta_text(name, seq, header_extra="", width=70):
    body = "\n".join(seq[i:i + width] for i in range(0, len(seq), width))
    return f">{name}{(' ' + header_extra) if header_extra else ''}\n{body}\n"


# ---- features ---------------------------------------------------------------------------------------------------------
def _gff_escape(text):
    return "".join(f"%{ord(c):02X}" if c in "%;=&,\t\n\r" else c for c in str(text))


def _listed(editor):
    """The features the text formats list: not the whole-record source, not the primer sites (Save writes those), not a remote location
    (no base of this record: GFF, BED and the feature table have no coordinates to give it; Save keeps it)."""
    return [f for f in annotations(editor.features) if f.spans]


def gff3_text(editor):
    """Every feature (sources and primer sites excepted) as GFF3; a feature in several parts is one line per part,
    sharing its ID; a site between two bases is one line with start = end and `interbase=1`."""
    sid = seq_id(editor)
    lines = ["##gff-version 3", f"##sequence-region {sid} 1 {editor.length}"]
    for f in _listed(editor):
        attrs = [f"ID=f{f.index}", f"Name={_gff_escape(f.label)}"]
        attrs += [f"{_gff_escape(k)}={_gff_escape(v)}" for k, v in f.qualifiers
                  if v is not None and k not in COLOR_KEYS and k not in ("label", "translation", CAS9_KEY, TU_KEY, DOMAIN_KEY)]
        strand = "+" if f.strand > 0 else "-" if f.strand < 0 else "."
        pieces = gff_pieces(f, editor.length, editor.circular)
        phases = cds_phases(pieces, f.strand, f.qualifiers) if f.kind == "CDS" else ["."] * len(pieces)
        if units.is_site(f):
            # A feature between two bases (`340^341`, an insertion site) covers no base. GFF3 writes such a site as start = end = k, the site
            # being to the right of base k (n at the origin of a circle: GFF3 has no position 0). One base is also start = end, so the line
            # says `interbase=1`, which our reader (and any that looks) takes as a site.
            k = units.site_boundary(f, editor.length, editor.circular)
            lines.append("\t".join([sid, "DNAtelier", f.kind, str(k), str(k), ".", strand, ".", ";".join(attrs + ["interbase=1"])]))
            continue
        for (s, e), phase in zip(pieces, phases):
            lines.append("\t".join([sid, "DNAtelier", f.kind, str(s + 1), str(e), ".", strand, phase, ";".join(attrs)]))
    return "\n".join(lines) + "\n"


def gff_pieces(f, n, circular):
    """The lines a feature takes in a GFF3 file, [(start, end)] in sequence order: its parts, a part through the origin of a circle cut at the end
    (GFF3 has no coordinate past the length)."""
    return units.pieces(f, n, circular)


def cds_phases(pieces, strand, qualifiers):
    """The GFF3 phase (0, 1 or 2: the bases to drop from the start of this part to reach a codon) of each part of a CDS, as text, from the bases
    of the parts read before it (the rightmost part first on the minus strand), the first one from /codon_start."""
    start = next((int(v) for k, v in qualifiers if k == "codon_start" and v and v.strip() in ("1", "2", "3")), 1)
    order = range(len(pieces) - 1, -1, -1) if strand < 0 else range(len(pieces))
    phases, before = [""] * len(pieces), 0
    for i in order:
        phases[i] = str((3 - (before - (start - 1)) % 3) % 3)
        before += pieces[i][1] - pieces[i][0]
    return phases


def bed_text(editor):
    """BED6: one line per part of each feature (0-based starts)."""
    sid = seq_id(editor)
    out = []
    for f in _listed(editor):
        strand = "+" if f.strand > 0 else "-" if f.strand < 0 else "."
        for s, e in gff_pieces(f, editor.length, editor.circular):
            out.append("\t".join([sid, str(s), str(e), f.label.replace("\t", " ").replace(" ", "_"), "0", strand]))
    return "\n".join(out) + ("\n" if out else "")


def tbl_omitted(editor):
    """The labels of the features `tbl_text` leaves out: the sites between two bases (`340^341`), which the feature table has no way to write."""
    return [f.label for f in _listed(editor) if units.is_site(f)]


def left_out(editor, make):
    """What the file made by `make` (gff3_text, bed_text or tbl_text) does not hold, as phrases to show after "without": the features
    on another record (no base of this one to give coordinates) and, in a feature table, the sites between two bases."""
    if make not in (gff3_text, bed_text, tbl_text):
        return []
    remote = [f.label or f.kind for f in annotations(editor.features) if not f.spans]
    sites = tbl_omitted(editor) if make is tbl_text else []
    return ([f"{len(remote)} feature(s) located on another record: " + ", ".join(remote)] if remote else []) + \
           ([f"{len(sites)} site(s) between two bases, which the feature table has no form for: " + ", ".join(sites)] if sites else [])


TBL_SKIP = set(COLOR_KEYS) | {"label", "translation", CAS9_KEY, TU_KEY, DOMAIN_KEY}   # program-specific, or computed by table2asn


def tbl_text(editor):
    """NCBI 5-column feature table (without the sites between two bases: `tbl_omitted`). Parts are listed 5'→3' (a minus-strand part reads start > stop); a partial
    end is marked < (5') or > (3'). The label becomes a note when nothing else names the feature."""
    lines = [f">Feature {seq_id(editor)}"]
    for f in _listed(editor):
        if units.is_site(f):
            continue   # a site between two bases has no form in the table that I could confirm: left out (see tbl_omitted)
        minus = f.strand < 0
        pieces = gff_pieces(f, editor.length, editor.circular)
        parts = [(e, s + 1) for s, e in reversed(pieces)] if minus else [(s + 1, e) for s, e in pieces]
        low_partial, high_partial = "<" in f.location, ">" in f.location
        # GenBank marks the low / high coordinate; the table marks the 5' (<) and 3' (>) ends.
        five, three = (high_partial, low_partial) if minus else (low_partial, high_partial)
        for i, (a, b) in enumerate(parts):
            a_txt = ("<" if i == 0 and five else "") + str(a)
            b_txt = (">" if i == len(parts) - 1 and three else "") + str(b)
            lines.append(f"{a_txt}\t{b_txt}" + (f"\t{f.kind}" if i == 0 else ""))
        quals = [(k, v) for k, v in f.qualifiers if k not in TBL_SKIP]
        if not any(k in ("gene", "product", "note", "locus_tag") for k, _ in quals) and f.label != f.kind:
            quals.append(("note", f.label))
        for k, v in quals:
            lines.append(f"\t\t\t{k}" + (f"\t{v}" if v is not None else ""))
    return "\n".join(lines) + "\n"


def write_submission(editor, path):
    """table2asn input: `path` with .fsa (sequence) and .tbl (features) suffixes; returns both paths."""
    fsa, tbl = Path(path).with_suffix(".fsa"), Path(path).with_suffix(".tbl")
    fsa.write_text(sequence_fasta(editor), encoding="utf-8")
    tbl.write_text(tbl_text(editor), encoding="utf-8")
    return fsa, tbl


# ---- proteins ---------------------------------------------------------------------------------------------------------
def cds_features(editor):
    return [f for f in editor.features if f.kind == "CDS"]


def protein_of(doc, f):
    """Amino acids of CDS `f` of `doc` without the final stop: its /transl_table (else the table chosen in Tools > Settings),
    /codon_start and /transl_except are followed, as in the sequence view (Copy Translation, the `inspect` and `feature` commands)."""
    return "".join(aa for _, aa, _, _ in cds_codons(doc, f)).rstrip("*")


def proteins_fasta(editor):
    out = []
    for f in cds_features(editor):
        name = re.sub(r"\s+", "_", f.label)
        out.append(fasta_text(name, protein_of(editor.doc, f), f"[{f.location}]"))
    return "".join(out)


TEXT_FORMATS = {"fasta": sequence_fasta, "gff3": gff3_text, "bed": bed_text, "tbl": tbl_text, "proteins": proteins_fasta}
FORMATS = ("genbank", *TEXT_FORMATS)   # what the Export menu and the `export` command write of the whole sequence


def write(editor, fmt, path):
    """Export > `fmt` (one of FORMATS) of `editor`'s sequence to `path`. GenBank keeps the primers that belong to the file (a .dna
    file's primer list becomes primer_bind features, as Save As writes them); what a text format leaves out: left_out."""
    if fmt == "genbank":
        editor.doc.write_genbank(str(path), editor.file_primer_features())
    else:
        Path(path).write_text(TEXT_FORMATS[fmt](editor), encoding="utf-8")


def translate(seq, table=None):
    """Amino acids of `seq` (frame +1), with the genetic code chosen in Tools > Settings (`table` overrides it)."""
    return genetic_code.translate(seq.upper(), genetic_code.codon_map(table))


# ---- project file -----------------------------------------------------------------------------------------------------
def _relative(path, base):
    try:
        return str(Path(path).resolve().relative_to(Path(base).resolve().parent))
    except ValueError:
        return None   # another drive: absolute path only


def project_meta(editor, project_path, layout=None):
    ed = editor
    return {
        "version": PROJECT_VERSION,
        "layout": layout,   # the tabs this project opens with (every other file opens with the standard ones)
        "dna_locked": ed.dna_locked,
        "genetic_code": genetic_code.project_entry(),   # the code and the codon table in use travel with the project
        "codon_usage": codon_usage.project_entry(),
        **ed.display_choices(),   # the features, primers and sites hidden by hand (with the binding rule the sites were chosen under)
        # (each track's name: its rows in track_layout are named after it, "x.bed (2)" for a second file of the same name)
        "tracks": [{"path": t.path, "relative": _relative(t.path, project_path), "seqid": t.seqid, "types": t.types, "fields": t.fields,
                    "name": t.name} for t in ed.tracks if getattr(t, "path", None)],
        "alignments": [{"path": a.path, "relative": _relative(a.path, project_path), "seqid": a.seqid, "name": a.name}
                       for a in ed.alignments if getattr(a, "path", None)],
        "signals": [{"path": s.path, "relative": _relative(s.path, project_path), "seqid": s.seqid, "name": s.name}
                    for s in ed.signals if getattr(s, "path", None)],
        "track_layout": ed.track_layout.to_json(),   # the Alignment view's order, groups and look of the tracks
        "display": {"enzymes": ed.show_enzymes, "enzyme_filter": ed.enzyme_filter._asdict(),
                    "translation": ed.show_translation, "complement": ed.show_complement, "cds_only": ed.cds_only,
                    "hidden_kinds": sorted(ed.hidden_kinds), "primers": ed.show_primers, "file_primers": ed.show_file_primers,
                    "db_primers": ed.show_db_primers, "units": ed.show_units,
                    "cds_translation": ed.show_cds_translation, "untranslated": sorted(ed.untranslated)},
    }


def save_project(editor, path, layout=None):
    """Write the document and its in-memory extras as a DNAtelier Project (.dnatelier). `layout`: the window's tabs."""
    path = Path(path)
    with tempfile.TemporaryDirectory() as tmp:
        gb = Path(tmp) / "sequence.gb"
        editor.doc.write_genbank(str(gb), editor.file_primer_features())
        with fileio.replacing(path) as part, zipfile.ZipFile(part, "w", zipfile.ZIP_DEFLATED) as z:   # never a broken project
            z.write(gb, "sequence.gb")
            z.writestr("project.json", json.dumps(project_meta(editor, path, layout), indent=1))


def read_project(path, folder):
    """Unpack project `path` into `folder`: (GenBank file path, metadata dict). OSError when it is not a project."""
    try:
        with zipfile.ZipFile(path) as z:
            meta = json.loads(z.read("project.json").decode("utf-8"))
            gb = Path(folder) / "sequence.gb"
            with z.open("sequence.gb") as src, open(gb, "wb") as dst:
                shutil.copyfileobj(src, dst)
    except (zipfile.BadZipFile, KeyError, ValueError) as e:
        raise OSError(f"not a DNAtelier Project ({e})") from None
    return gb, meta


def open_project(path):
    """(Document, metadata) of project `path` (the GenBank part is read from a temporary folder)."""
    from dnatelier_core import Document
    with tempfile.TemporaryDirectory() as tmp:
        gb, meta = read_project(path, tmp)
        return Document(str(gb)), meta


def project_tracks(meta, project_path):
    """[(saved entry, where its file is now or None)] of every track, alignment and signal a project lists."""
    return [(e, project_file(e, project_path)) for e in meta.get("tracks", []) + meta.get("alignments", []) + meta.get("signals", [])]


def project_file(entry, project_path):
    """Where a track listed in a project is now: its absolute path, else beside the project (moved together)."""
    if Path(entry["path"]).exists():
        return entry["path"]
    if entry.get("relative") and (p := Path(project_path).parent / entry["relative"]).exists():
        return str(p)
    return None


def apply_project(editor, meta, path, load=None, adopt=True):
    """What DNAtelier Project `path` holds besides the GenBank part (`meta`), applied to `editor`: the window's File > Open and
    the command line's track commands both come here. Its display; its tracks, alignments and signals, each through
    `load(file, seqid=, types=, fields=, name=)` -> (entry or None, [warnings]) (the window's asks its questions; default
    track_files.load, no questions); their order, groups, look and highlights; with `adopt`, its genetic code and codon usage
    table, which become the user's settings (the command line does not adopt: none of its track commands translates).
    Returns ([files of the project not found], [warnings], [what adopting changed])."""
    import track_files
    import track_import
    editor.apply_project_display(meta)
    load = load or (lambda found, **kw: track_files.load(editor, found, **kw))
    missing, warnings = [], []
    for saved, found in project_tracks(meta, path):
        if found is None:
            missing.append(saved["path"])
        else:
            warnings += load(found, seqid=saved.get("seqid"), types=saved.get("types", track_import.ALL),
                             fields=saved.get("fields", track_import.ALL), name=saved.get("name"))[1]
    editor.track_layout.load_json(meta.get("track_layout"), editor.row_keys(), editor.length)   # the tracks' order, groups, look and highlights
    adopted = [m for m in (genetic_code.adopt(meta.get("genetic_code")), codon_usage.adopt(meta.get("codon_usage"))) if m] if adopt else []
    return missing, warnings, adopted
