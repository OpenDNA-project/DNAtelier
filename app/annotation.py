"""Detect common features: find known parts (promoters, RBS, origins, markers, fluorescent
proteins, terminators…) in the sequence and add the ones you tick.

Parts come from the Features Database (parts_library.py: app/parts/*.tsv, bundled one file per
source, and your own features, the source "Local"); Sources there says which sources are used.
A part may carry the strength its source measured, in that source's units and host.
The search itself is in Rust (core/src/annotate.rs).

pLannotate (McGuffie & Barrick 2021, plannotate_tool.py), when it is installed, searches the same sequence with its own databases,
and its features are listed beside the Features Database's: one list, each feature saying who found it (the column "Found by":
DNAtelier, pLannotate, or both when they found the same thing in the same place) and in which database.
"""
import time
from pathlib import Path
from types import SimpleNamespace

import shiboken6

from PySide6.QtCore import QProcess, QTimer, Signal
from PySide6.QtWidgets import (
    QDialog, QHBoxLayout, QLabel, QMessageBox, QPlainTextEdit, QPushButton, QSplitter, QVBoxLayout, QWidget,
)

from dnatelier_core import Document, find_parts

import button_style
import checkup
import checkup_names
import genes
import genetic_code
import multigb
import plannotate_tool
import runner
import tool_settings
import units
import wsl
from editor import COLOR_KEYS, annotations, site_location
import parts_library
from parts_library import describe, load_parts
from tools import ToolDialog
from hit_table import HIT_COLUMNS, HIT_FILTERED, HitTable, hit_cells, hit_tip
from uikit import Activity, HideWhileWorking, Process, clock, hide_button, no_auto_default, plural, run_busy, show_running

TOOL = "Detect Features"
tool_settings.register(TOOL, [
    tool_settings.Param("min_dna", "Minimum DNA identity", 95, 70, 100, suffix=" %",
                        tip="A part is found where at least this share of its bases match (no gaps)."),
    tool_settings.Param("min_protein", "Minimum protein identity (CDS)", 90, 50, 100, suffix=" %",
                        tip="Coding parts are also searched as protein, to find codon-optimized versions."),
    tool_settings.Param("min_length", "Ignore parts shorter than", 15, 6, 100, suffix=" bp",
                        tip="Short parts (operators, RBS) match by chance in large sequences."),
    tool_settings.Param("use_plannotate", "Also search with pLannotate (when installed)", True,
                        tip="pLannotate, the Barrick lab's plasmid annotator, is a separate tool that you install once (Install pLannotate). "
                            "Its features are listed beside the Features Database's, each marked with who found it."),
])
OWN, THEIRS, BOTH = "DNAtelier", "pLannotate", "DNAtelier + pLannotate"   # the "Found by" values
PROTEIN_DATABASES = {"fpbase", "swissprot"}   # pLannotate's searches that compare proteins (DIAMOND), not DNA (BLAST)


def feature_part(doc, f, source):
    """(name, kind, sequence in the feature's orientation, source) of a feature that is one stretch (one through the origin of a circle too)."""
    return (f.label, f.kind, units.strand_dna(doc, f), source)


IMPORT_LENGTHS = (6, 10_000)   # bp: a feature within these is imported without a question


def read_parts(paths, rejected=None):
    """The single-stretch features (not source/primer/gene) of these files as library parts: (parts within the guidelines,
    [(part, why)] outside them). Outside: shorter or longer than IMPORT_LENGTHS, or with no label (the part is then named from its
    type and place); the caller decides whether they go in. `rejected` receives (name, why) of the features made of several parts
    (introns and exons), which a library part cannot be."""
    low, high = IMPORT_LENGTHS
    new, outside = [], []
    for path in paths:
        doc = Document(str(path))
        for f in annotations(doc.features()):
            if f.kind == genes.GENE:
                continue
            if len(units.spans(f, doc.length, doc.circular)) != 1:
                if rejected is not None:
                    rejected.append((f.label, f"{Path(path).name}: made of several parts ({f.location}), not a single stretch"))
                continue
            s, e = units.extent(f, doc.length, doc.circular)
            name, kind, seq, source = feature_part(doc, f, Path(path).name)
            named = bool(name) and name != kind   # (a feature with no label is shown under its type)
            why = [] if named else ["it has no label (it is named from its type and place)"]
            if e - s < low:
                why.append(f"it is shorter than {low} bp (it will be found by chance everywhere)")
            elif e - s > high:
                why.append(f"it is longer than {high:,} bp (slow to search for)")
            part = (name if named else f"{kind} {s + 1}..{e} ({source})", kind, seq, source)
            (outside.append((part, "; ".join(why))) if why else new.append(part))
    return new, outside


def detect(editor, kinds=None, run=None):
    """Hits of library parts on the sequence: SimpleNamespace(name, kind, start, end, strand, identity,
    protein, source, collection, organism, strength, units, measured, known, reversed, covered), sorted by start. `reversed`: the file's
    feature of the same type on exactly these bases but in the other direction (or None). `known`: a
    feature of the same type already covers exactly the same bases (on the same strand for a CDS); `covered`: one covers most of them. `measured`: the
    strength its source reports, as text ("TS 98 (E. coli)"), or "". `kinds`: only parts of these types. `run(work)`: how the
    search itself (Rust, it lets go of Python's lock) is run, e.g. in a thread behind a busy dialog; by default, here."""
    min_len = tool_settings.value(TOOL, "min_length")
    parts = [p for p in load_parts() if len(p.sequence) >= min_len and (kinds is None or p.kind in kinds)]
    args = (editor.doc.sequence(), editor.doc.circular, [p.sequence for p in parts], [p.kind == "CDS" for p in parts],
            tool_settings.value(TOOL, "min_dna") / 100, tool_settings.value(TOOL, "min_protein") / 100, genetic_code.table_id())
    found = (run or (lambda work: work()))(lambda: find_parts(*args))
    hits = []
    for i, s, e, strand, identity, protein in found:
        p = parts[i]
        hits.append(SimpleNamespace(name=p.name, kind=p.kind, start=s, end=e, strand=strand, identity=identity,
                                    protein=protein, source=p.source, collection=p.collection, organism=p.organism,
                                    strength=p.strength, units=p.units, measured=describe(p), origin=OWN, also=None,
                                    covered=already_there(editor, p.kind, s, e, strand, exact=False)))
        place(editor, hits[-1])
    # Library parts on the same bases (two KanR variants, one promoter annotated on opposite
    # strands by two records, "rrnB" vs "5S RNA, T1, T2, rrnB"): keep one, preferring a
    # specific type over misc_feature, then the best identity, then the longest.
    hits.sort(key=lambda h: (h.kind == "misc_feature", -h.identity, -(h.end - h.start)))
    kept = []
    for h in hits:
        if not any(same_place(k, h) for k in kept):
            kept.append(h)
    kept.sort(key=lambda h: h.start)
    return kept


def plannotate_hits(editor, rows):
    """pLannotate's rows (plannotate_tool.annotate) as hits shaped like detect()'s, `origin` THEIRS, `source` "pLannotate: <its database>"
    (snapgene, fpbase, swissprot, Rfam). A fragment keeps pLannotate's own mark, "(fragment)", after the name."""
    hits = [SimpleNamespace(name=r["name"] + (" (fragment)" if r["fragment"] else ""), kind=r["kind"], start=r["start"], end=r["end"],
                            strand=r["strand"], identity=r["identity"], protein=r["database"] in PROTEIN_DATABASES,
                            source=f"{plannotate_tool.NAME}: {r['database']}", collection="", organism="", strength="", units="", measured="",
                            origin=THEIRS, also=None, database=r["database"], note=r["note"],
                            covered=already_there(editor, r["kind"], r["start"], r["end"], r["strand"], exact=False)) for r in rows]
    for h in hits:
        place(editor, h)
    return hits


def same_thing(own, theirs):
    """The two tools found the same feature: mostly the same bases, the same type (or one of them only says misc_feature), and the
    same strand for a coding sequence (other parts are annotated on either strand)."""
    same_kind = own.kind == theirs.kind or "misc_feature" in (own.kind, theirs.kind)
    return same_kind and same_place(own, theirs) and (own.strand == theirs.strand or own.kind != "CDS")


def merge(own, theirs):
    """One list, by position, of what DNAtelier's Features Database found (`own`) and what pLannotate found (`theirs`). A feature both found in
    the same place is one entry, `origin` BOTH, with the Features Database's name and the other tool's hit in `also`; the rest keep
    their own `origin`. Nothing is dropped: two features of one tool that overlap stay two."""
    out, alone = list(own), []
    for t in theirs:
        mate = next((o for o in out if o.origin == OWN and same_thing(o, t)), None)
        if mate is None:
            alone.append(t)
        else:
            mate.origin, mate.also, mate.source = BOTH, t, f"{mate.source} + {t.source}"
    return sorted(out + alone, key=lambda h: (h.start, h.end))


def detect_all(editor, kinds=None, run=None, plannotate=None, own_run=None):
    """(hits, state): detect()'s hits merged with pLannotate's (merge) when the setting is on and pLannotate is installed. `state.text` says
    what happened to pLannotate: not asked for (`state.name` "off"), not installed ("missing"), failed ("error", with the reason), or
    ran ("ran"). `kinds` restricts only the Features Database's search (pLannotate has no such option). `run`: as for detect().
    `plannotate`: whether to ask pLannotate, True or False (the Plasmid Checkup has a setting of its own); None: Detect Features' setting.
    `own_run`: how the Features Database search is run, when that is not `run` (the checkup hands only pLannotate to its busy dialog)."""
    own = detect(editor, kinds, own_run or run)
    if not (tool_settings.value(TOOL, "use_plannotate") if plannotate is None else plannotate):
        return own, SimpleNamespace(name="off", text="")
    try:
        rows = plannotate_tool.annotate(editor.doc.sequence(), editor.doc.circular, run)
    except plannotate_tool.NotInstalled as e:
        return own, SimpleNamespace(name="missing", text=str(e))
    except plannotate_tool.PlannotateError as e:
        return own, SimpleNamespace(name="error", text=str(e))
    found = plannotate_hits(editor, rows)
    if kinds is not None:
        found = [h for h in found if h.kind in kinds]
    return merge(own, found), SimpleNamespace(name="ran", text="")


def note_for(h):
    """The /note of a feature added from a hit: who found it, in which database, with what identity."""
    if h.origin == THEIRS:
        return f"detected by pLannotate (database {h.database}): {h.identity * 100:.0f} % identity" + (f"; {h.note}" if h.note else "")
    source = h.source[:-len(f" + {h.also.source}")] if h.origin == BOTH else h.source   # (the Features Database's part, before merge added the other)
    note = (f"detected: {h.identity * 100:.0f} % identity{' (protein)' if h.protein else ''} to {source or 'library part'}"
            f"{'; ' + h.measured if h.measured else ''}")
    if h.origin == BOTH:
        note += f"; also found by pLannotate as {h.also.name} (database {h.also.database}, {h.also.identity * 100:.0f} % identity)"
    return note


def overlap(a, b):
    return max(0, min(a.end, b.end) - max(a.start, b.start))


def same_place(a, b, share=0.9):
    """Mostly the same bases: the overlap covers `share` of each of them."""
    return overlap(a, b) >= share * max(a.end - a.start, b.end - b.start)


def covering(editor, kind, s, e, strand, exact=True, of=min):
    """The file's features that cover exactly the bases of this hit (a part that only overlaps one is not annotated: it may be another
    part); with `exact` False, that cover most of them or lie mostly inside them (a shorter annotation of the same thing), of any type
    (`of`: min lets a short hit inside a long feature pass; max asks that they cover most of each other).
    Strand only matters for coding sequences: origins, terminators and the like are often annotated on either strand."""
    probe, found = SimpleNamespace(start=s, end=e), []
    for f in annotations(editor.doc.features_in(s, e)):   # the file's: hiding one, or a tool's temporary ones, changes nothing
        if f.kind == genes.GENE or (kind == "CDS" and f.strand != strand) or units.is_site(f):   # (a site between two bases covers none)
            continue
        fs, fe = genes.span_of([f], editor.length, editor.circular)
        if (fs, fe) == (s, e) if exact else overlap(probe, SimpleNamespace(start=fs, end=fe)) >= 0.8 * of(e - s, fe - fs):
            found.append(f)
    return found


def already_there(editor, kind, s, e, strand, exact=True):
    """An existing feature covers this hit (see covering)."""
    return bool(covering(editor, kind, s, e, strand, exact))


# Types whose direction is their function: a hit found the other way round from the file's feature is ticked to turn that feature round.
# The others (terminators, origins, misc) are often annotated either way: listed, not ticked.
TURN_KINDS = {"CDS", "promoter", "RBS", "primer_bind"}


def reversed_twin(editor, kind, s, e, strand):
    """The existing feature of the same type on exactly these bases but in the other direction (both have one), or None."""
    if not strand:
        return None
    for f in annotations(editor.doc.features_in(s, e)):
        if f.kind == kind and f.strand == -strand and genes.span_of([f], editor.length, editor.circular) == (s, e):
            return f
    return None


def status(h):
    """What the "In the file" column says of a hit."""
    if h.reversed is not None:
        here, found = ("→", "←") if h.reversed.strand > 0 else ("←", "→")
        return f"annotated the other way ({here} in the file, {found} found)"
    if h.update is not None:
        return f"annotated differently ({h.update.label or h.update.kind})"
    return "annotated" if h.known else "new"


def turned(location):
    """A GenBank location in the other direction: complement(X) <-> X, and join(complement(a),complement(b)) -> join(b,a)."""
    text = location.strip()
    if text.startswith("complement(") and text.endswith(")"):
        return text[len("complement("):-1]
    if text.startswith("join(") and text.endswith(")"):
        parts = [p.strip() for p in text[len("join("):-1].split(",")]
        if all(p.startswith("complement(") and p.endswith(")") for p in parts):
            return "join(" + ",".join(p[len("complement("):-1] for p in reversed(parts)) + ")"
    return f"complement({text})"


def place(editor, h):
    """Where a hit stands against the file's own features, written on the hit: `reversed` (the file's feature of the same type on exactly
    these bases the other way round, or None), `known` (a feature covers exactly the same bases), `update` (the file's feature the hit would
    replace, see update_target), `exact_bases` (that feature lies on exactly the hit's bases), `shared` (how many bases of the hit it covers) and `same_start`
    (an update starts where that feature does, see _same_start)."""
    h.reversed = reversed_twin(editor, h.kind, h.start, h.end, h.strand)
    h.known = h.reversed is None and already_there(editor, h.kind, h.start, h.end, h.strand)
    h.update, h.exact_bases = (None, False) if h.reversed is not None else update_target(editor, h)
    old = h.reversed or h.update
    h.shared = 0 if old is None else _shared_bases(editor, h, old)
    h.same_start = h.update is not None and _same_start(editor, h, h.update)


def _shared_bases(editor, h, f):
    """How many bases of the hit the file's feature `f` covers."""
    s, e = genes.span_of([f], editor.length, editor.circular)
    return overlap(h, SimpleNamespace(start=s, end=e))


def _same_start(editor, h, f):
    """The file's feature `f` starts on the hit's first base on the hit's strand: a reading frame of `f` still fits the hit."""
    s, e = genes.span_of([f], editor.length, editor.circular)
    return f.strand == h.strand and (e == h.end if h.strand < 0 else s == h.start)


def update_target(editor, h):
    """(the file's feature `h` would replace, whether it lies on exactly the hit's bases): of the features that cover most of the same bases
    as the hit, each most of the other (whatever its type; the same strand for a CDS), the one of the hit's type first, then the one
    sharing most bases. (None, False) when there is none, or when it already is this part: same type, same bases, same name."""
    found = covering(editor, h.kind, h.start, h.end, h.strand, exact=False, of=max)
    n, circular = editor.length, editor.circular
    span = lambda f: genes.span_of([f], n, circular)   # noqa: E731
    best = max(found, key=lambda f: (f.kind == h.kind, _shared_bases(editor, h, f)), default=None)
    if best is None:
        return None, False
    exact = span(best) == (h.start, h.end)
    return (None, False) if exact and best.kind == h.kind and checkup_names.key(best.label) == checkup_names.key(h.name) else (best, exact)


def recognised(kind, label):
    """Whether the Plasmid Checkup's rules read this name for a part of this type: a promoter or terminator of a known cell, a known replication
    origin, a selection gene."""
    if kind == "promoter":
        return checkup_names.knows_promoter(label)
    if kind == "terminator":
        return checkup_names.knows_terminator(label)
    if kind == "CDS":
        return checkup_names.selection([("label", label)]) is not None
    if kind == "rep_origin":
        return checkup.origin_kind(label) is not None
    return False


EXACT = 0.9999   # identity of a DNA match to the very sequence of the part


def is_fragment(h):
    """pLannotate found only a part of the feature it names (its name ends "(fragment)")."""
    return h.name.endswith("(fragment)")


def update_default(h):
    """Whether an update row is ticked at the start: the hit lies on exactly the file feature's bases and matches the part's own sequence (not
    as a protein, not a fragment), and the file's name for it is not one the rules read that merely differs (an AmpR is not made a bla)."""
    old = h.update
    kept = recognised(h.kind, old.label) and checkup_names.key(old.label) != checkup_names.key(h.name)
    return h.exact_bases and h.identity >= EXACT and not h.protein and not is_fragment(h) and not kept


def feature_of(h, n):
    """The feature tuple a hit adds: its type and place, its name, and a /note saying who found it."""
    return (h.kind, site_location(h.start, h.end, h.strand, n), [("label", h.name), ("note", note_for(h))])


def update_feature(h, n):
    """The feature tuple that replaces the file's feature of an update row: the hit's (feature_of), the file feature's colours and, for a CDS,
    its genetic code (/transl_table) and, when the hit starts on the same base on the same strand, its reading frame (/codon_start), and the old label and notes in one more /note, "Replaced <old label>: <its notes>"."""
    old, (kind, location, qualifiers) = h.update, feature_of(h, n)
    keep = ("codon_start", "transl_table") if h.same_start else ("transl_table",)
    kept = [(k, v) for k, v in old.qualifiers if k in COLOR_KEYS or (kind == "CDS" and k in keep)]
    notes = "; ".join(v for k, v in old.qualifiers if k == "note")
    return kind, location, qualifiers + kept + [("note", f"Replaced {old.label or old.kind}" + (f": {notes}" if notes else ""))]


def one_per_feature(chosen):
    """([hits to apply], [hits skipped]): of the hits that would change the same file feature (replace it, or turn it round) only the best stays: on
    exactly its bases first, then sharing most bases with it, then found by the Features Database rather than by pLannotate alone (the first listed
    when still equal). The other hits, and the hits that add, are as given."""
    rank = lambda h: (h.exact_bases, h.shared, h.origin != THEIRS)   # noqa: E731
    which = lambda h: None if h.reversed is None and h.update is None else (getattr(h, "record", None), (h.reversed or h.update).index)   # noqa: E731   (a feature's number is its own record's)
    best = {}
    for h in chosen:
        if which(h) is not None and (which(h) not in best or rank(h) > rank(best[which(h)])):
            best[which(h)] = h
    kept, skipped = [], []
    for h in chosen:
        (kept if which(h) is None or best[which(h)] is h else skipped).append(h)
    return kept, skipped


def _is_new(h):
    """A hit that adds a feature: it is not the other way round, not an update and not already there."""
    return h.reversed is None and h.update is None and not h.known


def default_choice(hits):
    """The hits Add writes unless the user ticks otherwise: the new ones (not the fragments pLannotate finds of a part), those found the other way
    of a type whose direction is its function (TURN_KINDS), and the updates that are sure (update_default), one hit at most for a file feature
    (one_per_feature). The window ticks these; the command line's --add writes them."""
    return one_per_feature([h for h in hits if (_is_new(h) and not is_fragment(h))
                            or (h.reversed is not None and h.kind in TURN_KINDS) or (h.update is not None and update_default(h))])[0]


def apply_hits(target, chosen):
    """Write the chosen hits into `target` (an Editor, undoable, or a Document) as ONE batched feature edit, one undo step: the file's feature of
    a hit found the other way is turned round (its name and notes stay), the file's feature of an update row is replaced by the hit's, the
    others are added. Where several hits would change one feature, the best is applied (one_per_feature). Returns (added, turned, updated)."""
    n, changes, count = target.length, [], [0, 0, 0]
    for h in one_per_feature(chosen)[0]:
        old = h.reversed or h.update
        if h.reversed is not None:
            changes.append((old.index, (old.kind, turned(old.location), [tuple(q) for q in old.qualifiers])))
            count[1] += 1
        elif h.update is not None:
            changes.append((old.index, update_feature(h, n)))
            count[2] += 1
        else:
            changes.append((None, feature_of(h, n)))
            count[0] += 1
    if changes:
        first = len(getattr(target, "doc", target).features())
        target.edit_features(changes)
        if count[0] and hasattr(target, "select_feature"):
            target.select_feature(first)
    return tuple(count)


def install_wsl(parent):
    """The Install WSL… button (the Terminal's banner, Run Setup Again): starts the install as administrator, then says what comes next."""
    if wsl.install():
        QMessageBox.information(parent, "Install WSL", wsl.AFTER_INSTALL)
    else:
        QMessageBox.warning(parent, "Install WSL", "WSL's install did not start: the administrator prompt was refused.")


class InstallDialog(HideWhileWorking, QDialog):
    """Runs the install of pLannotate and/or the Terminal's tools in WSL / bash, its text shown as it comes. `ok`: it finished without error.
    Not modal: it is a Process of the status bar (Hide, Show, Cancel; the pill says how long it has run), and `ended` says when it is over,
    shown or hidden (a hidden one then waits for a click on its pill). Stop kills the install; Escape and the window's ✕ only hide it.
    Make it with `start_install`: one install at a time."""
    KEY = "install"
    ended = Signal()   # the install is over (finished, failed or stopped): the tools' state is out of date

    def __init__(self, parent, plannotate=True, terminal=False):
        super().__init__(parent)
        self.finished.connect(self.deleteLater)
        self.ok = False
        self.setWindowTitle("Install the Optional Tools" if terminal else "Install pLannotate")
        self.resize(720, 360)
        self.log = QPlainTextEdit(readOnly=True)
        self.button = QPushButton("Stop", clicked=self._stop)
        self.hide_button = hide_button(self.hide_work, "the install goes on")
        self.activity = Activity()
        buttons = QHBoxLayout()
        buttons.addStretch()
        buttons.addWidget(self.hide_button)
        buttons.addWidget(self.button)
        layout = QVBoxLayout(self)
        layout.addWidget(self.log)
        layout.addWidget(self.activity)
        layout.addLayout(buttons)
        self.proc = QProcess(self)
        self.proc.setProcessChannelMode(QProcess.MergedChannels)
        self.proc.readyRead.connect(self._read)
        self.proc.finished.connect(self._finished)
        self.proc.errorOccurred.connect(lambda _: self._finished(-1) if self.proc.state() == QProcess.NotRunning else None)
        self.process = Process(self.windowTitle(), self, self.KEY, self.bring, self.hide, self.cancel_then_bring(self._stop), self.deleteLater)
        self.clock = QTimer(self, interval=1000, timeout=self._tick)   # (the pill says how long it has run)
        self.clock.start()
        argv = runner.command_line(["-lc", plannotate_tool.install_script(plannotate, terminal)])
        self.proc.start(argv[0], argv[1:])
        self.activity.start()

    def _tick(self):
        self.process.name = f"{self.windowTitle()}: {clock(time.monotonic() - self.activity.began)}"
        self.process.progress(0, 0)   # (a busy bar; this tells the pill the name changed)

    def _read(self):
        text = runner.strip_escapes(bytes(self.proc.readAll()).decode("utf-8", "replace"))
        lines = [runner.settled(line) for line in text.rstrip().split("\n")]
        self.log.appendPlainText("\n".join(lines))
        self.activity.saw(runner.latest(lines))

    def _stop(self):
        if self.proc.state() == QProcess.NotRunning:
            self.accept()
        else:
            if self.process is not None:
                self.process.mark_cancelled()
            self.proc.kill()

    def _finished(self, code, *_):
        if self.proc.state() != QProcess.NotRunning or self.process is None:   # (finished and errorOccurred both end here)
            return
        self.clock.stop()
        self.activity.stop()
        self.log.appendPlainText("\nDone." if code == 0 else f"\nStopped or failed (exit code {code}): the lines above say why. "
                                 "It is safe to run the install again.")
        self.button.setText("Close")
        self.hide_button.hide()
        self.ok = code == 0
        plannotate_tool.forget()   # (what is installed has changed, whatever the window shows)
        process, self.process = self.process, None
        self.ended.emit()
        process.finish("done" if self.ok else "failed", self.bring)   # (hidden: the log comes back when the pill is clicked)


def start_install(parent, **what):
    """Install window: a new one for `what` (InstallDialog's options), shown; or, when an install runs (or waits behind its pill), that
    one's window, and None. `parent` is any widget: the dialog is a child of its window, so closing a pane or a file leaves it running."""
    if show_running(InstallDialog.KEY):
        return None
    dialog = InstallDialog(parent.window(), **what)
    dialog.show()
    return dialog


INSTALL_QUESTION = (
    "Install pLannotate, the plasmid annotator of the Barrick lab (McGuffie & Barrick, Nucleic Acids Res 2021, doi:10.1093/nar/gkab374), beside DNAtelier?\n\n"
    "It is a separate tool: it goes into its own conda environment ('dnatelier-plannotate') {where}, with its databases and the programs it "
    "uses (BLAST+, DIAMOND, Infernal). That downloads about 250 MB of databases and several hundred MB of programs, and takes a few "
    "minutes. DNAtelier then lists what it finds beside its own Features Database, each marked with who found it.")


class DetectDialog(ToolDialog):
    def __init__(self, parent, editor):
        super().__init__(parent)
        self.editor, self.hits = editor, []
        self.others = {}   # multi-record file: record name -> its Editor (the other chromosomes are searched too)
        self.columns = HIT_COLUMNS + (["Record"] if editor.multi_genbank else [])
        self.table = HitTable(self.columns, HIT_FILTERED + (["Record"] if editor.multi_genbank else []))
        self.table.currentCellChanged.connect(lambda row, *_: self._select(self.table.data_row(row)))
        self.info = QLabel(wordWrap=True)   # (wrapped: the right half must be able to shrink to half the window)
        self.credit = QLabel(openExternalLinks=True, wordWrap=True)   # who made pLannotate, with the paper's DOI, while its features are listed (wrapped: never widens the pane)
        self.credit.setStyleSheet('color: gray')
        self.credit.hide()
        self.add_button = add = QPushButton("Add Ticked Features", clicked=self.add)
        self.table.itemChanged.connect(self._can_add)   # (a tick)
        import db_tabs
        library = QPushButton("Sources")   # a push button with a menu: its arrow has room of its own (a tool button drew it over the text)
        library.setToolTip("Which sources of the Features Database are looked for (Databases → Features Database lists them)")
        library.setMenu(db_tabs.sources_menu(library))
        self.install = QPushButton("Install pLannotate…", clicked=self.install_plannotate)   # shown only while it is not installed
        self.install.setToolTip("Also search with pLannotate (Barrick lab), a separate tool installed once in WSL; its features are listed here too")
        self.install.hide()
        row = button_style.action_bar(self.info, self.install, library, final=add)
        # Half and half: the sequence on the left (a click on a feature selects where it would be annotated, and this view goes
        # there), the features found on the right.
        from sequence_view import SequenceView
        self.view = SequenceView(editor)
        found = QWidget()
        right = QVBoxLayout(found)
        right.setContentsMargins(0, 0, 0, 0)
        right.addWidget(self.table)
        right.addWidget(self.credit)
        right.addLayout(row)
        split = QSplitter()
        split.setChildrenCollapsible(False)
        split.addWidget(self.view)
        split.addWidget(found)
        split.setStretchFactor(0, 1)
        split.setStretchFactor(1, 1)
        split.setSizes([10000, 10000])   # (equal halves: before it is shown, the splitter keeps the ratio)
        layout = QVBoxLayout(self)
        layout.addWidget(split)
        no_auto_default(self)   # Enter does not add every ticked feature
        # A bound method (not a lambda): Qt drops the connection when this dialog is deleted.
        tool_settings.notifier.changed.connect(self._settings_changed)
        parts_library.notifier.changed.connect(self._library_changed)
        self.refresh()

    def _library_changed(self):
        """A source was switched on / off, or features were added: what is found changes."""
        if self.isVisible():
            self.refresh()
        else:
            self.stale = True

    def _settings_changed(self, tool):
        if tool == TOOL:
            self.refresh()

    def refresh(self):
        # (the search, every part of every source against the sequence, in a thread behind a busy dialog if it takes a while)
        busy = lambda work: run_busy(self, "Detecting features…", work)
        self.hits, plannotate = detect_all(self.editor, run=busy)   # (this sequence only: pLannotate is not run on the file's other records)
        self.install.setVisible(plannotate.name == "missing")
        for h in self.hits:
            h.record = None
        if self.editor.multi_genbank:   # the same tool, run on each other record in turn
            self.others = dict(multigb.sibling_editors(self.editor))
            for name, other in self.others.items():
                found = detect(other, run=busy)
                for h in found:
                    h.record = name
                self.hits += found
        def cells(h):
            length = (self.others[h.record] if h.record else self.editor).length
            texts, keys = hit_cells(h, length)
            keys[2] = (h.record or "", h.start, h.end)   # (sorted by record first)
            return texts + ([h.record or self.editor.fasta_record] if self.editor.multi_genbank else []), keys
        ticked = default_choice(self.hits)
        self.table.fill(self.hits, cells, ticked, hit_tip)
        self._can_add()
        new = sum(map(_is_new, ticked))
        fragments = sum(is_fragment(h) and _is_new(h) for h in self.hits)
        other_way = sum(h.reversed is not None for h in self.hits)
        differently = sum(h.update is not None for h in self.hits)
        by = {o: sum(h.origin == o for h in self.hits) for o in (OWN, THEIRS, BOTH)}
        who = f" ({by[OWN]} by DNAtelier, {by[THEIRS]} by pLannotate, {by[BOTH]} by both)" if plannotate.name == "ran" else ""
        problem = {"missing": " pLannotate is not installed.", "error": f" pLannotate: {plannotate.text}"}.get(plannotate.name, "")
        turns = f" {other_way} annotated the other way (Add turns the ticked ones round)." if other_way else ""
        loose = f", {plural(fragments, 'fragment')} (not ticked)" if fragments else ""
        updates = f" {differently} annotated differently (Add replaces the ticked ones, keeping your name and notes in a note)." if differently else ""
        button_style.set_status(self.info, f"{plural(len(self.hits), 'feature')} found{who}, {new} not annotated yet (ticked){loose}.{turns}{updates}{problem}",
                                "bad" if plannotate.name == "error" else None)
        self.credit.setVisible(plannotate.name == "ran")
        self.credit.setText(f"pLannotate features: {plannotate_tool.CITATION} <a href='https://doi.org/{plannotate_tool.DOI}'>doi:{plannotate_tool.DOI}</a>")

    def install_plannotate(self):
        if show_running(InstallDialog.KEY):   # (an install is under way: its window, not a second question)
            return
        where = "inside WSL" if runner.use_wsl() else "(conda)"
        if QMessageBox.question(self, "Install pLannotate", INSTALL_QUESTION.format(where=where), QMessageBox.Yes | QMessageBox.No,
                                QMessageBox.No) != QMessageBox.Yes:
            return
        dialog = start_install(self)
        if dialog is not None:
            dialog.ended.connect(lambda: shiboken6.isValid(self) and self.refresh())   # (the pane may be closed meanwhile)

    def _select(self, i):
        if 0 <= i < len(self.hits) and not self.hits[i].record:   # (a hit on another record is not on this sequence)
            h = self.hits[i]
            ed = self.editor
            ed.select(h.start, h.end if ed.circular else min(h.end, ed.length))   # (a part through the origin of a circle: one selection that passes it)
            ed.reveal.emit(h.start)

    def _can_add(self):
        button_style.set_ready(self.add_button, bool(self.table.ticked()), "Tick a feature first")

    def add(self):
        chosen = self.table.ticked()
        here = [h for h in chosen if not h.record]
        away = {}
        for h in chosen:
            if h.record:
                away.setdefault(h.record, []).append(h)
        count = sum(map(len, away.values()))
        if away and QMessageBox.question(   # No by default: what is written there cannot be undone
                self, "Other Sequences of the File",
                f"{plural(count, 'ticked feature')} {'is' if count == 1 else 'are'} on other sequences of {self.editor.path.name} "
                f"({', '.join(away)}). They are written straight into the file (no undo). Continue?",
                QMessageBox.Yes | QMessageBox.No, QMessageBox.No) != QMessageBox.Yes:
            return
        apply_hits(self.editor, here)
        for name, hits in away.items():
            other = self.others[name]
            apply_hits(other, hits)
            try:
                multigb.save_record_of(other)
            except OSError as e:   # (the file is open elsewhere, the disk is full: said, and the other sequences are still tried)
                QMessageBox.critical(self, "Save Failed", f"{name} of {self.editor.path}\n\n{e}")
        if away:
            multigb.forget_siblings(self.editor)
        if chosen:
            self.refresh()
