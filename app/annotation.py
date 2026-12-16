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

from PySide6.QtCore import QProcess, QSignalBlocker, Qt, QTimer, Signal
from PySide6.QtWidgets import (
    QAbstractItemView, QDialog, QHBoxLayout, QLabel, QMessageBox, QPlainTextEdit, QPushButton, QSplitter, QVBoxLayout, QWidget,
)

from dnatelier_core import Document, find_parts

import button_style
import genes
import genetic_code
import multigb
import plannotate_tool
import runner
import tool_settings
import units
import wsl
from editor import annotations, site_location
import parts_library
from parts_library import describe, load_parts
from tools import ToolDialog
from data_table import DataTable
from uikit import Activity, HideWhileWorking, Process, clock, find_process, fit_columns, no_auto_default, plural, run_busy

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
                                    reversed=reversed_twin(editor, p.kind, s, e, strand),
                                    covered=already_there(editor, p.kind, s, e, strand, exact=False)))
        hits[-1].known = hits[-1].reversed is None and already_there(editor, p.kind, s, e, strand)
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
    return [SimpleNamespace(name=r["name"] + (" (fragment)" if r["fragment"] else ""), kind=r["kind"], start=r["start"], end=r["end"],
                            strand=r["strand"], identity=r["identity"], protein=r["database"] in PROTEIN_DATABASES,
                            source=f"{plannotate_tool.NAME}: {r['database']}", collection="", organism="", strength="", units="", measured="",
                            origin=THEIRS, also=None, database=r["database"], note=r["note"],
                            reversed=(twin := reversed_twin(editor, r["kind"], r["start"], r["end"], r["strand"])),
                            known=twin is None and already_there(editor, r["kind"], r["start"], r["end"], r["strand"]),
                            covered=already_there(editor, r["kind"], r["start"], r["end"], r["strand"], exact=False)) for r in rows]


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


def detect_all(editor, kinds=None, run=None):
    """(hits, state): detect()'s hits merged with pLannotate's (merge) when the setting is on and pLannotate is installed. `state.text` says
    what happened to pLannotate: not asked for (`state.name` "off"), not installed ("missing"), failed ("error", with the reason), or
    ran ("ran"). `kinds` restricts only the Features Database's search (pLannotate has no such option). `run`: as for detect()."""
    own = detect(editor, kinds, run)
    if not tool_settings.value(TOOL, "use_plannotate"):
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


def already_there(editor, kind, s, e, strand, exact=True):
    """An existing feature covers exactly the bases of this hit (a part that only overlaps one is not annotated: it may be another
    part); with `exact` False, it covers most of them or lies mostly inside them (a shorter annotation of the same thing).
    Strand only matters for coding sequences: origins, terminators and the like are often annotated on either strand."""
    probe = SimpleNamespace(start=s, end=e)
    for f in annotations(editor.doc.features_in(s, e)):   # the file's: hiding one, or a tool's temporary ones, changes nothing
        if f.kind == genes.GENE or (kind == "CDS" and f.strand != strand) or units.is_site(f):   # (a site between two bases covers none)
            continue
        fs, fe = genes.span_of([f], editor.length, editor.circular)
        if (fs, fe) == (s, e) if exact else overlap(probe, SimpleNamespace(start=fs, end=fe)) >= 0.8 * min(e - s, fe - fs):
            return True
    return False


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


def turn_features(target, hits):
    """Turn round the file's feature of each hit that found it the other way (`target`: an Editor, one undo step per feature, or a Document).
    Its name, notes and colour stay."""
    for h in hits:
        f = h.reversed
        target.set_feature(f.index, f.kind, turned(f.location), [tuple(q) for q in f.qualifiers])


def features_for(editor, chosen):
    """Feature tuples for the ticked hits."""
    n = editor.length
    return [(h.kind, site_location(h.start, h.end, h.strand, n), [("label", h.name), ("note", note_for(h))]) for h in chosen]


def default_choice(hits):
    """The hits Add writes unless the user ticks otherwise: the new ones, and those found the other way of a type whose direction
    is its function (TURN_KINDS). The window ticks these; the command line's --add writes them."""
    return [h for h in hits if (h.reversed is None and not h.known) or (h.reversed is not None and h.kind in TURN_KINDS)]


def add_hits(target, chosen):
    """Write the chosen hits into `target` (an Editor, undoable, or a Document): turn round the file's feature of each hit found the
    other way, add the others. Returns (added, turned)."""
    turn = [h for h in chosen if h.reversed is not None]
    fresh = [h for h in chosen if h.reversed is None]
    turn_features(target, turn)   # (first: adding features may renumber them, and these are found by number)
    if fresh:
        target.add_features(features_for(target, fresh))
    return len(fresh), len(turn)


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
        self.hide_button = QPushButton("Hide", clicked=self.hide_work, toolTip="Put this window away: the install goes on, and the status bar has its button")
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
        self.process = Process(self.windowTitle(), self, self.KEY, self.bring, self.hide, self._stop_shown)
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

    def _stop_shown(self):
        """Cancel of the pill: the window comes back to say how it ended (nothing waits behind a cancelled pill)."""
        self._stop()
        self.bring()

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
    running = find_process(InstallDialog.KEY)
    if running is not None:
        running.show()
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
    COLUMNS = ["Name", "Type", "Location", "Identity", "Strength", "Source", "Found by", "In the file"]

    def __init__(self, parent, editor):
        super().__init__(parent)
        self.editor, self.hits = editor, []
        self.others = {}   # multi-record file: record name -> its Editor (the other chromosomes are searched too)
        self.columns = self.COLUMNS + (["Record"] if editor.multi_genbank else [])
        self.table = DataTable(self.columns, filtered=["Type", "Source", "Found by", "In the file"])
        self.table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        fit_columns(self.table, stretch=len(self.columns) - 1, fill=True)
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
        # (signals blocked: each tick written would ask _can_add about a half-filled table; unblocked even if the refill fails)
        ticked = set(map(id, default_choice(self.hits)))
        with QSignalBlocker(self.table), self.table.refilling(len(self.hits)):
            for i, h in enumerate(self.hits):
                length = (self.others[h.record] if h.record else self.editor).length
                loc = f"{h.start + 1:,}–{(h.end - 1) % length + 1:,} {'→' if h.strand > 0 else '←'}"
                ident = f"{h.identity * 100:.0f} %{' (protein)' if h.protein else ''}"
                where = [h.record or self.editor.fasta_record] if self.editor.multi_genbank else []
                keys = {2: (h.record or "", h.start, h.end), 3: h.identity}   # Location and Identity sort by number; the rest by their text
                for c, v in enumerate([h.name, h.kind, loc, ident, h.measured, h.source, h.origin, status(h)] + where):
                    item = self.table.put(i, c, v, key=keys.get(c), right=c == 3)
                    if c == 0:
                        item.setFlags(item.flags() | Qt.ItemIsUserCheckable)
                        item.setCheckState(Qt.Checked if id(h) in ticked else Qt.Unchecked)
                        if h.reversed is not None:
                            item.setToolTip("Annotated in the other direction: ticked, Add turns the file's feature round (its name and notes stay)")
                        elif h.known:
                            item.setToolTip("Already annotated")
                        elif h.origin == BOTH:
                            item.setToolTip(f"Found by both. pLannotate calls it {h.also.name} ({h.also.source.split(': ')[-1]}, {h.also.identity * 100:.0f} % identity).")
        self._can_add()
        new = sum(not h.known and h.reversed is None for h in self.hits)
        other_way = sum(h.reversed is not None for h in self.hits)
        by = {o: sum(h.origin == o for h in self.hits) for o in (OWN, THEIRS, BOTH)}
        who = f" ({by[OWN]} by DNAtelier, {by[THEIRS]} by pLannotate, {by[BOTH]} by both)" if plannotate.name == "ran" else ""
        problem = {"missing": " pLannotate is not installed.", "error": f" pLannotate: {plannotate.text}"}.get(plannotate.name, "")
        turns = f" {other_way} annotated the other way (Add turns the ticked ones round)." if other_way else ""
        button_style.set_status(self.info, f"{plural(len(self.hits), 'feature')} found{who}, {new} not annotated yet (ticked).{turns}{problem}",
                                "bad" if plannotate.name == "error" else None)
        self.credit.setVisible(plannotate.name == "ran")
        self.credit.setText(f"pLannotate features: {plannotate_tool.CITATION} <a href='https://doi.org/{plannotate_tool.DOI}'>doi:{plannotate_tool.DOI}</a>")

    def install_plannotate(self):
        if find_process(InstallDialog.KEY) is not None:   # (an install is under way: its window, not a second question)
            return start_install(self)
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
        ticked = any(self.table.item(r, 0).checkState() == Qt.Checked for r in range(self.table.rowCount()))
        button_style.set_ready(self.add_button, ticked, "Tick a feature first")

    def ticked(self):
        rows = range(self.table.rowCount())
        return [self.hits[self.table.data_row(r)] for r in rows if self.table.item(r, 0).checkState() == Qt.Checked]

    def add(self):
        chosen = self.ticked()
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
        add_hits(self.editor, here)
        for name, hits in away.items():
            other = self.others[name]
            add_hits(other, hits)
            try:
                multigb.save_record_of(other)
            except OSError as e:   # (the file is open elsewhere, the disk is full: said, and the other sequences are still tried)
                QMessageBox.critical(self, "Save Failed", f"{name} of {self.editor.path}\n\n{e}")
        if away:
            multigb.forget_siblings(self.editor)
        if chosen:
            self.refresh()
