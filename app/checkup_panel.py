"""The Plasmid Checkup pane: the four phases of checkup_phases.py one after the other on a temporary copy of the document.

The pane opens running nothing. Run Checkup starts a working copy (a copy in memory of the bases and features) and shows phase 1, Annotate, as
a table of rows to tick; confirming it applies the ticked rows to the copy and shows phase 2, Find Elements; confirming that shows the units and
the verdicts (phase 3) and the plasmid checks (phase 4) under it, with Add to Document, which writes every accepted change in one undo step. A
confirmed phase folds to one line (its fold button shows it again, read-only). The map and the sequence beside it draw the working copy as it is
(what is accepted and what is ticked and still pending: Editor.set_overlay); nothing is in the document until Add to Document, and closing the
pane, or answering Yes to "Cancel the Plasmid Checkup?" when the file, the record or the file's tab changes, throws the copy away. The pane does
not follow edits made meanwhile: there is no lock, and no refresh that would replace what the user is choosing.
"""
from contextlib import contextmanager

from PySide6.QtCore import QSignalBlocker, Qt, QTimer
from PySide6.QtGui import QColor, QFont, QFontMetrics, QGuiApplication, QKeySequence
from PySide6.QtWidgets import (
    QAbstractItemView, QCheckBox, QFrame, QHBoxLayout, QLabel, QMessageBox, QPushButton, QScrollArea, QTableWidget, QToolButton,
    QTreeWidget, QTreeWidgetItem, QVBoxLayout, QWidget,
)

import annotation
import button_style
import checkup as C
import checkup_phases as PH
import plannotate_tool
from checkup import POLYA, ORIGIN, element_feature, unit_extent, unit_feature, unit_label
from data_table import DataTable
from hit_table import HIT_COLUMNS, HIT_FILTERED, HitTable, freeze, hit_cells, hit_tip, location_text
from tools import ToolDialog, empty_hint
from uikit import fit_columns, plural, run_busy
import units

SMALL = 0.88   # the panel's text, relative to the application font: the tables are dense
TEMPORARY = ("note", "temporary (Plasmid Checkup)")
KIND_WORDS = {POLYA: "polyA signal", ORIGIN: "origin"}   # the element types as a biologist writes them (the tables only)
INTRO = ("The checkup reads the construct in four phases on a temporary copy of the file: 1 Annotate, 2 Find Elements, then the verdicts and the "
         "plasmid checks. You choose what each phase applies; the map and the sequence beside this pane show the copy as it goes. Nothing reaches "
         "the document until Add to Document. Press Run Checkup to start.")
CANCEL_QUESTION = "Cancel the Plasmid Checkup?"


def small_font(widget, scale=SMALL):
    font = QFont(widget.font())
    font.setPointSizeF(max(6.5, font.pointSizeF() * scale))
    return font


def _compact(view):
    """Dense rows and columns: a smaller font, one line per row, columns as wide as their content (the last one takes the rest), small headers."""
    view.setFont(small_font(view))
    view.setWordWrap(False)
    view.setTextElideMode(Qt.ElideRight)
    view.setEditTriggers(QAbstractItemView.NoEditTriggers)
    view.setSelectionBehavior(QAbstractItemView.SelectRows)
    view.setStyleSheet("QTableView::item, QTreeView::item { padding: 0px 3px; }")
    header = view.header() if isinstance(view, QTreeWidget) else view.horizontalHeader()
    header.setFont(small_font(view, SMALL * 0.95))
    header.setMinimumSectionSize(24)
    header.setStretchLastSection(True)
    if isinstance(view, QTableWidget):
        view.verticalHeader().hide()
        view.verticalHeader().setDefaultSectionSize(QFontMetrics(view.font()).height() + 3)
    return view


def _fit(view, stretch, cap=260):
    """Columns as wide as what they hold, the descriptive column `stretch` taking the room left; rows stay dense."""
    fit_columns(view, stretch=stretch, cap=cap)
    if isinstance(view, QTableWidget):
        view.verticalHeader().setDefaultSectionSize(QFontMetrics(view.font()).height() + 3)


def _table(columns, filtered=()):
    return _compact(DataTable(columns, filtered=filtered))


def _height(view, rows, most=9):
    """The room of a table in the column of boxes: its header and up to `most` rows (a table inside a scrolling column has no room of its own
    to take), at least two so an empty hint reads."""
    row = QFontMetrics(view.font()).height() + 3
    head = max(view.horizontalHeader().height(), QFontMetrics(view.font()).height() + 14)
    view.setFixedHeight(head + row * max(2, min(rows, most)) + 8)


class UnitsTree(QTreeWidget):
    """The units tree. Its columns are measured on every row, the CDSs under the units too: fit_columns measures a tree's top-level rows only, and
    the verdicts, which are on the CDS rows, were cut to "Not ex…". Ctrl+C copies the current row."""

    def sizeHintForColumn(self, column):
        items, widest = [(self.topLevelItem(i), 1) for i in range(self.topLevelItemCount())], 0
        while items:
            item, depth = items.pop()
            font = item.data(column, Qt.FontRole) or self.font()
            indent = depth * self.indentation() if column == 0 else 0
            widest = max(widest, QFontMetrics(font).horizontalAdvance(item.text(column)) + indent + 14)
            items += [(item.child(j), depth + 1) for j in range(item.childCount())]
        return widest

    def keyPressEvent(self, event):
        item = self.currentItem()
        if event.matches(QKeySequence.Copy) and item is not None:
            QGuiApplication.clipboard().setText("\t".join(item.text(c) for c in range(self.columnCount())))
            return
        super().keyPressEvent(event)


def spans(s, e, n):
    """[(start, end)] of the bases s..e of a sequence of n (two pieces across the origin), as Editor.set_overlay takes them."""
    s %= n
    return [(s, s + (e - s))] if s + (e - s) <= n else [(s, n), (0, s + (e - s) - n)]


def clear_overlay(editor):
    try:
        editor.set_overlay(C.TOOL, [])
    except RuntimeError:   # the window is closing and the editor's Qt side is already gone: nothing left to clear
        pass


class PhaseBox(QFrame):
    """One phase: its title, its table and its button. Confirmed, it folds to one line (the summary of what it applied); the fold button on the left
    opens it again, read-only."""

    def __init__(self, title, body, button=None, note=None):
        super().__init__()
        self.setFrameShape(QFrame.StyledPanel)
        self.fold = QToolButton(autoRaise=True, text="▸", toolTip="Show or hide this phase")
        self.fold.clicked.connect(lambda: self.set_open(not self.content.isVisible()))
        self.fold.hide()
        self.title, self.summary = QLabel(f"<b>{title}</b>"), QLabel()
        self.title.setFont(small_font(self.title, 1.0))
        self.summary.setFont(small_font(self.summary))
        self.summary.hide()
        head = QHBoxLayout()
        head.addWidget(self.fold)
        head.addWidget(self.title)
        head.addWidget(self.summary, 1)
        self.content = QWidget()
        inner = QVBoxLayout(self.content)
        inner.setContentsMargins(0, 0, 0, 0)
        inner.setSpacing(2)
        inner.addWidget(body)
        self.note = note
        self.button = button
        if button is not None:
            inner.addLayout(button_style.action_bar(note, final=button))
        elif note is not None:
            inner.addWidget(note)
        outer = QVBoxLayout(self)
        outer.setContentsMargins(4, 2, 4, 3)
        outer.setSpacing(1)
        outer.addLayout(head)
        outer.addWidget(self.content)

    def set_open(self, on):
        self.content.setVisible(on)
        self.fold.setText("▾" if on else "▸")

    def confirm(self, summary):
        """Applied: the button goes, the box folds to `summary`."""
        if self.button is not None:
            self.button.hide()
        self.summary.setText("·  " + summary)
        self.summary.show()
        self.fold.show()
        self.set_open(False)


class CheckupPanel(ToolDialog):
    """A pane like any other, opened in a tab of its own (workspace.TAB_TOOLS) beside the document's map and sequence, Map over Sequence in the right
    40 % (workspace.COMPANIONS). It runs nothing when it opens: Run Checkup starts the phases, see the module's text.

    Attributes: `copy` (the working copy, None before Run Checkup), `phases` (the proposals of phases 1 and 2), `boxes` (one PhaseBox per phase
    shown), `result` (phases 3 and 4's answer, once phase 2 is confirmed), `finished` (Add to Document was done)."""
    follows_primers = False
    ORIGIN_COLUMNS = ["Origin", "Location", "Replicates in", "Copies", "Notes"]
    ELEMENT_COLUMNS = ["Element", "Type", "Location", "Details"]
    NONE = "Not transcribed"

    def __init__(self, parent, editor):
        super().__init__(parent)
        self.editor = editor
        self.copy, self.phases, self.boxes, self.result, self.finished = None, [], [], None, False
        self.info = QLabel(INTRO, wordWrap=True)
        self.info.setFont(small_font(self.info))
        self.run_button = QPushButton("Run Checkup", clicked=self.run_checkup,
                                      toolTip="Start the checkup on a temporary copy of the file: nothing is written to the document until Add to Document. "
                                              "Pressed again, it starts over.")
        top = button_style.run_row(run=self.run_button)
        top.insertWidget(0, self.info, 1)
        self.column = QVBoxLayout()
        self.column.setSpacing(4)
        self.column.setContentsMargins(0, 0, 0, 0)
        holder = QWidget()
        lay = QVBoxLayout(holder)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addLayout(self.column)
        lay.addStretch(1)
        self.scroll = QScrollArea(widgetResizable=True, frameShape=QFrame.NoFrame)
        self.scroll.setWidget(holder)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(4, 4, 4, 4)
        layout.setSpacing(3)
        layout.addLayout(top)
        layout.addWidget(self.scroll, 1)
        # The temporary features go with the panel (closed pane, closed window). A lambda holding the editor only:
        # by the time `destroyed` fires the panel's Python side may be gone.
        self.destroyed.connect(lambda *_: clear_overlay(editor))
        self.added = None   # (undo steps after Add to Document, its history entry, its note): Undo and Redo of that step change the note, never the finished run
        editor.changed.connect(self._history_moved)

    # ---- the pane's life -----------------------------------------------------------------------------------------------
    def embed(self, on_accept=None):
        """In a workspace pane. Unlike the other tools it does not follow the document: no refresh after an edit, which would replace what is being chosen."""
        self.embedded, self.on_accept = True, on_accept
        self.setWindowFlags(Qt.Widget)
        return self

    @property
    def in_progress(self):
        """A run was started and neither added to the document nor cancelled: leaving the file would throw it away."""
        return self.copy is not None and not self.finished

    def cancel(self):
        """Throw the working copy away: the pane is as it was before Run Checkup."""
        self._clear()
        self.copy, self.phases, self.result, self.finished = None, [], None, False
        clear_overlay(self.editor)
        self.info.setText(INTRO)

    def showEvent(self, event):
        super().showEvent(event)
        self._overlay()

    def hideEvent(self, event):
        clear_overlay(self.editor)   # another tab is shown: the views there show the document as it is
        super().hideEvent(event)

    def _clear(self):
        for box in self.boxes:
            self.column.removeWidget(box)
            box.setParent(None)
            box.deleteLater()
        self.boxes = []

    def _add_box(self, box):
        self.boxes.append(box)
        self.column.addWidget(box)
        QTimer.singleShot(0, lambda: self.scroll.ensureWidgetVisible(box))   # (once the box has its size)
        return box

    @contextmanager
    def _guard(self, step):
        """A phase that raises leaves the pane as it was before Run Checkup (no copy, no half-built boxes), says why in a dialog, and Run Checkup starts again."""
        try:
            yield
        except Exception as e:   # (a bug or a tool that failed: the pane must not stay on a phase that cannot go on)
            self.cancel()
            reason = str(e) or type(e).__name__
            self.info.setText(f"{step} failed: {reason}. Press Run Checkup to start again.")
            QMessageBox.critical(self, "Plasmid Checkup", f"{step} failed.\n\n{reason}")

    def _busy(self):
        return lambda work: run_busy(self, "Searching with pLannotate…", work)   # (pLannotate runs a while, in WSL; its call only, on this thread)

    # ---- the phases ----------------------------------------------------------------------------------------------------
    def run_checkup(self):
        """Start (or start over): a new working copy and phase 1."""
        with self._guard("Phase 1"):
            self._clear()
            self.copy, self.phases, self.result, self.finished = PH.WorkingCopy(self.editor), [], None, False
            self.info.setText("Phase 1 of 4: choose what the auto-annotation adds or updates.")
            self.run_button.setText("Run Checkup")
            self._show_annotate(PH.annotate(self.copy, self._busy()))
            self._overlay()

    def _hit_table(self, proposal):
        table = HitTable(HIT_COLUMNS, HIT_FILTERED)
        _compact(table)
        n = self.copy.length
        table.fill(proposal.rows, lambda h: hit_cells(h, n), proposal.ticked, hit_tip)
        _fit(table, len(HIT_COLUMNS) - 1)
        _height(table, len(proposal.rows))
        table.currentCellChanged.connect(lambda row, *_: self._select_hit(proposal, table.data_row(row)))
        table.itemChanged.connect(lambda *_: self._overlay())
        return table

    def _show_annotate(self, one):
        self.phases = [one]
        self.hit_table = table = self._hit_table(one)
        state = one.plannotate
        said = {"missing": f"pLannotate was not used: {state.text}", "error": f"pLannotate was not used: {state.text}",
                "off": "pLannotate is off (Settings > Plasmid Checkup)."}.get(state.name, "")
        credit = (f" pLannotate features: {plannotate_tool.CITATION} doi:{plannotate_tool.DOI}" if state.name == "ran" else "")
        found = f"{plural(len(one.rows), 'row')}, {len(one.ticked)} ticked." if one.rows else "Nothing found to add or update."
        note = QLabel(f"{found} {said}{credit}".strip(), wordWrap=True)
        note.setFont(small_font(note))
        button = QPushButton("Apply Ticked and Continue", clicked=self.confirm_annotate,
                             toolTip="Apply the ticked rows to the temporary copy (not to the document) and go on to phase 2")
        box = PhaseBox("1  Annotate: what the Features Database and pLannotate find", table, button, note)
        self.annotate_box = self._add_box(box)

    def confirm_annotate(self):
        with self._guard("Phase 2"):
            chosen = self.hit_table.ticked()
            skipped = len(annotation.one_per_feature(chosen)[1])
            added, turned, updated = PH.apply_annotation(self.copy, chosen)
            freeze(self.hit_table)
            parts = [f"{added} added" if added else "", f"{updated} updated" if updated else "", f"{turned} turned round" if turned else "",
                     f"{skipped} skipped (a better hit for the same feature is applied)" if skipped else ""]
            self.annotate_box.confirm("applied: " + (", ".join(p for p in parts if p) or "nothing"))
            self.phases[0].applied = (added, turned, updated)
            self.info.setText("Phase 2 of 4: choose the promoters, terminators and RBS the motifs find.")
            self._show_elements(PH.find_elements(self.copy))
            self._overlay()

    def _show_elements(self, two):
        self.phases.append(two)
        self.element_table = table = _table(self.ELEMENT_COLUMNS, ["Type"])
        n = self.copy.length
        with table.refilling(len(two.rows)):
            for i, el in enumerate(two.rows):
                for col, v in enumerate([el.label, KIND_WORDS.get(el.kind, el.kind), location_text(el.start, el.end, el.strand, n), el.detail]):
                    item = table.put(i, col, v, tip=v)
                    if col == 0:
                        item.setFlags(item.flags() | Qt.ItemIsUserCheckable)
                        item.setCheckState(Qt.Checked if any(el is x for x in two.ticked) else Qt.Unchecked)
        _fit(table, self.ELEMENT_COLUMNS.index("Details"))
        _height(table, len(two.rows))
        table.currentCellChanged.connect(lambda row, *_: self._select_element(two, table.data_row(row)))
        table.itemChanged.connect(self._element_ticks)
        found = (f"{plural(len(two.rows), 'element')}, all ticked." if two.rows else "No element predicted.") + (f" {two.note}" if two.note else "")
        note = QLabel(found, wordWrap=True)
        note.setFont(small_font(note))
        button = QPushButton("Apply Ticked and Continue", clicked=self.confirm_elements,
                             toolTip="Apply the ticked elements to the temporary copy (not to the document) and show the verdicts")
        self.element_box = self._add_box(PhaseBox("2  Find Elements: promoters, terminators and RBS from their motifs", table, button, note))

    def _ticked_elements(self):
        table, rows = self.element_table, self.phases[1].rows
        return [rows[table.data_row(r)] for r in range(table.rowCount()) if table.item(r, 0).checkState() == Qt.Checked]

    def _element_ticks(self, *_):
        """A tick in phase 2. A predicted RBS stands only while a promoter reaches its CDS (PH.supported): one that lost it is unticked and cannot be
        ticked, until the promoter is ticked again (then it is ticked as at the start)."""
        table, rows = self.element_table, self.phases[1].rows
        rbs = [el for el in rows if el.kind == C.RBS]
        live = {id(el) for el in PH.supported(self.copy, [el for el in self._ticked_elements() if el.kind != C.RBS] + rbs)}
        with QSignalBlocker(table):
            for r in range(table.rowCount()):
                el, item = rows[table.data_row(r)], table.item(r, 0)
                if el.kind == C.RBS and (id(el) in live) != bool(item.flags() & Qt.ItemIsUserCheckable):
                    item.setFlags(item.flags() ^ Qt.ItemIsUserCheckable)
                    item.setCheckState(Qt.Checked if id(el) in live else Qt.Unchecked)
                    item.setToolTip(el.label if id(el) in live else "Predicted for a promoter that is not ticked: tick the promoter to use it")
        self._overlay()

    def confirm_elements(self):
        with self._guard("Phases 3 and 4"):
            count = PH.apply_elements(self.copy, self._ticked_elements())
            freeze(self.element_table)
            self.phases[1].applied = count
            self.element_box.confirm(f"applied: {plural(count, 'element')}" if count else "applied: nothing")
            self.info.setText("Phases 3 and 4: the verdicts and the plasmid checks, read from the copy.")
            first, copy = self.phases[0], self.copy
            self.result = run_busy(self, "Checking the plasmid…", lambda: PH.conclude(copy, first))
            self._show_verdicts(self.result)
            self._show_checks(self.result)
            self._overlay()

    def _show_verdicts(self, r):
        n = self.copy.length
        tree = self.units_tree = _compact(UnitsTree())
        tree.setUniformRowHeights(True)
        tree.setIndentation(12)
        tree.setRootIsDecorated(True)
        self._fill_units(r, n)
        rows = 1 + len(r.units) + len(r.cds) + any(c.unit is None for c in r.cds)   # (a header, a row per unit and per CDS, "Not transcribed")
        tree.setFixedHeight(max(150, min(360, 20 * rows)))
        tree.currentItemChanged.connect(self._select_tree)
        _fit(tree, tree.columnCount() - 1, cap=360)
        counts = {v: sum(c.verdict == v for c in r.cds) for v in C.VERDICT_COLORS}
        summary = (f"{len(r.cds)} CDS, each in the cell where it fares best: "
                   + ", ".join(f"{k} {v.lower()}" for v, k in counts.items() if k)) if r.cds else "No CDS annotated"
        hover = " Hover a verdict for its reasons." if r.cds else ""
        note = QLabel(f"{summary} · {plural(len(r.units), 'transcription unit')}.{hover}", wordWrap=True)
        note.setFont(small_font(note))
        self._add_box(PhaseBox("3  Verdicts: transcription units, and whether each CDS they carry is expressed", tree, None, note))

    def _show_checks(self, r):
        body = QWidget()
        lay = QVBoxLayout(body)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(2)
        self.checks_info = QLabel(wordWrap=True, textFormat=Qt.RichText)
        self.checks_info.setFont(small_font(self.checks_info))
        warnings = sum(c.severity == "warning" for c in r.checks)
        head = (f"<b>Plasmid checks</b> (the whole plasmid; none changes a verdict): {plural(warnings, 'warning')}, "
                f"{plural(len(r.checks) - warnings, 'note')}")
        self.checks_info.setText("<br>".join([head] + [
            f"<b>{button_style.status_html(c.text, 'warn')}</b>" if c.severity == "warning" else button_style.status_html(c.text, "info")
            for c in r.checks]))
        self.checks_info.setVisible(bool(r.checks))
        lay.addWidget(self.checks_info)
        n = self.copy.length
        self.origin_table = _table(self.ORIGIN_COLUMNS, ["Replicates in", "Copies"])
        with self.origin_table.refilling(len(r.origins)):
            for i, o in enumerate(r.origins):
                el = o.element
                name = el.label if o.name == el.label else f"{el.label} ({o.name})"
                for col, v in enumerate([name, location_text(el.start, el.end, 1, n), o.host, o.copies, o.note]):
                    self.origin_table.put(i, col, v, tip=v)
        _fit(self.origin_table, self.ORIGIN_COLUMNS.index("Notes"))
        _height(self.origin_table, len(r.origins), 4)
        self.origin_table.currentCellChanged.connect(lambda row, *_: self._select_origin(self.origin_table.data_row(row)))
        genes = C.selection_genes(r.cds, r.hosts)
        self.selection_table = _table(["Selection gene", "Drug"] + list(r.hosts))
        with self.selection_table.refilling(len(genes)):
            for i, g in enumerate(genes):
                for col, v in enumerate([g.name, g.drug] + [g.verdicts.get(h, "–") for h in r.hosts]):
                    item = self.selection_table.put(i, col, v, tip=v)
                    if col >= 2 and v in C.VERDICT_COLORS:
                        item.setForeground(QColor(C.VERDICT_COLORS[v]))
        _fit(self.selection_table, 1)
        _height(self.selection_table, len(genes), 4)
        # what an empty table means
        self.hints = [empty_hint(self.origin_table, "No replication origin found."),
                      empty_hint(self.selection_table, "No selection gene recognised (it is recognised from a list of gene and product names).")]
        for title, table in (("Replication origins", self.origin_table), ("Selection genes (a cell is only said to select where the gene is Expressed or Likely)",
                                                                           self.selection_table)):
            name = QLabel(title)
            name.setFont(small_font(name))
            lay.addWidget(name)
            lay.addWidget(table)
        self.units_box = QCheckBox("Also add each transcription unit as an mRNA feature", toolTip="Written with the rest by Add to Document (off: the units are only drawn)")
        self.units_box.setFont(small_font(self.units_box))
        lay.addWidget(self.units_box)
        self.add_button = QPushButton("Add to Document", clicked=self.add_to_document,
                                      toolTip="Write everything accepted in phases 1 and 2 (and the units, if ticked) to the document: one step of Undo")
        note = QLabel(wordWrap=True)
        note.setFont(small_font(note))
        self.add_note = note
        self.units_box.toggled.connect(self._can_add)
        self._can_add()
        self._add_box(PhaseBox("4  Plasmid checks, origins and selection genes", body, self.add_button, note))

    def _can_add(self, *_):
        """Add to Document has something to write: a change the phases accepted, or the units when their box is ticked."""
        if self.finished:
            return
        ok = bool(self.copy.changes or (self.units_box.isChecked() and self.result.units))
        button_style.set_ready(self.add_button, ok, "Nothing to add")
        self.add_note.setText("Nothing is in the document yet." if ok else "Nothing to add: no change was accepted in phases 1 and 2"
                              + (" (tick the box above to add the transcription units)." if self.result.units else "."))

    def _history_moved(self):
        if self.finished and self.added:
            steps, entry, note = self.added
            undo = self.editor.doc.history()[0]
            # (the step is in the history when it is still at its place: a new edit after an Undo makes the stack as long again)
            self.add_note.setText(note if len(undo) >= steps and undo[steps - 1] == entry else
                                  "Added to the document. Undo took the changes back: press Run Checkup to run again.")

    def add_to_document(self):
        """Every accepted change (and the units, if ticked) in the document as ONE undo step; the copy is finished with."""
        if self.copy is None or self.finished:
            return
        changes = list(self.copy.changes)
        if self.units_box.isChecked():
            changes += [(None, unit_feature(u, self.copy.length)) for u in self.result.units]
        if not changes:
            return
        self.editor.edit_features(changes)
        self.finished = True
        clear_overlay(self.editor)
        self.add_button.setEnabled(False)
        note = f"Added to the document: {plural(len(changes), 'change')} in one step (Edit > Undo takes them back). Run Checkup starts again."
        self.add_note.setText(note)
        undo = self.editor.doc.history()[0]
        self.added = len(undo), undo[-1], note
        self.info.setText("Done: the changes are in the document.")

    # ---- the units tree -------------------------------------------------------------------------------------------------
    def _fill_units(self, r, n):
        """One row per unit (sorted by position), its CDSs under it; the CDSs no unit carries under "Not transcribed"."""
        tree = self.units_tree
        tree.clear()
        tree.setColumnCount(3 + len(r.hosts))
        tree.setHeaderLabels(["Unit / CDS", "Location"] + list(r.hosts) + ["Notes"])
        header = tree.headerItem()
        header.setToolTip(0, "A transcription unit (bold): its promoter → what ends it. Under it, the CDSs it carries.")
        for col, h in enumerate(r.hosts, start=2):
            header.setToolTip(col, f"Is the CDS expressed in {h.lower()}? Expressed, Likely, Unlikely or Not expressed. "
                                   "Hover a verdict for its reasons.")
        header.setToolTip(len(r.hosts) + 2, "A unit: how it ends and what its promoter needs. A CDS: the reasons for its "
                                            "verdict, most important first.")
        bold = QFont(tree.font())
        bold.setBold(True)

        def cds_item(parent, c):
            f = c.feature
            s, e = units.extent(f, n, self.copy.circular)
            verdicts = [c.hosts[h].verdict for h in r.hosts]
            item = QTreeWidgetItem(parent, [f.label, location_text(s, e, f.strand or 1, n)] + verdicts + ["; ".join(c.reasons)])
            item.setData(0, Qt.UserRole, ("cds", f.index))
            tip = "\n\n".join(f"{h}: {c.hosts[h].verdict}\n" + "\n".join(c.hosts[h].reasons) for h in r.hosts)
            for col in range(0, 3 + len(r.hosts)):
                item.setToolTip(col, tip)
            for col, v in enumerate(verdicts, start=2):
                item.setForeground(col, QColor(C.VERDICT_COLORS[v]))
            return item

        placed = set()
        for k, u in sorted(enumerate(r.units), key=lambda ku: unit_extent(ku[1], n)[0]):
            s, e = unit_extent(u, n)
            notes = (f"{u.host} · " if u.eukaryotic else "") + u.ending_detail + (
                f" · {'; '.join(u.notes)}" if u.notes else "") + ("" if u.tss_exact else " · transcription start (+1) estimated")
            item = QTreeWidgetItem(tree, [unit_label(u), f"{location_text(s, e, u.strand, n)}  {e - s:,} bp"] + [""] * len(r.hosts) + [notes])
            item.setData(0, Qt.UserRole, ("unit", k))
            item.setFont(0, bold)
            item.setToolTip(0, item.text(0))
            item.setToolTip(len(r.hosts) + 2, notes)
            for c in r.cds:
                if c.unit is u:
                    cds_item(item, c)
                    placed.add(c.feature.index)
            item.setExpanded(True)
        rest = [c for c in r.cds if c.feature.index not in placed]
        if rest:
            item = QTreeWidgetItem(tree, [self.NONE, "", *([""] * len(r.hosts)), "no promoter reaches these CDSs on their strand"])
            item.setFont(0, bold)
            for c in rest:
                cds_item(item, c)
            item.setExpanded(True)

    # ---- the overlay: the map and the sequence draw the working copy --------------------------------------------------------
    def _pending(self):
        """[(kind, spans, strand, qualifiers)] of the rows ticked in the phase that is open (drawn like the accepted ones)."""
        if self.copy is None:
            return []
        n, out = self.copy.length, []
        if len(self.phases) == 1:
            for h in self.hit_table.ticked():
                out.append((h.kind, spans(h.start, h.end, n), h.strand or 1, [("label", h.name), TEMPORARY]))
        elif len(self.phases) == 2 and self.result is None:
            for el in self._ticked_elements():
                kind, _, quals = element_feature(el, n)
                out.append((kind, spans(el.start, el.end, n), el.strand, quals + [TEMPORARY]))
        return out

    def _overlay(self):
        """The working copy in the document's views: what the phases applied (the added features, the updated ones), what is ticked and pending,
        and, once the verdicts are in, the units."""
        if self.copy is None or self.finished or not self.isVisible():
            clear_overlay(self.editor)
            return
        out, base = [], self.copy.base
        touched = {i for i, _ in self.copy.changes if i is not None}
        for f in self.copy.features:
            if f.index >= base or f.index in touched:
                out.append((f.kind, list(f.spans), f.strand or 1, list(f.qualifiers) + [TEMPORARY]))
        out += self._pending()
        if self.result is not None:
            for u in self.result.units:
                kind, _, quals = unit_feature(u, self.copy.length)
                out.append((kind, spans(*unit_extent(u, self.copy.length), self.copy.length), u.strand, quals))
        self.editor.set_overlay(C.TOOL, out)

    # ---- selecting in the views ------------------------------------------------------------------------------------------------
    def _show(self, s, e, feature=None):
        """Select [s, e) in the document's views (the feature itself when it is the document's)."""
        n = self.copy.length
        if feature is not None and feature < self.copy.base:
            self.editor.select_feature(feature)
            return
        s, e = s % n, s % n + (e - s)   # (a unit through the origin: `end` past the length, which select takes on a circle)
        self.editor.select(s, e)
        self.editor.reveal.emit(s)

    def _select_hit(self, proposal, i):
        if 0 <= i < len(proposal.rows):
            h = proposal.rows[i]
            self._show(h.start, h.end if self.copy.circular else min(h.end, self.copy.length))

    def _select_element(self, proposal, i):
        if 0 <= i < len(proposal.rows):
            el = proposal.rows[i]
            self._show(el.start, el.end)

    def _select_tree(self, item, _previous=None):
        what = item.data(0, Qt.UserRole) if item is not None else None
        if not what or self.result is None:
            return
        kind, key = what
        if kind == "cds":
            f = next((c.feature for c in self.result.cds if c.feature.index == key), None)
            if f is not None:
                s, e = units.extent(f, self.copy.length, self.copy.circular)
                self._show(s, e, key)
        elif 0 <= key < len(self.result.units):
            self._show(*unit_extent(self.result.units[key], self.copy.length))

    def _select_origin(self, row):
        if self.result and 0 <= row < len(self.result.origins):
            el = self.result.origins[row].element
            self._show(el.start, el.end, feature=el.feature)
