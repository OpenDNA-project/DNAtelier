"""The Protein view's "Match to UniProt" button: pressing it is the consent (the button's tooltip says what is sent), the proteins are looked up
in a worker thread (a progress window with Cancel that says what is being asked), the entries to choose among are offered the entries to choose among one by one, store the matches on the CDS as ONE undo step, and say what was done in a table.
The lookup itself is uniprot_match.py (no window code), which the command line calls too."""
import threading
from html import escape

from PySide6.QtCore import QObject, QTimer, QUrl, Qt, Signal
from PySide6.QtGui import QDesktopServices, QPalette
from PySide6.QtWidgets import (
    QAbstractItemView, QDialog, QDialogButtonBox, QLabel, QMessageBox, QProgressDialog, QPushButton, QVBoxLayout,
)

import button_style
import uniprot_match
from data_table import DataTable
from structure import StructureError
from uikit import fit_columns

TITLE = "Match to UniProt"
SKIP_REST = 2   # what PickDialog returns for "Skip the Rest"
OPEN_TIP = "Click to open this entry on uniprot.org (in your web browser)"


class _Relay(QObject):
    progress = Signal(int, int)    # proteins looked up so far, to look up
    done = Signal(object, object)  # the [Match] (None: cancelled), the error text


def _table(columns):
    table = DataTable(columns, filtered=[c for c in columns if c in ("Status", "Matches File")])
    table.setEditTriggers(QAbstractItemView.NoEditTriggers)
    table.setSelectionBehavior(QAbstractItemView.SelectRows)
    table.setSelectionMode(QAbstractItemView.SingleSelection)
    table.verticalHeader().hide()
    table.setWordWrap(False)
    return table


def _fit(dialog, table, stretch):
    """Each column as wide as its text (at most 320 px: a long organism name is cut, its tooltip has it all), column `stretch` taking the room
    left (fit_columns); and the dialog opens as wide as the columns need, so nothing is cut (at most 90 % of the screen's width)."""
    fit_columns(table, stretch=stretch, fill=True)
    fitter = table._fitter
    screen = dialog.screen().availableGeometry().width() if dialog.screen() else 1200

    def needed():
        widths = [min(fitter.content_width(c), fitter.cap) for c in range(table.columnCount())]
        widths[stretch] = max(widths[stretch], fitter.min_stretch)
        return sum(widths)

    dialog.resize(min(max(needed() + 2 * table.frameWidth() + 56, 560), int(screen * 0.9)), dialog.height())

    def widen():   # (once shown, with the real measures: what the table still lacks is added to the dialog)
        lack = needed() + 2 * table.frameWidth() - table.viewport().width()
        if lack > 0:
            dialog.resize(min(dialog.width() + lack, int(screen * 0.9)), dialog.height())
    dialog.widen = widen


def _put_entry(table, row, first, entry):
    """Write the cells of UniProt `entry` from column `first`: accession (looks like a link), protein, organism, status."""
    link = table.put(row, first, entry.accession, tip=OPEN_TIP)
    font = link.font()
    font.setUnderline(True)
    link.setFont(font)
    link.setForeground(table.palette().color(QPalette.Link))
    table.put(row, first + 1, entry.name or "(no name)", tip=f"<span>{escape(entry.name)}<br>UniProt entry name: {escape(entry.entry_name)}</span>")
    table.put(row, first + 2, entry.species, tip=f"<span>{escape(entry.organism)}</span>")
    table.put(row, first + 3, entry.status)


def _open(entry):
    QDesktopServices.openUrl(QUrl(entry.url))


class _Fitted(QDialog):
    """A dialog around one table fitted by _fit: once it is on screen, and the columns have their real widths, it takes what they lack."""
    widen = None

    def showEvent(self, event):
        super().showEvent(event)
        if self.widen:
            QTimer.singleShot(80, self.widen)


class PickDialog(_Fitted):
    """The entries that match a protein exactly, to pick one from (never a guess), or to leave the CDS without."""

    def __init__(self, parent, name, entries, more=False, organism=""):
        super().__init__(parent)
        self.entries = uniprot_match.ordered(entries, organism)
        self.setWindowTitle(f"{TITLE}: {name}")
        self.resize(940, 400)   # (the width: see _fit)
        n, reviewed = len(entries), sum(e.reviewed for e in entries)
        listed = f" (UniProt has more: the first {n} are listed)" if n >= uniprot_match.LISTED else ""
        if reviewed == n:
            counts = "All of them are reviewed (Swiss-Prot: curated by UniProt's staff)"
        elif reviewed:
            counts = f"{reviewed} of them {'is' if reviewed == 1 else 'are'} reviewed (Swiss-Prot: curated by UniProt's staff)"
        else:
            counts = "None of them is reviewed (all TrEMBL: not checked by UniProt's staff)"
        mine = f" Entries of the file's organism, <i>{escape(organism)}</i>, are marked and listed first." if organism else ""
        label = QLabel(f"<b>{n} UniProt entries have exactly the sequence of {escape(name)}</b>{listed}. {counts}.{mine}<br>"
                       "Nothing says which one is yours: pick one to store on the CDS, or leave it empty.", wordWrap=True)
        self.table = _table(["Accession", "Protein", "Organism", "Status", "Gene", "Length", "Matches File"])
        with self.table.refilling(len(self.entries)):
            for row, e in enumerate(self.entries):
                _put_entry(self.table, row, 0, e)
                self.table.put(row, 4, e.gene)
                self.table.put(row, 5, f"{e.length:,} aa" if e.length else "", right=True)
                self.table.put(row, 6, "✓ same species" if uniprot_match.same_organism(e, organism) else "")
        _fit(self, self.table, 1)
        buttons = QDialogButtonBox()
        self.store = buttons.addButton("Store This Entry", QDialogButtonBox.AcceptRole)
        self.store.setEnabled(False)
        self.open = QPushButton("Open on UniProt", clicked=lambda: _open(self.chosen()), enabled=False,
                                toolTip="Open the selected entry on uniprot.org, in your web browser")
        buttons.addButton(self.open, QDialogButtonBox.ActionRole)
        buttons.addButton("Leave Empty", QDialogButtonBox.RejectRole)
        if more:
            buttons.addButton("Skip the Rest", QDialogButtonBox.DestructiveRole).clicked.connect(lambda: self.done(SKIP_REST))
        button_style.dialog(buttons)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)

        def selected():
            self.store.setEnabled(bool(self.table.selectedItems()))
            self.open.setEnabled(bool(self.table.selectedItems()))
        self.table.itemSelectionChanged.connect(selected)
        self.table.cellClicked.connect(lambda row, column: _open(self.entries[self.table.data_row(row)]) if column == 0 else None)
        self.table.itemDoubleClicked.connect(lambda item: self.accept() if item.column() else None)
        layout = QVBoxLayout(self)
        layout.addWidget(label)
        layout.addWidget(self.table, 1)
        layout.addWidget(buttons)

    def chosen(self):
        return self.entries[self.table.selected_data_rows()[0]]


class ResultDialog(_Fitted):
    """What a press of the button did: sentences, then a table with a row for each CDS."""

    def __init__(self, parent, rows, intro, stored):
        super().__init__(parent)
        self.entries = [m.entry for _, m in rows]
        self.setWindowTitle(TITLE)
        self.resize(900, 230 + 28 * min(len(rows), 12))
        text = "".join(f"<p>{part}</p>" for part in intro)
        if stored:
            text += "<p>Ctrl+Z takes back everything stored here, in one step.</p>"
        label = QLabel(text, wordWrap=True)
        self.table = _table(["CDS", "Result", "Accession", "Protein", "Organism", "Status"])
        with self.table.refilling(len(rows)):
            for row, (t, m) in enumerate(rows):
                self.table.put(row, 0, t.feature.label or "CDS")
                self.table.put(row, 1, m.outcome())
                if m.status == "matched":
                    _put_entry(self.table, row, 2, m.entry)
                elif m.status == "linked":
                    self.table.put(row, 2, m.reason)
        _fit(self, self.table, 3)
        self.table.cellClicked.connect(self._clicked)
        buttons = QDialogButtonBox(QDialogButtonBox.Ok)
        button_style.dialog(buttons)
        buttons.accepted.connect(self.accept)
        layout = QVBoxLayout(self)
        layout.addWidget(label)
        layout.addWidget(self.table, 1)
        layout.addWidget(buttons)

    def _clicked(self, row, column):
        entry = self.entries[self.table.data_row(row)]
        if column == 2 and entry is not None:
            _open(entry)


class Matcher(QObject):
    """One press of the button: `features` are the CDS to match (one for "This Protein"), in `view`'s editor. `then(accession)`: the Domains…
    button's first step: the accession of a match goes to `then` instead of to a window of results (any other outcome is shown as usual)."""

    def __init__(self, view, features, then=None):
        super().__init__(view)
        self.view, self.editor, self.single, self.then = view, view.editor, len(features) == 1, then
        self.items = uniprot_match.targets(self.editor.doc, features)
        self.organism = uniprot_match.source_organism(self.editor.doc)
        self.cancelled, self.bar = False, None

    def start(self):
        search = [t for t in self.items if t.protein and not t.reason and not t.linked]
        ask = {t.protein for t in search}
        if not ask:   # nothing to send: the answer is the reasons
            self._done(uniprot_match.run(self.items), None)
            return
        relay = _Relay(self)
        relay.progress.connect(self._progress)
        relay.done.connect(self._done)
        self.what = (f"the checksum of {search[0].feature.label or 'the protein'}" if len(ask) == 1 else f"the checksums of {len(ask)} proteins")
        self.bar = QProgressDialog(f"Looking up {self.what} at UniProt (only the checksum is sent)…", "Cancel", 0, 0 if len(ask) == 1 else len(ask),
                                   self.view.window())
        self.bar.setWindowTitle(TITLE)
        self.bar.setWindowModality(Qt.WindowModal)
        self.bar.setMinimumDuration(0)
        self.bar.setAutoClose(False)
        self.bar.setAutoReset(False)
        self.bar.canceled.connect(self._cancel)
        self.bar.show()

        def work():
            try:
                matches, error = uniprot_match.run(self.items, self.organism, relay.progress.emit, lambda: self.cancelled), None
            except StructureError as e:
                matches, error = None, str(e)
            except Exception as e:   # a bug must not leave the window locked
                matches, error = None, f"Unexpected error: {e}"
            try:
                relay.done.emit(matches, error)
            except RuntimeError:
                pass   # the window is closing: the relay is already gone
        threading.Thread(target=work, daemon=True).start()

    def _progress(self, done, total):
        if self.bar is not None and total > 1:
            self.bar.setLabelText(f"Looking up {self.what} at UniProt (only the checksums are sent)… protein {done + 1} of {total}")
            self.bar.setValue(done)

    def _cancel(self):
        self.cancelled = True

    def _done(self, matches, error):
        if self.bar is not None:
            self.bar.hide()
            self.bar.deleteLater()
            self.bar = None
        parent = self.view.window()
        if error:
            QMessageBox.warning(parent, TITLE, f"UniProt could not be searched: {error}\n\nNothing was stored.")
        elif matches is None:
            QMessageBox.information(parent, TITLE, "Cancelled: nothing was stored.")
        else:
            self._store(matches)
        self.deleteLater()

    def _store(self, matches):
        parent = self.view.window()
        rows = list(zip(self.items, matches))
        left = sum(m.status == "choose" for _, m in rows)
        for t, m in rows:   # the ambiguous ones, one by one, now that the batch is over
            if m.status == "choose":
                left -= 1
                dialog = PickDialog(parent, t.feature.label or "CDS", m.entries, more=left > 0, organism=self.organism)
                result = dialog.exec()
                if result == QDialog.Accepted:
                    m.status, m.entry = "matched", dialog.chosen()
                elif result == SKIP_REST:
                    break
        changes = uniprot_match.changes(rows)
        shown = self.view.src["feature"] if self.view.src and self.view.src["kind"] == "CDS" else None
        if changes:
            try:
                self.editor.edit_features(changes)   # one undo step
            except (OSError, ValueError) as e:
                QMessageBox.warning(parent, TITLE, f"The cross-references could not be stored: {e}")
                return
            if shown is not None:
                self.editor.select_feature(shown)   # (the edit leaves nothing selected)
        t, m = rows[0]
        if self.then is not None and m.status == "matched" and changes:   # (the accession is on the CDS now: the domains of it)
            self.then(m.entry.accession)
            return
        if self.single and m.status == "matched":
            intro = [f"Stored <b>{escape(m.entry.xref)}</b> on {escape(t.feature.label or 'the CDS')}."]
        else:
            intro = [escape(s) for s in uniprot_match.sentences([m for _, m in rows])]
        ResultDialog(parent, rows, intro, bool(changes)).exec()
