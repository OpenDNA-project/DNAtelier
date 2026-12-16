"""The Protein view's "Match to UniProt" button: pressing it is the consent (the button's tooltip says what is sent), the proteins are looked up
in a worker thread (a progress window with Hide and Cancel that says what is being asked), the entries to choose among are offered one by one, store the matches on the CDS as ONE undo step, and say what was done in a table.
The lookup itself is uniprot_match.py (no window code), which the command line calls too."""
import threading
from dataclasses import replace
from html import escape

from PySide6.QtCore import QObject, QTimer, QUrl, Qt, Signal
from PySide6.QtGui import QDesktopServices, QPalette
from PySide6.QtWidgets import (
    QAbstractItemView, QDialog, QDialogButtonBox, QLabel, QLineEdit, QMessageBox, QPushButton, QVBoxLayout,
)

import blast
import button_style
import tool_settings
import uniprot_match
from data_table import DataTable
from structure import StructureError
from uikit import finish_progress, fit_columns, in_background, progress_window

TITLE = "Match to UniProt"
SIMILAR_TITLE = "Find Similar Proteins"
SKIP_REST = 2   # what PickDialog returns for "Skip the Rest"
FIND_SIMILAR = 3   # what ResultDialog returns for "Find Similar Proteins…"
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


def answer(call):
    """(what `call()` returned, None) or (None, the text of the error that stopped it): what a worker thread hands to its window (a service that
    cannot be reached, or a bug: it must not leave the window locked)."""
    try:
        return call(), None
    except StructureError as e:
        return None, str(e)
    except Exception as e:
        return None, f"Unexpected error: {e}"


def _current_cds(editor, index, protein):
    """CDS `index` as it is now, or None when it went or its protein is no longer `protein` (the file was edited while a lookup ran)."""
    f = editor.by_index.get(index)
    return f if f is not None and uniprot_match.query(editor.doc, f)[0] == protein else None


def _ask_email(parent):
    """The contact email address EBI requires, asked once and kept in Settings > Protein: a small window (the text wraps; Search stays off until the address
    looks right). '' if cancelled."""
    dialog = QDialog(parent)
    dialog.setWindowTitle(SIMILAR_TITLE)
    dialog.setMinimumWidth(460)
    label = QLabel("<b>What email address should EMBL-EBI have?</b><br>Its BLAST service requires a contact address with every search; it is used only to reach "
                   "you if a search misbehaves. It is sent to EBI with the protein sequence, and kept in <b>Settings > Protein</b>.", wordWrap=True)
    field = QLineEdit(placeholderText="name@example.org")
    buttons = QDialogButtonBox()
    go = buttons.addButton("Search", QDialogButtonBox.AcceptRole)
    buttons.addButton("Cancel", QDialogButtonBox.RejectRole)
    go.setEnabled(False)
    field.textChanged.connect(lambda text: go.setEnabled(not blast.email_problem(text)))
    button_style.dialog(buttons)
    buttons.accepted.connect(dialog.accept)
    buttons.rejected.connect(dialog.reject)
    layout = QVBoxLayout(dialog)
    layout.addWidget(label)
    layout.addWidget(field)
    layout.addWidget(buttons)
    if dialog.exec() != QDialog.Accepted:
        return ""
    tool_settings.set_value(blast.TOOL, "email", field.text().strip())
    return field.text().strip()


def _fit(dialog, table, stretch):
    """Each column as wide as its text (at most 320 px: a long organism name is cut, its tooltip has it all), column `stretch` taking the room
    left (fit_columns); and the dialog opens as wide as the columns need, so nothing is cut (at most 90 % of the screen's width)."""
    fitter = fit_columns(table, stretch=stretch, fill=True)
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


def _put_entry(table, row, first, entry, status=True):
    """Write the cells of UniProt `entry` from column `first`: accession (looks like a link), protein, organism, and its status (unless `status` is false)."""
    link = table.put(row, first, entry.accession, tip=OPEN_TIP)
    font = link.font()
    font.setUnderline(True)
    link.setFont(font)
    link.setForeground(table.palette().color(QPalette.Link))
    table.put(row, first + 1, entry.name or "(no name)", tip=f"<span>{escape(entry.name)}<br>UniProt entry name: {escape(entry.entry_name)}</span>")
    table.put(row, first + 2, entry.species, tip=f"<span>{escape(entry.organism)}</span>")
    if status:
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


class _Choice(_Fitted):
    """A table of `self.entries` (`self.table`) to pick one from: the store button, Open on UniProt, and a closing button (Escape)."""

    def _finish(self, label, store_text, close_text, skip=False):
        buttons = QDialogButtonBox()
        self.store = buttons.addButton(store_text, QDialogButtonBox.AcceptRole)
        self.open = QPushButton("Open on UniProt", clicked=lambda: _open(self.chosen()), toolTip="Open the selected entry on uniprot.org, in your web browser")
        buttons.addButton(self.open, QDialogButtonBox.ActionRole)
        buttons.addButton(close_text, QDialogButtonBox.RejectRole)
        if skip:
            buttons.addButton("Skip the Rest", QDialogButtonBox.DestructiveRole).clicked.connect(lambda: self.done(SKIP_REST))
        self.store.setEnabled(False)
        self.open.setEnabled(False)
        button_style.dialog(buttons)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)

        def selected():   # (a button needs a row to act on)
            for b in (self.store, self.open):
                b.setEnabled(bool(self.table.selectedItems()))
        self.table.itemSelectionChanged.connect(selected)
        self.table.cellClicked.connect(lambda row, column: _open(self.entries[self.table.data_row(row)]) if column == 0 else None)
        self.table.itemDoubleClicked.connect(lambda item: self.accept() if item.column() else None)
        layout = QVBoxLayout(self)
        layout.addWidget(label)
        layout.addWidget(self.table, 1)
        layout.addWidget(buttons)

    def chosen(self):
        return self.entries[self.table.selected_data_rows()[0]]


class PickDialog(_Choice):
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
        self._finish(label, "Store This Entry", "Leave Empty", skip=more)


class ResultDialog(_Fitted):
    """What a press of the button did: sentences, then a table with a row for each CDS."""

    def __init__(self, parent, rows, intro, stored, similar=False):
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
        if similar:   # (pressing it is the consent: its tooltip says that the sequence is sent)
            buttons.addButton(QPushButton("Find Similar Proteins…", clicked=lambda: self.done(FIND_SIMILAR), toolTip=blast.NOTICE), QDialogButtonBox.ActionRole)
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
        self.what = (f"the checksum of {escape(search[0].feature.label or 'the protein')}" if len(ask) == 1 else f"the checksums of {len(ask)} proteins")
        self.bar = progress_window(self.view.window(), TITLE, f"Looking up {self.what} at UniProt (only the checksum is sent)…", Qt.WindowModal,
                                   name=f"{TITLE}: {search[0].feature.label or 'CDS' if len(ask) == 1 else f'{len(ask)} proteins'}", owner=self.view)
        self.bar.setMaximum(0 if len(ask) == 1 else len(ask))
        self.bar.canceled.connect(self._cancel)
        self.bar.show()

        def work():
            matches, error = answer(lambda: uniprot_match.run(self.items, self.organism, relay.progress.emit, lambda: self.cancelled))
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
        bar, self.bar = self.bar, None
        if bar is None:   # (nothing was asked: the answer is the reasons)
            self._show(matches, error)
            return
        # a window that was hidden keeps the answer behind its pill until it is clicked; else it shows now
        kind = "failed" if error else "choose" if matches and any(m.status == "choose" for m in matches) else "done"
        finish_progress(bar, kind, lambda: self._show(matches, error))

    def _show(self, matches, error):
        parent = self.view.window()
        if error:
            QMessageBox.warning(parent, TITLE, f"UniProt could not be searched: {error}\n\nNothing was stored.")
        elif matches is None:
            QMessageBox.information(parent, TITLE, "Cancelled: nothing was stored.")
        else:
            self._store(matches)
        self.deleteLater()

    def _current(self, rows):
        """`rows` with each matched CDS as it is now: the window can be edited while a lookup runs (hidden), so a CDS whose protein changed or
        went is not written to (skipped, with the reason), and the others are written from their current qualifiers."""
        out = []
        for t, m in rows:
            if m.status != "matched":
                out.append((t, m))
                continue
            f = _current_cds(self.editor, t.feature.index, t.protein)
            out.append((replace(t, feature=f), m) if f is not None else (t, uniprot_match.Match("skipped", reason="the CDS changed while it was looked up")))
        return out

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
        rows = self._current(rows)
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
        offer = self.single and self.then is None and m.status in ("none", "obsolete")   # (no exact match: a similar protein may still be of use)
        if offer:
            intro.append("<b>Find Similar Proteins…</b> searches Swiss-Prot for close relatives of this protein with BLAST at EMBL-EBI. It sends the protein sequence, and a contact email address that EBI requires, to EBI.")
        result = ResultDialog(parent, rows, intro, bool(changes), offer)
        if result.exec() == FIND_SIMILAR:
            Similar(self.view, t.feature).start()


class SimilarDialog(_Choice):
    """The best matches of a similarity search, to pick one from (it is stored as "similar to", never as the protein's own entry) or none."""

    def __init__(self, parent, name, hits):
        super().__init__(parent)
        self.entries = hits
        self.setWindowTitle(f"{SIMILAR_TITLE}: {name}")
        self.resize(940, 400)   # (the width: see _fit)
        label = QLabel(f"<p><b>The {len(hits)} most similar Swiss-Prot proteins to {escape(name)}</b>, best first (BLAST at EMBL-EBI).</p>"
                       "<p>A similar protein is not the same protein: storing one writes <i>similar to AA sequence:UniProtKB:ACCESSION</i> in the CDS's "
                       "<b>inference</b> note, never a UniProt cross-reference.</p>", wordWrap=True)
        self.table = _table(["Accession", "Protein", "Organism", "Identity", "Coverage", "E-value"])
        with self.table.refilling(len(hits)):
            for row, h in enumerate(hits):
                _put_entry(self.table, row, 0, h, status=False)
                self.table.put(row, 3, f"{h.identity:.1f} %", key=h.identity, right=True)
                self.table.put(row, 4, f"{h.coverage:.1f} %", key=h.coverage, right=True)
                self.table.put(row, 5, h.evalue_text, key=h.evalue, right=True)
        for column, tip in ((3, "Identity: the share of the alignment's positions with the same amino acid"),
                            (4, "Coverage: the share of your protein that lies inside the alignment"), (5, "E-value: how often a match this good happens by chance (smaller is better)")):
            self.table.horizontalHeaderItem(column).setToolTip(tip)
        _fit(self, self.table, 1)
        self._finish(label, "Store as Similar Protein", "Close")


class Similar(QObject):
    """One press of "Find Similar Proteins…" for CDS `feature` of `view`: pressing it is the consent (the tooltips say that the protein sequence goes to
    the BLAST service). The search (blast.py, which the command line calls too) runs in a worker thread behind a progress window that does not block the
    program; the best matches are offered in a table; a pick is stored on the CDS as an inference note, in one undo step. One search at a time."""
    busy = False   # (until the worker thread ends, even after Cancel: it is the service that is being asked)
    said = Signal(str)   # what the search is doing now

    def __init__(self, view, feature):
        super().__init__(view)
        self.view, self.editor, self.feature = view, view.editor, feature
        self.name = feature.label or "the CDS"
        self.bar, self.cancelled = None, False

    def start(self):
        parent = self.view.window()
        self.protein, reason = uniprot_match.query(self.editor.doc, self.feature)
        if reason or Similar.busy:
            QMessageBox.information(parent, SIMILAR_TITLE, f"{self.name} cannot be searched: {reason}." if reason
                                    else "A similarity search is already running (or is still stopping): try again in a moment. One search at a time.")
        email = "" if reason or Similar.busy else blast.contact() or _ask_email(parent)   # (EBI requires one: asked for once, kept in Settings > Protein)
        if not email:
            self.deleteLater()
            return
        self.said.connect(self._text)
        self.bar = progress_window(parent, SIMILAR_TITLE, self._label(f"Sending the protein sequence of {escape(self.name)} and your contact email address to the "
                                                                       "BLAST service of EMBL-EBI (www.ebi.ac.uk)…"), Qt.NonModal,
                                   name=f"{SIMILAR_TITLE}: {self.name}", owner=self.view)
        self.bar.canceled.connect(self._cancel)
        self.bar.show()

        Similar.busy = True   # (in_background would raise an error on the GUI thread: `answer` turns it into the text _done shows instead)
        in_background(SIMILAR_TITLE, lambda: answer(lambda: blast.search(self.protein, email, self.said.emit, lambda: self.cancelled)),
                      lambda result: self._done(*result), pill=False)

    def _label(self, text):
        return f"<p><b>{text}</b></p><p>Usually under a minute, longer when the service is busy. Hide puts this window away and you can keep working; Cancel stops the search.</p>"

    def _text(self, text):
        if self.bar is not None:
            self.bar.setLabelText(self._label(text))

    def _cancel(self):
        self.cancelled = True   # (the worker stops asking within a fraction of a second, and _done closes the bar)

    def _done(self, hits, error):
        Similar.busy = False
        bar, self.bar = self.bar, None
        finish_progress(bar, "failed" if error else "choose" if hits else "done", lambda: self._show(hits, error))   # (hidden: waits for a click)

    def _show(self, hits, error):
        try:
            parent = self.view.window()
        except RuntimeError:   # the Protein view was closed meanwhile
            return
        if not self.cancelled:
            if error:
                QMessageBox.warning(parent, SIMILAR_TITLE, f"The BLAST service could not be searched: {error}\n\nNothing was stored.")
            elif not hits:
                QMessageBox.information(parent, SIMILAR_TITLE, f"The BLAST service found no protein in Swiss-Prot similar to {self.name} (e-value limit {blast.EXPECT}).")
            else:
                self._store(parent, hits)
        self.deleteLater()

    def _store(self, parent, hits):
        dialog = SimilarDialog(parent, self.name, hits)
        if dialog.exec() != QDialog.Accepted:
            return   # (nothing is stored unasked)
        f = _current_cds(self.editor, self.feature.index, self.protein)
        if f is None:
            QMessageBox.information(parent, SIMILAR_TITLE, "The CDS changed during the search: nothing was stored. Search again.")
            return
        hit = dialog.chosen()
        try:
            self.editor.edit_features(blast.change(f, hit))   # one undo step
        except (OSError, ValueError) as e:
            QMessageBox.warning(parent, SIMILAR_TITLE, f"The note could not be stored: {e}")
            return
        self.editor.select_feature(f.index)   # (the edit leaves nothing selected)
        QMessageBox.information(parent, SIMILAR_TITLE, f"Stored <b>{escape(hit.inference)}</b> on {escape(self.name)} (an inference note: a similar protein, not the "
                                f"same one). Ctrl+Z takes it back.")
