"""Small pieces every panel of the interface shares, so the same thing looks and behaves the same everywhere: counted words
("3 primers", never "3 primer(s)"), tables whose columns fit what they hold, and buttons that Enter does not press by surprise."""
import threading
import time

import shiboken6

from PySide6.QtCore import QEvent, QEventLoop, QModelIndex, QObject, QPointF, Qt, QTimer, Signal
from PySide6.QtGui import QPainter, QPalette, QPolygonF
from PySide6.QtWidgets import (
    QApplication, QDialog, QHBoxLayout, QHeaderView, QLabel, QMessageBox, QProgressBar, QProgressDialog, QPushButton, QSizePolicy, QStyle,
    QStyleOptionViewItem, QTableView, QTreeView, QVBoxLayout,
)

import button_style

# Words whose plural is not the word + "s".
_IRREGULAR = {"copy": "copies", "match": "matches", "mismatch": "mismatches", "ORF": "ORFs", "is": "are", "was": "were",
              "this": "these", "it": "they", "has": "have", "entry": "entries", "library": "libraries", "sequence": "sequences",
              "assembly": "assemblies", "index": "indexes", "bp": "bp", "nt": "nt", "aa": "aa", "kb": "kb"}


class _TallBoxes(QObject):
    """A message box whose text would be taller than the screen keeps its first lines and puts the whole text in the
    scrollable details area (opened), so its buttons stay reachable."""
    HEAD = 4

    def eventFilter(self, obj, event):
        if event.type() == QEvent.Show and isinstance(obj, QMessageBox) and not obj.detailedText():
            text = obj.text()
            screen = obj.screen() or QApplication.primaryScreen()
            lines = text.count("\n") + 1 + len(text) // 90   # (a rough count of the lines it takes)
            if screen is not None and lines * obj.fontMetrics().lineSpacing() > screen.availableGeometry().height() * 0.6:
                obj.setDetailedText(text)
                obj.setText("\n".join(text.split("\n")[:self.HEAD]) + "\n…")
                for b in obj.findChildren(QPushButton):
                    if "etails" in b.text():
                        b.click()
                        break
        return False


def limit_tall_boxes(app):
    """Install once on the QApplication: every message box then fits the screen."""
    app._tall_boxes = _TallBoxes(app)
    app.installEventFilter(app._tall_boxes)


def plural(n, word, many=None):
    """'1 primer', '3 primers', '1,234 features' (thousands separated); `many` for a plural the table above does not know."""
    if n == 1:
        form = word
    else:
        form = many or _IRREGULAR.get(word) or (word[:-1] + "ies" if word.endswith("y") and word[-2:-1] not in "aeiou"
                                               else word + "es" if word.endswith(("s", "x", "ch", "sh")) else word + "s")
    return f"{n:,} {form}"


def no_auto_default(*widgets):
    """Enter in a field of a dialog presses its default button, and a dialog with no button box makes the first push button the
    default: Enter in a filter box opened "New…", added a lane, added every ticked feature. Called on the dialog (or any parent),
    no push button below it is pressed by Enter unless one is made the default on purpose afterwards."""
    for w in widgets:
        buttons = [w] if isinstance(w, QPushButton) else w.findChildren(QPushButton)
        for b in buttons:
            b.setAutoDefault(False)
            b.setDefault(False)


def _column_settings():
    from storage import window_state
    return window_state()


class _Fitter(QObject):
    """Keeps a table's columns fitted (see fit_columns): again when the rows change or the table is resized, never undoing a width
    the user dragged by hand. A dragged width is remembered for the next session (per table, known by its column names);
    double-clicking a column's edge gives the column back to the fitting."""

    def __init__(self, view, stretch, cap, min_stretch, fill=False):
        super().__init__(view)
        self.view, self.stretch, self.cap, self.min_stretch, self.fill = view, stretch, cap, min_stretch, fill
        self.by_hand = set()
        self.busy = False
        self.header.setStretchLastSection(False)   # (a tree's header stretches its last column by default: not a drag by the user)
        self.timer = QTimer(self, singleShot=True, interval=0, timeout=self.fit)
        view.viewport().installEventFilter(self)
        self.header.sectionResized.connect(self._resized)
        self.header.sectionHandleDoubleClicked.connect(self._unpin)
        self.loaded = False
        self.watch(view.model())

    @property
    def header(self):
        return self.view.horizontalHeader() if isinstance(self.view, QTableView) else self.view.header()

    def watch(self, model):
        if model is None:
            return
        for signal in (model.modelReset, model.rowsInserted, model.rowsRemoved, model.layoutChanged, model.dataChanged):
            signal.connect(self._changed)

    UNSIZED_ROLES = {Qt.ForegroundRole, Qt.BackgroundRole, Qt.ToolTipRole, Qt.StatusTipRole, Qt.CheckStateRole}

    def _changed(self, *args):
        """The rows changed: fit again, unless the change cannot need it: only colours changed (dataChanged with those roles: a
        feature hidden, a display switch), or the model says so (`fit_quiet`: a gene opened or closed in the Features view)."""
        roles = args[2] if len(args) == 3 and isinstance(args[2], (list, tuple)) else None   # (dataChanged; rowsInserted has ints)
        if roles and all(r in self.UNSIZED_ROLES for r in roles):
            return
        try:
            quiet = getattr(self.view.model(), "fit_quiet", False)
        except RuntimeError:   # the table is being deleted: its own model (a QTableWidget's) clears its rows on the way out
            return
        if not quiet and not self.timer.isActive():   # (restarting it for every cell of a big refill cost seconds: one fit follows anyway)
            self.timer.start()

    def _names(self):
        model = self.view.model()
        clean = lambda c: str(model.headerData(c, Qt.Horizontal) or "").rstrip(" ▾▴*•·").strip() or str(c)
        return [clean(c) for c in range(model.columnCount())] if model is not None else []

    def _key(self):
        return "columns/" + "|".join(self._names()).replace("/", "-")

    def _resized(self, column, _old, new):
        if not self.busy:   # dragged by hand: that width is the user's from now on, and next time too
            self.by_hand.add(column)
            names = self._names()
            if column < len(names):
                _column_settings().setValue(f"{self._key()}/{names[column]}", new)

    def _unpin(self, column):
        """Double-click on a column's edge: back to fitting what it holds (and forgotten)."""
        self.by_hand.discard(column)
        names = self._names()
        if column < len(names):
            _column_settings().remove(f"{self._key()}/{names[column]}")
        self.timer.start()

    def _load(self):
        """The widths dragged by hand in an earlier session, put back once the table has its columns."""
        names = self._names()
        if not names:
            return
        self.loaded = True
        s = _column_settings()
        for c, name in enumerate(names):
            width = s.value(f"{self._key()}/{name}")
            if width is not None:
                try:
                    self.header.resizeSection(c, max(30, int(width)))
                    self.by_hand.add(c)
                except (TypeError, ValueError):
                    pass

    def eventFilter(self, obj, event):
        if event.type() == QEvent.Resize:
            self.timer.start()
        return False

    ARROW = 14   # room for a sort arrow beside a header's text
    tight = frozenset()   # columns as wide as their cells only (a checkbox, a short number): the header's text is cut

    def content_width(self, column):
        """Its widest cell, or its header's text with the style's margins and room for a sort arrow (and a filter mark).
        (Not Qt's own measure of the header section: with sorting on, it gives every column the room of the sort arrow at the
        style's size, which the Windows style makes large, so every column came out tens of pixels wider than it needs.)"""
        v, h = self.view, self.header
        if column in self.tight:
            return self.cells_width(column) + 8
        margin = v.style().pixelMetric(QStyle.PM_HeaderMargin, None, h)
        text = str(v.model().headerData(column, Qt.Horizontal) or "")
        title = h.fontMetrics().horizontalAdvance(text) + 2 * margin + self.ARROW
        return max(title, self.cells_width(column) + 8)

    MEASURED_ROWS = 2000   # up to this many rows, every row is measured; above, Qt's measure of the rows in sight

    def cells_width(self, column):
        """The widest cell of a column, every row counted. Qt's own sizeHintForColumn only measures the rows in sight, so in a
        short window (a laptop, the Windows test machine's screen) a long name further down was cut off. A view that measures
        its column itself (a sizeHintForColumn of its own, e.g. one that skips spanned group rows) keeps its way."""
        v = self.view
        model = v.model()
        own = any("sizeHintForColumn" in vars(k) for k in type(v).__mro__ if not k.__module__.startswith(("PySide6", "Shiboken")))
        if own or model.rowCount() > self.MEASURED_ROWS:
            return v.sizeHintForColumn(column)
        tree = isinstance(v, QTreeView)
        option = QStyleOptionViewItem()
        v.initViewItemOption(option)
        delegate = v.itemDelegateForColumn(column) or v.itemDelegate()
        widest = 0
        for r in range(model.rowCount()):
            if tree:
                if v.isRowHidden(r, QModelIndex()) or v.isFirstColumnSpanned(r, QModelIndex()):
                    continue
            elif v.isRowHidden(r) or v.columnSpan(r, column) > 1:
                continue
            widest = max(widest, delegate.sizeHint(option, model.index(r, column)).width())
        if tree and column == 0 and v.rootIsDecorated():
            widest += v.indentation()
        return widest

    def fit(self):
        v, h = self.view, self.header
        model = v.model()
        if model is None or not v.isVisible():
            return
        self.busy = True
        try:
            if not self.loaded:
                self._load()
            h.setStretchLastSection(False)
            columns = [c for c in range(model.columnCount()) if not h.isSectionHidden(c)]
            stretch = self.stretch if self.stretch in columns else None
            used = 0
            for c in columns:
                h.setSectionResizeMode(c, QHeaderView.Interactive)
                if c == stretch:
                    continue
                if c not in self.by_hand:
                    h.resizeSection(c, min(self.content_width(c), self.cap))
                used += h.sectionSize(c)
            if stretch is not None and stretch not in self.by_hand:
                room = v.viewport().width() - used
                # the descriptive column takes the room left, up to what it holds (any rest stays empty at the right: no column
                # is spread wider than its content) or all of it with `fill`, and never less than min_stretch (then the table
                # scrolls sideways, so a narrow pane is not made wider)
                h.resizeSection(stretch, max(self.min_stretch, room if self.fill else min(room, self.content_width(stretch))))
        finally:
            self.busy = False


def fit_columns(view, stretch=None, cap=320, min_stretch=120, row_numbers=False, fill=False):
    """Columns as wide as what they hold (header included, at most `cap` px, longer text is elided by the view), the one
    descriptive column `stretch` (a name, a note, a source) taking the room left up to its own content, and no column spread
    wider than its content: what is left stays empty at the right, instead of a "Strand" column 800 px wide in a tab of its own.
    A width the user drags is kept. Rows are as tall as the font needs; Qt's row numbers are hidden unless `row_numbers`.
    `fill`: the `stretch` column (the last one) takes all the room left, so no empty band stays at the right of a results table."""
    if isinstance(view, QTableView):
        rows = view.verticalHeader()
        rows.setDefaultSectionSize(view.fontMetrics().height() + 8)
        rows.setVisible(row_numbers)
    elif hasattr(view, "setUniformRowHeights"):   # a tree: rows of one height too (and quicker to lay out)
        view.setUniformRowHeights(True)
    view.setTextElideMode(Qt.ElideRight)
    fitter = getattr(view, "_fitter", None)
    if fitter is None:
        fitter = view._fitter = _Fitter(view, stretch, cap, min_stretch, fill)
        # a model set later (setModel) is watched too
        set_model = view.setModel

        def setModel(model, _set=set_model, _view=view):
            _set(model)
            _view._fitter.watch(model)
            _view._fitter.timer.start()
        view.setModel = setModel
    else:
        fitter.stretch, fitter.cap, fitter.min_stretch, fitter.fill = stretch, cap, min_stretch, fill
    fitter.timer.start()
    return fitter


def right_aligned(item):
    """A table item holding a number: right-aligned (digits line up), vertically centred."""
    item.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
    return item


class _BusyDialog(QProgressDialog):
    """The "busy" dialog of run_busy: neither Escape nor its close button hides it while the work goes on (hiding it gave the
    window back to the user in the middle of a save or a load). Once the work is done it closes like any window, so even a dialog
    that came back somehow can never stay on screen for ever."""
    working = True

    def reject(self):
        if not self.working:
            super().reject()

    def closeEvent(self, event):
        if self.working:
            event.ignore()
        else:
            super().closeEvent(event)


def dispose_progress(dialog):
    """Put a progress dialog away for good, now (run_busy's busy dialog, a progress_window's).

    QProgressDialog shows itself from a timer of its own (minimumDuration), and hide() / close() do not stop that timer;
    deleteLater() is not enough either, as Qt does not delete an object while a dialog opened after it runs its own event loop
    (the next question, the Import as New Chromosome dialog...). The timer then fired inside that dialog and showed the busy
    dialog again, which ignores Escape and its close button: it stayed on screen for ever, over a window that no longer answered.
    reset() stops the timer, and the dialog is deleted at once."""
    dialog.working = False   # (_BusyDialog, _ProgressWindow: it may close now)
    dialog.reset()
    dialog.hide()
    try:
        shiboken6.delete(dialog)
    except RuntimeError:   # already deleted with its window
        pass


def bring_to_front(window):
    """Show a window, above the others and active (what a status bar pill's Show does)."""
    window.show()
    window.raise_()
    window.activateWindow()


def hide_button(slot, goes_on="the work goes on", **props):
    """The Hide button of a window that runs a process (see HideWhileWorking); `goes_on` says in its tooltip what goes on meanwhile."""
    return QPushButton("Hide", clicked=slot, toolTip=f"Put this window away: {goes_on}, and the status bar has its button", **props)


class _ProgressWindow(QDialog):
    """The window of a lookup in a worker thread: a label that wraps, a bar (busy when its maximum is 0), Hide and Cancel. Hide, Escape and the
    window's close button all hide it (the work goes on: `hide_asked`); only Cancel cancels (`canceled`). Its Process, when it has one,
    follows the bar's progress. QProgressDialog's calls the lookups use are kept (setMaximum, setValue, setLabelText)."""
    canceled = Signal()
    hide_asked = Signal()
    working = True

    def __init__(self, parent, title, text):
        super().__init__(parent)
        self.process = None
        self.setWindowTitle(title)
        self.setMinimumWidth(480)
        self.label = QLabel(text, wordWrap=True, textFormat=Qt.RichText)
        self.bar = QProgressBar(minimum=0, maximum=0)
        self.cancel_button = QPushButton("Cancel", clicked=self.cancel)
        buttons = QHBoxLayout()
        buttons.addStretch()
        buttons.addWidget(hide_button(lambda: self.hide_asked.emit()))   # (a lambda: clicked passes `checked`, the Signal takes none)
        buttons.addWidget(self.cancel_button)
        layout = QVBoxLayout(self)
        layout.addWidget(self.label, 1)
        layout.addWidget(self.bar)
        layout.addLayout(buttons)

    def setLabelText(self, text):
        self.label.setText(text)

    def setMaximum(self, maximum):
        self.bar.setMaximum(maximum)
        self._follow()

    def setValue(self, value):
        self.bar.setValue(value)
        self._follow()

    def _follow(self):
        if self.process is not None:
            self.process.progress(self.bar.value(), self.bar.maximum())

    def reset(self):   # (dispose_progress calls it on every progress dialog)
        pass

    def cancel(self):
        self.cancel_button.setEnabled(False)
        self.hide()   # (the work stops within a moment; its pill says "Cancelling")
        self.canceled.emit()

    def reject(self):   # Escape
        if self.working:
            self.hide_asked.emit()
        else:
            super().reject()

    def closeEvent(self, event):
        if self.working:
            event.ignore()
            self.hide_asked.emit()
        else:
            super().closeEvent(event)


def progress_window(parent, title, text, modality, name=None, owner=None, key=None):
    """A progress window with Hide and Cancel for a lookup in a worker thread: a label that wraps (so the window stays as wide as a sentence), at
    least 480 px wide, busy bar when its maximum is 0. Not shown, not closed by itself: `show()` it, put it away with close_progress.
    It is a Process (`.process`, named `name` or the title, tied to `owner`) the status bar shows: Hide puts the window away and makes it
    non-modal, the work goes on, and the lookup's end goes through `process.finish` so that a result waits for a click (`Process.finish`)."""
    bar = _ProgressWindow(parent, title, text)
    bar.setWindowModality(modality)

    def hide():
        bar.hide()   # (first: Qt lifts a window's block only when it hides while still modal; switched before, the main window stayed blocked for good)
        bar.setWindowModality(Qt.NonModal)   # (shown again later, it stays out of the way)

    bar.process = Process(name or title, owner, key, lambda: bring_to_front(bar), hide, bar.cancel, lambda: close_progress(bar))
    bar.hide_asked.connect(bar.process.hide)
    bar.canceled.connect(bar.process.mark_cancelled)
    return bar


def close_progress(bar):
    """dispose_progress, also when the window of the progress window is gone already."""
    try:
        dispose_progress(bar)
    except RuntimeError:
        pass


def finish_progress(bar, kind, outcome):
    """The end of a lookup: its progress window is put away, then `outcome()` shows the result now, or, when the window was hidden,
    when its pill is clicked (`Process.finish`; `kind`: "done", "failed" or "choose")."""
    process = bar.process
    close_progress(bar)
    process.finish(kind, outcome)


class HideWhileWorking:
    """Mixin for a non-modal QDialog that runs a long process (`self.process`, a Process, set while it runs; first in the bases:
    `class D(HideWhileWorking, QDialog)`). Escape, the window's ✕ and a Hide button (`hide_work`) put the window away while the process
    runs, the work goes on; only the dialog's own Cancel / Stop ends it. `bring` is the Show of its pill (and what a finished pill opens)."""
    process = None

    def bring(self):
        bring_to_front(self)

    def start_process(self, name, cancel, key=None, close=True):
        """Set `self.process`, the dialog's Process, for the work starting now (`key`: the class's KEY by default). The pill's Show
        brings the window back; its Cancel runs the dialog's own `cancel`, then the window comes back to say how it ended (nothing
        waits behind a cancelled pill); `close` (dismissing a finished pill) deletes the window."""
        def cancel_then_bring():
            cancel()
            self.bring()
        self.process = Process(name, self, getattr(self, "KEY", None) if key is None else key, self.bring, self.hide,
                               cancel_then_bring, self.deleteLater if close else None)

    def end_process(self, kind, outcome):
        """The work ended: `self.process` is cleared, then finished (`Process.finish`: `outcome()` now, or behind the pill)."""
        process, self.process = self.process, None
        process.finish(kind, outcome)

    def hide_work(self):
        if self.process is not None:
            self.process.hide()   # (the Process calls the owner's hide: `self.hide`)

    def done(self, result):   # every way to close (Esc, the window's ✕, accept, reject) ends here
        if self.process is not None and self.process.state == "running":
            self.hide_work()
            return
        super().done(result)


class SmallArrows:
    """Mixin for a QTreeView with a small indent (a row sits just under its parent): the ▸ / ▾ are drawn at a size of their own, and a
    click on one, or just beside it, opens or closes the row instead of starting a selection (a quick second click is not an edit).
    `_opens(index)` says which rows have an arrow (default: those with children). Put it before the Qt class: `class T(SmallArrows, QTreeView)`."""
    INDENT = 10     # px per level (Qt's 20 pushed the children far right)
    ARROW = 8       # the ▸ / ▾, px
    SLACK = 6       # a click this far right of the arrow still opens or closes the row

    def _opens(self, index):
        return self.model().hasChildren(index)

    def drawBranches(self, painter, rect, index):
        if not self._opens(index):
            return
        c = QPointF(rect.right() - self.indentation() / 2 + 1, rect.center().y())
        h = self.ARROW / 2
        points = ([QPointF(c.x() - h, c.y() - h / 2), QPointF(c.x() + h, c.y() - h / 2), QPointF(c.x(), c.y() + h / 2 + 1)]
                  if self.isExpanded(index) else
                  [QPointF(c.x() - h / 2, c.y() - h), QPointF(c.x() + h / 2 + 1, c.y()), QPointF(c.x() - h / 2, c.y() + h)])
        painter.save()
        painter.setRenderHint(QPainter.Antialiasing)
        painter.setPen(Qt.NoPen)
        painter.setBrush(self.palette().color(QPalette.Text))
        painter.drawPolygon(QPolygonF(points))
        painter.restore()

    def _on_arrow(self, event):
        """The index whose arrow (or the little room beside it) the event is on, else None."""
        index = self.indexAt(event.position().toPoint())
        if event.button() == Qt.LeftButton and index.isValid() and index.column() == 0 and self._opens(index) \
                and self.visualRect(index).left() - self.indentation() <= event.position().x() <= self.visualRect(index).left() + self.SLACK:
            return index
        return None

    def mousePressEvent(self, event):
        index = self._on_arrow(event)
        if index is None:
            return super().mousePressEvent(event)
        self.setExpanded(index, not self.isExpanded(index))
        event.accept()

    def mouseDoubleClickEvent(self, event):   # (a quick second click on the arrow: opened and closed again, not an edit)
        if self._on_arrow(event) is not None:
            return self.mousePressEvent(event)
        super().mouseDoubleClickEvent(event)


def show_after(dialog, ms):
    """A progress dialog with no steps (a busy bar) shows itself after `ms`. setMinimumDuration alone does not do it: Qt starts
    a 4 s show timer when the dialog is made and restarts it only once the value is the minimum, which a busy bar's (-1) is not;
    setValue(0) restarts it with `ms`."""
    dialog.setMinimumDuration(ms)
    dialog.setValue(dialog.minimum())


def run_cancellable(parent, title, work, steps=0):
    """Run `work(state)` in a thread with a progress dialog that has a Cancel button (shown after 400 ms), keeping the window
    responsive. `work` reads `state["cancel"]` to stop early and may set `state["text"]` and `state["done"]` (out of `steps`; 0
    steps: a busy bar). Returns what `work` returned, or re-raises its error."""
    state = {"text": title + "…", "cancel": False, "done": 0}
    result = {}

    def target():
        try:
            result["value"] = work(state)
        except BaseException as e:   # handed back to the GUI thread below
            result["error"] = e

    thread = threading.Thread(target=target, daemon=True)
    thread.start()
    dialog = QProgressDialog(state["text"], "Cancel", 0, steps, parent)
    dialog.setWindowTitle(title)
    dialog.setWindowModality(Qt.WindowModal)
    show_after(dialog, 400)
    dialog.canceled.connect(lambda: state.update(cancel=True))
    while thread.is_alive():
        QApplication.processEvents(QEventLoop.AllEvents, 30)
        dialog.setLabelText(state["text"])
        if steps:
            dialog.setValue(state["done"])
        thread.join(0.02)
    dispose_progress(dialog)   # (close() left its show timer running: it could come back over the next dialog)
    if "error" in result:
        raise result["error"]
    return result.get("value")


def clock(seconds):
    """3:07 for 187 seconds."""
    minutes, seconds = divmod(int(seconds), 60)
    return f"{minutes}:{seconds:02d}"


def activity_text(line, quiet, total):
    """What the line under a running command says: how long it has run, its latest output and how long ago that came."""
    return f"Running for {clock(total)}. Latest output, {clock(quiet)} ago: {line or '(none yet)'}"


class InfoLabel(QLabel):
    """The header's info line. Its text changes at every pan and zoom, and a click on a read puts a long line in it: it takes
    the room the header leaves it and never widens the pane (the text is cut short with "…", the whole of it in its tooltip)."""

    def __init__(self):
        super().__init__()
        self.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Preferred)
        self.setMinimumWidth(0)

    def setText(self, text):
        super().setText(text)
        self._tip()

    def resizeEvent(self, event):
        super().resizeEvent(event)
        self._tip()

    def _tip(self):
        cut = self.fontMetrics().horizontalAdvance(self.text()) > self.contentsRect().width()
        self.setToolTip(self.text() if cut else "")

    def paintEvent(self, event):
        p = QPainter(self)
        r = self.contentsRect()
        p.setPen(self.palette().color(QPalette.WindowText))
        p.drawText(r, Qt.AlignLeft | Qt.AlignVCenter, self.fontMetrics().elidedText(self.text(), Qt.ElideRight, r.width()))
        p.end()


class Activity(InfoLabel):
    """A grey line under a running command's output, redrawn every second: how long it has run, its latest line (a progress bar as it
    is now included) and how long ago that came, so that a step that prints nothing for minutes still shows that it is alive."""

    def __init__(self):
        super().__init__()
        self.setStyleSheet("color: gray")
        self.timer = QTimer(self, interval=1000, timeout=self._tick)
        self.began = self.since = 0.0
        self.line = ""
        self.hide()

    def start(self):
        self.began = self.since = time.monotonic()
        self.line = ""
        self.timer.start()
        self.show()
        self._tick()

    def saw(self, line):
        """New output: `line` is now the latest (shown at the next second's redraw)."""
        if line and line != self.line:
            self.line, self.since = line, time.monotonic()

    def stop(self):
        self.timer.stop()
        self.hide()

    def _tick(self):
        now = time.monotonic()
        self.setText(activity_text(self.line, now - self.since, now - self.began))


BUSY_DELAY_MS = 1500   # run_busy's dialog shows only for work longer than this: a shorter one (opening a chromosome) would just flash


def run_busy(parent, text, work):
    """Run `work()` in a thread with a "busy" dialog (shown only if it takes more than BUSY_DELAY_MS), keeping the window responsive. Returns its
    result or re-raises its error. The Rust calls used here release Python's lock, so the GUI really keeps running.

    Until the dialog shows, clicks and keys are held back (repaints still happen): otherwise a click in that first moment reached
    the window and could start a second save, open or close in the middle of this one."""
    result = {}

    def target():
        try:
            result["value"] = work()
        except BaseException as e:  # handed back to the GUI thread below
            result["error"] = e

    thread = threading.Thread(target=target, daemon=True)
    thread.start()
    dialog = _BusyDialog(text, None, 0, 0, parent)
    dialog.setWindowTitle(text.rstrip("…. ") or "Working")
    dialog.setWindowModality(Qt.WindowModal)
    show_after(dialog, BUSY_DELAY_MS)
    if QApplication.overrideCursor() is None:
        QApplication.setOverrideCursor(Qt.WaitCursor)
        restore = True
    else:
        restore = False
    try:
        while thread.is_alive():
            flags = QEventLoop.AllEvents if dialog.isVisible() else QEventLoop.ExcludeUserInputEvents
            QApplication.processEvents(flags, 30)
            thread.join(0.02)
    finally:
        if restore:
            QApplication.restoreOverrideCursor()
        dispose_progress(dialog)
    if "error" in result:
        raise result["error"]
    return result["value"]


class _Delivery(QObject):
    """Hands a background job's answer to the GUI thread (a queued signal). Lives forever, so a late answer never hits a deleted object."""
    done = Signal(object, object, object)   # done callback, value, error

    def __init__(self):
        super().__init__()
        self.done.connect(self._call)   # a slot of this object (made on the GUI thread): queued, so it runs there

    def _call(self, done, value, error):
        if error is not None:
            raise error
        done(value)


_delivery = _Delivery()


SYNC_LIMIT = 50_000   # bp: on a longer sequence the analyses that follow every edit run in a background thread (`Latest`)


class _Changes(QObject):
    changed = Signal()   # a process came, went, moved on or changed state: the status bar redraws its pills


process_changes = _Changes()
_processes = []   # every Process alive, oldest first
SHOW_AFTER = 1.0   # seconds before a plain job (no window) shows as a pill


class Process:
    """One background process, as the status bar's pill shows it: a name, a progress, a state, and what the pill's buttons do. The
    code that owns the work (a progress window, a tab's run) gives the callbacks; nothing here touches a widget. It is in
    `processes()` from its creation until it ends or is dismissed; `process_changes.changed` says when anything moves.

    State: "running"; then, for a process that ended while its window was hidden, "done", "failed" or "choose" (a result that needs a
    pick) until a click opens the outcome (`open`) or `dismiss` drops it.
    `show` / `hide` / `cancel` / `close` are the owner's callbacks (None: the pill has no such button; `close` puts the window away for
    good). `plain`: a job with no window (a grey pill, no buttons, shown after SHOW_AFTER seconds). `owner` (a QObject): the process
    is cancelled quietly when it is destroyed. `key`: what a single-instance tool looks up (`find_process`)."""
    WAITING = {"done": "Done, click to see", "failed": "Failed, click to see", "choose": "Choose a match"}

    def __init__(self, name, owner=None, key=None, show=None, hide=None, cancel=None, close=None, plain=False):
        self.name, self.key, self.plain, self.owner = name, key, plain, owner
        self._show, self._hide, self._cancel, self._close = show, hide, cancel, close
        self.state, self.hidden, self.cancelled, self.removed = "running", False, False, False
        self.done, self.total, self.percent = 0, 0, False   # total 0: not known (a busy bar)
        self.outcome = None   # what a click on a finished pill runs
        self.started = time.monotonic()
        _processes.append(self)
        if owner is not None:
            self._owner_gone = lambda *_: self.close_quietly()
            owner.destroyed.connect(self._owner_gone)   # (disconnected in _remove: the owner's signal would keep this alive)
        process_changes.changed.emit()

    @property
    def can_show(self):
        return self._show is not None

    @property
    def can_cancel(self):
        return self._cancel is not None

    def progress(self, done, total, percent=False):
        """`done` of `total` steps (total 0: unknown); `percent`: say it as a percentage."""
        self.done, self.total, self.percent = done, total, percent
        process_changes.changed.emit()

    def rename(self, name):
        """A new name for the pill (a status that moves on: a clock, the megabytes received)."""
        self.name = name
        process_changes.changed.emit()

    def progress_text(self):
        if not self.total:
            return ""
        return f"{100 * self.done // self.total} %" if self.percent else f"{self.done} of {self.total}"

    def show(self):
        """Bring the window back (running), or open the outcome of a finished process."""
        if self.state != "running":
            self.open()
        elif self._show is not None:
            self.hidden = False
            self._show()
            process_changes.changed.emit()

    def hide(self):
        """Put the window away: the work goes on, and its outcome waits for a click."""
        if self.state == "running" and self._hide is not None:
            self.hidden = True
            self._hide()
            process_changes.changed.emit()

    def cancel(self):
        if self.state == "running" and not self.cancelled and self._cancel is not None:
            self.cancelled = True
            self._cancel()
            process_changes.changed.emit()

    def mark_cancelled(self):
        """The window's own Cancel was pressed (the pill's goes through `cancel`)."""
        self.cancelled = True
        process_changes.changed.emit()

    def finish(self, kind, outcome):
        """The work ended; `outcome()` shows the result (a message, the pick list). With a window never hidden it runs now, as it always
        did. Hidden, it waits as `kind` ("done", "failed", "choose") for a click on the pill; hidden and cancelled, nothing is left to show."""
        if self.removed:
            return
        if self.hidden and not self.cancelled:
            self.state, self.outcome = kind, outcome
            process_changes.changed.emit()
            return
        self._remove()
        if not (self.hidden and self.cancelled):
            outcome()

    def open(self):
        """Run the stored outcome of a finished process (once), and take the pill away."""
        outcome, self.outcome = self.outcome, None
        self._remove()
        if outcome is not None:
            outcome()

    def dismiss(self):
        """Drop a finished process and its outcome (a dismissed pick list stores nothing), and its window with it (`close`)."""
        self.outcome = None
        self._remove()
        try:
            self._close and self._close()
        except RuntimeError:   # its window is deleted already
            pass

    def drop(self):
        """The process is over and there is nothing to show (a plain job, a tab's run)."""
        self._remove()

    def close_quietly(self):
        """The file or tab it belongs to is gone: stop the work, put the window away, say nothing."""
        if self.removed:
            return
        for callback in (self._cancel if self.state == "running" else None, self._close):
            try:
                callback and callback()
            except RuntimeError:   # its window is deleted already
                pass
        self.outcome = None
        self._remove()

    def _remove(self):
        if not self.removed:
            self.removed = True
            if self in _processes:
                _processes.remove(self)
            if self.owner is not None:
                try:
                    self.owner.destroyed.disconnect(self._owner_gone)
                except (RuntimeError, TypeError):   # the owner is deleted already
                    pass
            try:
                process_changes.changed.emit()
            except RuntimeError:   # the program is closing: the signal's object is gone
                pass


def processes(after=SHOW_AFTER):
    """The processes the status bar shows, oldest first: all but the plain jobs younger than `after` seconds."""
    now = time.monotonic()
    return [p for p in list(_processes) if not p.plain or now - p.started > after]


def show_running(key):
    """Show the window of the process registered with `key` (a single-instance tool that runs, or waits behind its pill): False if none."""
    running = find_process(key)
    if running is not None:
        running.show()
    return running is not None


def find_process(key):
    """The running or waiting process registered with `key`, or None (a tool opened again shows its window instead of starting a second)."""
    return next((p for p in list(_processes) if p.key is not None and p.key == key), None)


def in_background(label, work, done, pill=True):
    """Run `work()` in a worker thread without blocking anything; then `done(value)` on the GUI thread (an exception `work` raised is
    raised there instead). `label` is what the status bar says while it runs: a grey pill with no buttons after a second (`pill=False`
    when the work has a Process of its own, a progress window's). Returns the thread (`.join()` waits)."""
    job = Process(label, plain=True) if pill else None

    def target():
        value = error = None
        try:
            value = work()
        except Exception as e:   # raised on the GUI thread
            error = e
        finally:
            if job is not None:
                job.drop()
        try:
            _delivery.done.emit(done, value, error)
        except RuntimeError:   # the program is closing
            pass

    thread = threading.Thread(target=target, daemon=True)
    thread.start()
    return thread


class Latest:
    """An analysis that follows the document (`run` after every edit): now on a short sequence, else `in_background`, one job at a time.
    A request made while one runs waits, only the newest of them; `take(value)` gets an answer only if nothing was asked since (nor
    `cancel`), and only while `owner` (a QObject) exists. So a stale answer is never shown, and fast typing starts no pile of threads.
    An error is raised only from the current request (an older one may have read a document being edited)."""

    def __init__(self, owner, label):
        self.owner, self.label = owner, label
        self.asked, self.running, self.waiting = 0, False, None

    def run(self, work, take, now=False):
        """`now`: on the GUI thread, at once (a short sequence: see SYNC_LIMIT). `work` must not read what an edit changes (give it copies), or
        `take` must check that the document is the one it read (ToolDialog.compute)."""
        self.cancel()
        if now:
            take(work())
        elif self.running:
            self.waiting = (work, take)
        else:
            self._start(work, take)

    def cancel(self):
        self.asked += 1
        self.waiting = None

    def _start(self, work, take):
        self.running, ticket = True, self.asked

        def guarded():
            try:
                return work(), None
            except Exception as e:
                return None, e

        def done(answer):
            self.running = False
            if self.waiting:
                self._start(*self.waiting)
                self.waiting = None
            elif ticket == self.asked and shiboken6.isValid(self.owner):
                value, error = answer
                if error is not None:
                    raise error
                take(value)
        in_background(self.label, guarded, done)


def ask(parent, title, text, choices, default=None, detail=""):
    """A question whose buttons say what they do ("Delete Gene and Parts", "Delete Gene Only", Cancel) instead of Yes / No /
    Cancel with their meaning spelled out in the text. `choices`: [(key, button text)]; returns the key clicked, None for Cancel
    (and Escape). `default`: the key of the button Enter presses (None: Cancel)."""
    box = QMessageBox(QMessageBox.Question, title, text, parent=parent)
    if detail:
        box.setInformativeText(detail)
    buttons = {box.addButton(label, QMessageBox.AcceptRole): key for key, label in choices}
    for b, k in buttons.items():
        if k == default or len(choices) == 1:   # the action asked for, blue
            button_style.primary(b)
    cancel = box.addButton(QMessageBox.Cancel)
    box.setEscapeButton(cancel)
    box.setDefaultButton(next((b for b, k in buttons.items() if k == default), cancel))
    box.exec()
    return buttons.get(box.clickedButton())
