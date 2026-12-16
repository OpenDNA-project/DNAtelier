"""The right end of the status bar: one pill for each background process (`uikit.Process`): its name, its progress, Show and Cancel (a
finished one says "Done, click to see", "Failed, click to see" or "Choose a match", and a click opens its result). Two pills show in full; more fold
into one "N running" button whose menu lists them with the same Show and Cancel. A job with no window is a grey pill with no buttons.
The pills hold no state: they are redrawn from the registry's list each time it says something moved."""
from PySide6.QtCore import QTimer, Signal
from PySide6.QtWidgets import QFrame, QHBoxLayout, QLabel, QMenu, QProgressBar, QToolButton, QWidget

import theme
import uikit
from uikit import Process

FOLD_AFTER = 2   # pills shown in full: from the third on they fold into one button


def _colour(state):
    """The colour of a state in the current theme: grey while it runs, red when it failed, the accent when a result waits."""
    return theme.hex("status_bad" if state == "failed" else "accent" if state != "running" else "status_info")


def _words(process):
    """What the pill says besides its progress."""
    if process.state != "running":
        return f"{process.name}: {Process.WAITING[process.state]}"
    if process.cancelled:
        return f"{process.name}: Cancelling…"
    return f"{process.name}…" if process.plain else process.name


class Pill(QFrame):
    def __init__(self, process):
        super().__init__()
        self.setObjectName("pill")
        self.process, self.sheet = process, None   # (sheet: the style sheet now set; `style` is a QWidget method)
        self.label = QLabel()
        self.link = QToolButton(autoRaise=True, toolTip="Open the result", clicked=process.open)
        self.bar = QProgressBar()
        self.bar.setFixedSize(90, 14)
        self.show_button = QToolButton(text="Show", autoRaise=True, toolTip="Bring the window back", clicked=process.show)
        self.close_button = QToolButton(text="✕", autoRaise=True, clicked=self._close)
        row = QHBoxLayout(self)
        row.setContentsMargins(8, 0, 2, 0)
        row.setSpacing(4)
        for w in (self.label, self.link, self.bar, self.show_button, self.close_button):
            row.addWidget(w)
        self.refresh()

    def _close(self):
        (self.process.dismiss if self.process.state != "running" else self.process.cancel)()

    def refresh(self):
        p = self.process
        waiting, active = p.state != "running", p.state == "running" and not p.cancelled and not p.plain
        text = _words(p)
        self.label.setVisible(not waiting)
        self.label.setText(text)
        self.link.setVisible(waiting)
        self.link.setText(text)
        self.bar.setVisible(active)
        if active:
            self.bar.setRange(0, p.total)   # (a maximum of 0 is the busy bar)
            self.bar.setValue(min(p.done, p.total))
            self.bar.setFormat(p.progress_text())
            self.bar.setTextVisible(bool(p.total))
        self.show_button.setVisible(active and p.can_show)
        self.close_button.setVisible(waiting or (active and p.can_cancel))
        self.close_button.setToolTip("Dismiss" if waiting else "Cancel")
        colour = _colour(p.state)
        sheet = f"#pill {{ border: {0 if p.plain else 1}px solid {colour}; border-radius: 8px }} QLabel, QToolButton {{ color: {colour} }}"
        if sheet != self.sheet:   # (the theme can change between two refreshes)
            self.sheet = sheet
            self.setStyleSheet(sheet)


class ProcessBar(QWidget):
    shown = Signal(bool)   # whether any pill is showing (the window hides its grey tip then)

    def __init__(self):
        super().__init__()
        self.pills = {}   # Process -> its Pill
        self.menu = QMenu(self)
        self.menu.aboutToShow.connect(self._fill_menu)
        self.fold = QToolButton(autoRaise=True, popupMode=QToolButton.InstantPopup, menu=self.menu)
        self.row = QHBoxLayout(self)
        self.row.setContentsMargins(0, 0, 0, 0)
        self.row.addWidget(self.fold)
        self.has_pills = False
        uikit.process_changes.changed.connect(self.refresh)   # (a method of a widget: a signal from a worker thread arrives on the GUI thread)
        QTimer(self, interval=500, timeout=self.refresh).start()   # (a job with no window shows after a second: nothing else says when)
        self.refresh()

    def refresh(self):
        listed = uikit.processes()
        folded = len(listed) > FOLD_AFTER
        for p in [p for p in self.pills if p not in listed]:
            self.pills.pop(p).deleteLater()
        for p in listed:
            if p not in self.pills:
                self.pills[p] = Pill(p)
                self.row.insertWidget(self.row.count() - 1, self.pills[p])   # (before the fold button, the last of the row)
            self.pills[p].refresh()
            self.pills[p].setVisible(not folded)
        self.fold.setVisible(folded)
        if folded:
            self.fold.setText(f"{len(listed)} running ▾" if all(p.state == "running" for p in listed) else f"{len(listed)} processes ▾")
            worst = "failed" if any(p.state == "failed" for p in listed) else "done" if any(p.state != "running" for p in listed) else "running"
            self.fold.setStyleSheet(f"QToolButton {{ color: {_colour(worst)} }}")
        any_shown = bool(listed)
        self.setVisible(any_shown)
        if any_shown != self.has_pills:
            self.has_pills = any_shown
            self.shown.emit(any_shown)

    def _fill_menu(self):
        """The folded button's menu: each process with the same Show and Cancel (Open result and Dismiss for a finished one) as its pill."""
        self.menu.clear()
        for p in uikit.processes():
            if p.plain:
                self.menu.addAction(_words(p)).setEnabled(False)
                continue
            sub = self.menu.addMenu(_words(p) + (f" ({p.progress_text()})" if p.total and p.state == "running" else ""))
            waiting = p.state != "running"
            if waiting or p.can_show:
                sub.addAction("Open Result" if waiting else "Show", p.show)
            if waiting or p.can_cancel:
                sub.addAction("Dismiss" if waiting else "Cancel", p.dismiss if waiting else p.cancel).setEnabled(waiting or not p.cancelled)
