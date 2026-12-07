"""The window the "?" of a pane opens: one view's guide, laid out instead of run together in a message box.

A header (the view's name, one line about it and small tags for what it deals with), then the sections of
`view_help.ENTRIES` ("What you see", "What you can do", "Good to know"), a two-column table of the controls, and a footer
that opens the view's section of the guide (the local HTML copy, else the page on GitHub).

Colours come from `theme.ROLES`, so the window follows the light and the dark theme like every other part.
"""
from PySide6.QtCore import Qt
from PySide6.QtGui import QDesktopServices
from PySide6.QtWidgets import (QDialog, QDialogButtonBox, QFrame, QHBoxLayout, QLabel, QPushButton, QScrollArea,
                               QVBoxLayout, QWidget)

import theme
import tutorial

WIDTH, MAX_HEIGHT, FRAME = 720, 760, 12


def tag(text, role):
    """A small rounded pill naming something the view deals with, in that thing's own colour; its letters black or white,
    whichever reads on that colour (the dark theme's roles are pale, the light theme's deep)."""
    pill = QLabel(text)
    letters = "#000000" if theme.color(role).lightness() > 150 else "#ffffff"
    pill.setStyleSheet(f"QLabel {{ background: {theme.hex(role)}; color: {letters};"
                       f" border-radius: 7px; padding: 1px 7px; font-size: 11px; font-weight: bold; }}")
    return pill


def heading(text):
    label = QLabel(text)
    label.setStyleSheet(f"QLabel {{ color: {theme.hex('accent')}; font-weight: bold; padding-top: 6px; }}")
    return label


def bullets(lines):
    """One paragraph per line, each with its own bullet, so a long line wraps under itself and not under the bullet."""
    box = QWidget()
    rows = QVBoxLayout(box)
    rows.setContentsMargins(6, 0, 0, 0)
    rows.setSpacing(3)
    for line in lines:
        row = QHBoxLayout()
        row.setContentsMargins(0, 0, 0, 0)
        row.setSpacing(6)
        dot = QLabel("•")
        dot.setAlignment(Qt.AlignTop | Qt.AlignLeft)
        row.addWidget(dot)
        text = QLabel(line, wordWrap=True, textFormat=Qt.RichText)
        text.setAlignment(Qt.AlignTop | Qt.AlignLeft)
        row.addWidget(text, 1)
        rows.addLayout(row)
    return box


def controls_table(controls):
    """The keys and what they do, keys on the left in a pill, in the order they are written."""
    box = QWidget()
    rows = QVBoxLayout(box)
    rows.setContentsMargins(6, 0, 0, 0)
    rows.setSpacing(3)
    for keys, what in controls:
        row = QHBoxLayout()
        row.setContentsMargins(0, 0, 0, 0)
        row.setSpacing(8)
        key = QLabel(keys)
        key.setAlignment(Qt.AlignTop | Qt.AlignLeft)
        key.setStyleSheet(f"QLabel {{ background: {theme.hex('pill_bg')}; color: {theme.hex('pill_fg')};"
                          f" border: 1px solid {theme.hex('pill_edge')}; border-radius: 4px; padding: 1px 6px; }}")
        key.setMinimumWidth(150)
        row.addWidget(key)
        row.addWidget(QLabel(what, wordWrap=True), 1)
        rows.addLayout(row)
    return box


def line():
    return QFrame(frameShape=QFrame.HLine, frameShadow=QFrame.Sunken)


class HelpWindow(QDialog):
    """The quick guide of one view or tool.

    `entry`: a `view_help.ENTRIES` value. `extra`: a widget shown under the sections (the databases put the state of their
    file there). `extra_buttons`: buttons added beside Close.
    """

    def __init__(self, parent, view, entry, extra=None, extra_buttons=()):
        super().__init__(parent)
        self.setWindowTitle(f"{view}: quick guide")
        self.view, self.entry = view, entry
        inside = QWidget()
        body = QVBoxLayout(inside)
        body.setContentsMargins(16, 14, 16, 14)
        body.setSpacing(6)

        title = QLabel(view)
        title.setStyleSheet("QLabel { font-size: 17px; font-weight: bold; }")
        body.addWidget(title)
        body.addWidget(QLabel(entry.one_line, wordWrap=True))
        body.addWidget(line())
        for name, lines in (("What you see", entry.see), ("What you can do", entry.do), ("Good to know", entry.good)):
            if lines:
                body.addWidget(heading(name))
                body.addWidget(bullets(lines))
        if entry.controls:
            body.addWidget(heading("Controls"))
            body.addWidget(controls_table(entry.controls))
        if extra is not None:
            body.addWidget(line())
            body.addWidget(extra)
        body.addStretch(1)

        scroll = QScrollArea()
        scroll.setWidget(inside)
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QFrame.NoFrame)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(scroll, 1)

        buttons = QDialogButtonBox(QDialogButtonBox.Close)
        buttons.rejected.connect(self.reject)
        self.read_more = QPushButton(f"Read the full section ({entry.section})")
        self.read_more.clicked.connect(self.open_guide)
        buttons.addButton(self.read_more, QDialogButtonBox.ActionRole)
        for button in extra_buttons:
            buttons.addButton(button, QDialogButtonBox.ActionRole)
        foot = QWidget()
        foot_row = QHBoxLayout(foot)
        foot_row.setContentsMargins(12, 6, 12, 10)
        foot_row.addWidget(buttons)
        layout.addWidget(line())
        layout.addWidget(foot)

        # The height the text really needs once every line is wrapped at this width. sizeHint answers for one long line per
        # bullet (far too tall, so the window would open with empty room under the last line); the layout's minimum is the
        # wrapped height.
        inside.setFixedWidth(WIDTH - 2 * FRAME)
        needed = inside.layout().totalHeightForWidth(WIDTH - 2 * FRAME)
        inside.setMinimumWidth(0)
        inside.setMaximumWidth(16777215)
        self.resize(WIDTH, min(needed + foot.sizeHint().height() + 2 * FRAME, MAX_HEIGHT))

    def open_guide(self):
        """Open the view's section: the guide that travels with the program, else its page on GitHub."""
        QDesktopServices.openUrl(tutorial.guide_url(self.entry.anchor))
