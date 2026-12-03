"""The one colour picker: every place that asks for a colour goes through get_color().

Three tabs: Defaults (the standard colour of each annotation type, which can be changed there: see colors.py), Swatches (a fixed
grid of good-looking colours) and Custom (Qt's own picker). The Defaults and Swatches tabs end with the recent custom colours. The
same list of defaults is the General → Colors page of Settings (KindList)."""
from PySide6.QtCore import QSize, Qt, Signal
from PySide6.QtGui import QColor, QIcon, QPalette, QPixmap
from PySide6.QtWidgets import (
    QColorDialog, QDialog, QDialogButtonBox, QGridLayout, QHBoxLayout, QLabel, QListView, QListWidget, QListWidgetItem,
    QPushButton,
    QTabWidget, QToolButton, QVBoxLayout, QWidget,
)

import button_style
import colors
import tool_settings

DEFAULTS, SWATCHES, CUSTOM = range(3)   # the tabs


def _icon(color, size=14):
    pix = QPixmap(size, size)
    pix.fill(QColor(color))
    return QIcon(pix)


def get_color(initial, parent=None, title="Choose a Colour", defaults=True):
    """Ask for a colour, like QColorDialog.getColor: the colour picked, or an invalid QColor when cancelled.
    `defaults` False: only the Custom tab (what changing a default colour opens, so the picker never opens itself)."""
    dialog = ColorDialog(QColor(initial), parent, title, defaults)
    return dialog.color if dialog.exec() else QColor()


class KindList(QWidget):
    """The annotation types with their standard colours. Changes wait for save() (OK on the Settings page or in the picker).
    `picked(color)`: a type was selected; `chosen()`: one was double-clicked."""
    picked = Signal(str)
    chosen = Signal()

    def __init__(self, parent=None):
        super().__init__(parent)
        self.shown = {k: colors.kind(k) for k in colors.KIND_DEFAULTS}   # what the list shows: saved, then edited
        self.list = QListWidget()
        self.list.setIconSize(QSize(14, 14))
        self.list.currentItemChanged.connect(self._select)
        self.list.itemDoubleClicked.connect(lambda _: self.chosen.emit())
        for k in colors.KIND_DEFAULTS:
            self.list.addItem(QListWidgetItem(k))
        self.change = QPushButton("Change…", toolTip="Change the standard colour of the selected type", clicked=self._change)
        self.reset = QPushButton("Reset", toolTip="Put the selected type back to its default colour", clicked=self._reset)
        row = QHBoxLayout()
        row.addWidget(self.change)
        row.addWidget(self.reset)
        row.addStretch()
        note = QLabel("The colour of a feature of each type that has no colour of its own.", wordWrap=True)
        note.setForegroundRole(QPalette.PlaceholderText)
        column = QVBoxLayout(self)
        column.setContentsMargins(0, 0, 0, 0)
        column.addWidget(note)
        column.addWidget(self.list)
        column.addLayout(row)
        self._paint()
        # every type in view at once: 3 columns filled top to bottom, sized to their contents (no scroll bar)
        self.list.setFlow(QListView.TopToBottom)
        self.list.setWrapping(True)
        self.list.setUniformItemSizes(True)
        self.list.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        self.list.setVerticalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        cell = QSize(self.list.sizeHintForColumn(0) + 16, self.list.sizeHintForRow(0))
        self.list.setGridSize(cell)
        frame = 2 * self.list.frameWidth()
        self.list.setFixedSize(3 * cell.width() + frame, -(-self.list.count() // 3) * cell.height() + frame + 2)

    def _paint(self):
        for i in range(self.list.count()):
            item = self.list.item(i)
            item.setIcon(_icon(self.shown[item.text()]))
            item.setToolTip(self.shown[item.text()])

    def kind(self):
        item = self.list.currentItem()
        return item.text() if item else None

    def _select(self, item, _previous=None):
        if item:
            self.picked.emit(self.shown[item.text()])

    def select_color(self, color):
        """Select the first type whose colour is `color` (nothing if none is)."""
        self.list.blockSignals(True)
        self.list.setCurrentItem(next((self.list.item(i) for i in range(self.list.count())
                                       if self.shown[self.list.item(i).text()] == color), None))
        self.list.blockSignals(False)

    def _change(self):
        kind = self.kind()
        if kind:
            picked = get_color(self.shown[kind], self, f"Standard colour of {kind}", defaults=False)
            if picked.isValid():
                self.shown[kind] = picked.name()
                self._paint()
                self._select(self.list.currentItem())

    def _reset(self):
        kind = self.kind()
        if kind:
            self.shown[kind] = colors.KIND_DEFAULTS[kind]
            self._paint()
            self._select(self.list.currentItem())

    def defaults(self):   # the Settings page's Restore Defaults
        self.shown = dict(colors.KIND_DEFAULTS)
        self._paint()

    def save(self):
        changed = False
        for k, c in self.shown.items():
            if c != colors.kind(k):
                colors.set_kind(k, c)
                changed = True
        if changed:
            tool_settings.notifier.changed.emit(colors.TOOL)
        return True


class _Swatch(QToolButton):
    doubled = Signal()

    def mouseDoubleClickEvent(self, event):
        self.doubled.emit()


class _Recent(QWidget):
    """The recent custom colours, one small button each."""
    picked = Signal(str)
    cleared = Signal()

    def __init__(self):
        super().__init__()
        self.row = QHBoxLayout(self)
        self.row.setContentsMargins(0, 0, 0, 0)
        self.refresh()

    def refresh(self):
        while self.row.count():
            w = self.row.takeAt(0).widget()
            if w:
                w.deleteLater()
        self.row.addWidget(QLabel("Recent:"))
        for c in colors.recent():
            b = QToolButton(icon=_icon(c, 18), toolTip=c, autoRaise=True)
            b.setIconSize(QSize(18, 18))
            b.clicked.connect(lambda _=False, c=c: self.picked.emit(c))
            self.row.addWidget(b)
        self.row.addStretch()
        if colors.recent():
            self.row.addWidget(QPushButton("Clear", clicked=self._clear))

    def _clear(self):
        colors.set_recent([])
        self.cleared.emit()


class ColorDialog(QDialog):
    def __init__(self, initial, parent, title, defaults=True):
        super().__init__(parent)
        self.setWindowTitle(title)
        self.color = initial if initial.isValid() else QColor("white")
        self.defaults = defaults
        self.custom = QColorDialog(self.color)   # Qt's picker, inside this dialog (its own buttons hidden)
        self.custom.setWindowFlags(Qt.Widget)
        self.custom.setOptions(QColorDialog.NoButtons | QColorDialog.DontUseNativeDialog)
        self.custom.currentColorChanged.connect(self._set)
        buttons = button_style.dialog(QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel))
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        layout = QVBoxLayout(self)
        if not defaults:
            layout.addWidget(self.custom)
        else:
            self.recents = [_Recent(), _Recent()]
            for r in self.recents:
                r.picked.connect(self._pick)
                r.cleared.connect(lambda: [x.refresh() for x in self.recents])
            self.kinds = KindList()
            self.kinds.picked.connect(self._pick)
            self.kinds.chosen.connect(self.accept)
            self.kinds.select_color(self.color.name())
            self.tabs = QTabWidget()
            self.tabs.addTab(self._tab(self.kinds, self.recents[0]), "Defaults")
            self.tabs.addTab(self._tab(self._grid(), self.recents[1]), "Swatches")
            self.tabs.addTab(self.custom, "Custom")
            self.tabs.setCurrentIndex(tool_settings.value(colors.TOOL, "tab"))
            layout.addWidget(self.tabs)
        layout.addWidget(buttons)

    @staticmethod
    def _tab(body, recent):
        tab = QWidget()
        column = QVBoxLayout(tab)
        column.addWidget(body)
        column.addWidget(recent)
        return tab

    def _grid(self):
        grid = QWidget()
        cells = QGridLayout(grid)
        for i, c in enumerate(colors.SWATCHES):
            b = _Swatch(icon=_icon(c, 24), toolTip=c)
            b.setIconSize(QSize(24, 24))
            b.clicked.connect(lambda _=False, c=c: self._pick(c))
            b.doubled.connect(self.accept)
            cells.addWidget(b, i // 10, i % 10)
        cells.setRowStretch(cells.rowCount(), 1)
        return grid

    def _set(self, color):
        self.color = color

    def _pick(self, color):
        self.custom.setCurrentColor(QColor(color))   # (it calls _set)
        self.color = QColor(color)

    def accept(self):
        if self.defaults:
            self.kinds.save()
            hexed = self.color.name()
            if hexed not in colors.SWATCHES and hexed not in (colors.kind(k) for k in colors.KIND_DEFAULTS):
                colors.remember(hexed)
        super().accept()

    def done(self, result):
        if self.defaults and self.tabs.currentIndex() != tool_settings.value(colors.TOOL, "tab"):
            tool_settings.set_value(colors.TOOL, "tab", self.tabs.currentIndex())
        super().done(result)
