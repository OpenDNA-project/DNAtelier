"""The Complex section of the Protein panel, under the protein's letters while a 3D view is shown: what else the structure holds.

One read-only, wrapped block of letters per partner chain (another protein, DNA or RNA: structure.partner_chains), headed by its chain,
its name in the file and its length; a row of chips for the ligands (their full name on hover); and a switch for the water. Selecting
letters of a partner chain or clicking a chip makes the 3D-only selection of the panel: it never reaches the file's selection. A chip's
right-click menu selects the residues around the ligand (its binding site), centres the 3D view on it, or hides it. The section folds
away, and starts folded when the structure has neither a partner chain nor a ligand.
"""
from PySide6.QtCore import Qt, Signal
from PySide6.QtGui import QPalette, QTextOption
from PySide6.QtWidgets import (
    QApplication, QCheckBox, QLabel, QListWidget, QListWidgetItem, QMenu, QPlainTextEdit, QSizePolicy, QToolButton, QVBoxLayout, QWidget,
)

from editor import mono_font


class ComplexSection(QWidget):
    residues_picked = Signal(list)     # indices in model.residues of the letters selected in a partner chain ([]: none)
    ligand_picked = Signal(str, bool)  # a chip clicked: its key, Ctrl or Shift held (add to the selection)
    site_asked = Signal(str)           # Select the Residues Around It
    centre_asked = Signal(str)         # Centre on It
    shown_changed = Signal(str, bool)  # a ligand shown or hidden
    water_changed = Signal(bool)
    cleared = Signal()                 # Esc: the 3D-only selection is cleared

    def __init__(self):
        super().__init__()
        self.fold = QToolButton(text="Complex", checkable=True, checked=True, autoRaise=True, toolButtonStyle=Qt.ToolButtonTextBesideIcon,
                                toolTip="The other chains and the ligands of the structure: click to fold or unfold")
        self.fold.toggled.connect(self._folded)
        self.body = QWidget()
        self.rows = QVBoxLayout(self.body)
        self.rows.setContentsMargins(12, 0, 0, 0)
        self.rows.setSpacing(2)
        self.ligands = QListWidget(flow=QListWidget.LeftToRight, wrapping=True, resizeMode=QListWidget.Adjust, spacing=3,
                                   selectionMode=QListWidget.ExtendedSelection, contextMenuPolicy=Qt.CustomContextMenu)
        self.ligands.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Fixed)
        self.ligands.setFixedHeight(56)
        self.ligands.itemClicked.connect(self._chip_clicked)
        self.ligands.customContextMenuRequested.connect(self._chip_menu)
        self.water = QCheckBox("Show water", toolTip="The water molecules of the file, as small red balls")
        self.water.toggled.connect(self.water_changed)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 4, 0, 0)
        layout.setSpacing(2)
        layout.addWidget(self.fold, 0, Qt.AlignLeft)
        layout.addWidget(self.body)
        self.blocks, self.model = [], None   # [(QPlainTextEdit, [indices in model.residues])]

    def _folded(self, open_):
        self.fold.setArrowType(Qt.DownArrow if open_ else Qt.RightArrow)
        self.body.setVisible(open_)

    def set_model(self, model, partners, water_shown, hidden=()):
        """Show the partner chains (`partners`: chain names) and the ligands of `model`."""
        self.model = model
        while self.rows.count():
            w = self.rows.takeAt(0).widget()
            if w is not None and w not in (self.ligands, self.water):
                w.deleteLater()
        self.blocks = []
        font = mono_font(max(9, round(self.font().pointSizeF())))
        for chain in partners:
            ks = [k for k, r in enumerate(model.residues) if r.chain == chain]
            unit = "aa" if model.residues[ks[0]].kind == "protein" else "nt"
            kind = {"dna": "DNA", "rna": "RNA"}.get(model.residues[ks[0]].kind, "")
            name = model.names.get(chain, "")
            head = QLabel(" · ".join(x for x in (f"<b>Chain {chain}</b>", kind, name.capitalize() if name else "", f"{len(ks):,} {unit}") if x))
            text = QPlainTextEdit("".join(model.residues[k].aa for k in ks), readOnly=True, lineWrapMode=QPlainTextEdit.WidgetWidth,
                                  toolTip="Select letters to highlight them in 3D (this never selects anything in the sequence)")
            text.setWordWrapMode(QTextOption.WrapAnywhere)
            text.setFont(font)
            text.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Fixed)
            text.setFixedHeight(text.fontMetrics().lineSpacing() * min(4, 1 + len(ks) // 60) + 12)
            text.selectionChanged.connect(lambda t=text: self._letters_selected(t))
            self.blocks.append((text, ks))
            self.rows.addWidget(head)
            self.rows.addWidget(text)
        self.ligands.clear()
        for m in model.ligands:
            item = QListWidgetItem(m.key, self.ligands)
            item.setData(Qt.UserRole, m.key)
            item.setToolTip((m.full.capitalize() + " · " if m.full else "") + f"{len(m.atoms)} atom{'s' if len(m.atoms) > 1 else ''}: "
                            "click to highlight it in 3D, right-click for more")
            self._mark_hidden(item, m.key in hidden)
        if model.ligands:
            self.rows.addWidget(QLabel("<b>Ligands</b>"))
            self.rows.addWidget(self.ligands)
        self.ligands.setVisible(bool(model.ligands))
        self.water.blockSignals(True)
        self.water.setChecked(water_shown)
        self.water.setText(f"Show water ({len(model.water):,})")
        self.water.blockSignals(False)
        self.water.setVisible(bool(model.water))
        if model.water:
            self.rows.addWidget(self.water)
        self.fold.setChecked(bool(partners or model.ligands))
        self._folded(self.fold.isChecked())

    def _mark_hidden(self, item, hidden):
        item.setData(Qt.UserRole + 1, hidden)
        item.setForeground(self.palette().color(QPalette.PlaceholderText if hidden else QPalette.Text))
        font = item.font()
        font.setStrikeOut(hidden)
        item.setFont(font)

    def _letters_selected(self, text):
        ks = next(ks for t, ks in self.blocks if t is text)
        cursor = text.textCursor()
        for other, _ in self.blocks:   # one partner chain's letters at a time
            if other is not text:
                _select(other, 0, 0)
        self.ligands.clearSelection()
        self.residues_picked.emit(ks[cursor.selectionStart():cursor.selectionEnd()])   # (a click that leaves none clears it)

    def keyPressEvent(self, event):
        if event.key() == Qt.Key_Escape:
            self.cleared.emit()
        else:
            super().keyPressEvent(event)

    def _chip_clicked(self, item):
        add = bool(QApplication.keyboardModifiers() & (Qt.ControlModifier | Qt.ShiftModifier))
        self.ligand_picked.emit(item.data(Qt.UserRole), add)

    def _chip_menu(self, pos):
        item = self.ligands.itemAt(pos)
        if item is None:
            return
        key, hidden = item.data(Qt.UserRole), bool(item.data(Qt.UserRole + 1))
        menu = QMenu(self)
        menu.addAction("Select the Residues Around It", lambda: self.site_asked.emit(key))
        menu.addAction("Centre on It", lambda: self.centre_asked.emit(key))
        menu.addSeparator()
        menu.addAction("Show" if hidden else "Hide", lambda: self.set_hidden(key, not hidden))
        menu.exec(self.ligands.viewport().mapToGlobal(pos))

    def set_hidden(self, key, hidden):
        for n in range(self.ligands.count()):
            if self.ligands.item(n).data(Qt.UserRole) == key:
                self._mark_hidden(self.ligands.item(n), hidden)
        self.shown_changed.emit(key, not hidden)

    def show_selected(self, extra):
        """Mark what the 3D-only selection holds: its ligands' chips selected, and in each partner chain the letters from its first
        residue selected to its last (a text selects one stretch)."""
        self.ligands.blockSignals(True)
        for n in range(self.ligands.count()):
            self.ligands.item(n).setSelected(self.ligands.item(n).data(Qt.UserRole) in extra)
        self.ligands.blockSignals(False)
        for text, ks in self.blocks:
            mine = [n for n, k in enumerate(ks) if k in extra]
            _select(text, mine[0] if mine else 0, mine[-1] + 1 if mine else 0)


def _select(text, start, end):
    """Select the letters [start, end) of `text` (none when equal), as the program does: no signal."""
    cursor = text.textCursor()
    if (cursor.selectionStart(), cursor.selectionEnd()) != (start, end) and (start != end or cursor.hasSelection()):
        cursor.setPosition(start)
        cursor.setPosition(end, cursor.MoveMode.KeepAnchor)
        text.blockSignals(True)
        text.setTextCursor(cursor)
        text.blockSignals(False)

