"""A PDB or mmCIF file of the user's, opened to look at (Import > Proteins > Structure File): a tab of the window, the 3D view and under it
the Complex section.

It belongs to no protein of any file (nothing is asked online, nothing is matched), so every chain is listed in the Complex section as a
chain of its own, whatever it is: the target and the binder designed for it, DNA, a ligand. The two selections of the Protein panel
collapse into one here, the 3D-only selection (complex_view.ExtraSelection): letters of a chain, a chip, a click in 3D. The window's menus,
Settings and shortcuts work around it as around any tab; the buttons above are those of the 3D Structure window (the page in the browser,
the file as PDB).
"""
from pathlib import Path

from PySide6.QtCore import Qt
from PySide6.QtWidgets import QHBoxLayout, QPushButton, QScrollArea, QSplitter, QVBoxLayout, QWidget

from complex_view import ComplexSection, ExtraSelection
from structure_dialog import open_page, save_pdb_as
from structure_view import StructureView


class StructureTab(ExtraSelection, QWidget):
    def __init__(self, found, name):
        """`found`: the structure.Structure of the file (structure.from_file) called `name`."""
        super().__init__()
        self.found, self.name, self.extra = found, name, set()
        self.view3d = StructureView(closable=False)   # (the tab's own ✕ closes it: hiding the view would leave nothing)
        self.complex = ComplexSection()
        self.wire_extra()
        self.view3d.set_structure(found, "")
        canvas = self.view3d.canvas
        self.complex.set_model(canvas.model, canvas.partners, canvas.water)
        browser = QPushButton("Open 3D View in the Browser", toolTip="A self-contained page (3Dmol.js) with a molecular surface; nothing is sent",
                              clicked=lambda: open_page(self, found, name, found.pdb))
        save = QPushButton("Save PDB…", toolTip="The structure as a PDB file (an mmCIF file is converted)",
                           clicked=lambda: save_pdb_as(self, found, Path(name).stem))
        buttons = QHBoxLayout()
        buttons.addWidget(browser)
        buttons.addWidget(save)
        buttons.addStretch(1)
        scroll = QScrollArea(widgetResizable=True)   # (a file of twenty chains is a long section)
        scroll.setWidget(self.complex)
        split = QSplitter(Qt.Vertical)
        split.addWidget(self.view3d)
        split.addWidget(scroll)
        split.setStretchFactor(0, 1)
        split.setSizes([560, 190])
        layout = QVBoxLayout(self)
        layout.addLayout(buttons)
        layout.addWidget(split)
