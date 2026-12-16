"""A PDB or mmCIF file of the user's, opened to look at (Import > Proteins > Structure File): the 3D view and, under it, the Complex section.

It belongs to no protein of any file (nothing is asked online, nothing is matched), so every chain is listed in the Complex section as a
chain of its own, whatever it is: the target and the binder designed for it, DNA, a ligand. The two selections of the Protein panel
collapse into one here, the 3D-only selection: letters of a chain, a chip, a click in 3D.
"""
from PySide6.QtCore import QSize, Qt
from PySide6.QtWidgets import QScrollArea, QSplitter, QVBoxLayout, QWidget

import structure
import tool_settings
from complex_view import ComplexSection
from storage import window_state
from structure_view import TOOL, StructureView


class StructureWindow(QWidget):
    def __init__(self, parent, found, name):
        """`found`: the structure.Structure of the file (structure.from_file) called `name`."""
        super().__init__(parent, Qt.Window)
        self.setAttribute(Qt.WA_DeleteOnClose)
        self.setWindowTitle(name)
        self.settings = window_state("structure_file")
        self.resize(self.settings.value("size", QSize(780, 760), QSize))
        self.extra = set()
        self.view, self.complex = StructureView(), ComplexSection()
        self.view.closed.connect(self.close)
        self.view.extra_picked.connect(self._picked)
        self.view.cleared.connect(lambda: self._set_extra(set()))
        self.complex.residues_picked.connect(lambda ks: self._set_extra(set(ks)))
        self.complex.cleared.connect(lambda: self._set_extra(set()))
        self.complex.ligand_picked.connect(self._picked)
        self.complex.site_asked.connect(self._site)
        self.complex.centre_asked.connect(self.view.canvas.centre_on)
        self.complex.shown_changed.connect(self.view.canvas.set_shown)
        self.complex.water_changed.connect(lambda on: self.view.canvas.set_option("water", on))
        self.view.set_structure(found, "")
        canvas = self.view.canvas
        self.complex.set_model(canvas.model, canvas.partners, canvas.water)
        scroll = QScrollArea(widgetResizable=True)   # (a file of twenty chains is a long section)
        scroll.setWidget(self.complex)
        split = QSplitter(Qt.Vertical)
        split.addWidget(self.view)
        split.addWidget(scroll)
        split.setStretchFactor(0, 1)
        split.setSizes([560, 190])
        layout = QVBoxLayout(self)
        layout.addWidget(split)

    def _set_extra(self, extra):
        self.extra = set(extra)
        self.view.set_extra(self.extra)
        self.complex.show_selected(self.extra)

    def _picked(self, key, add):
        """A residue or a ligand clicked (in 3D or on its chip): the selection, or joins it with `add`."""
        self._set_extra(self.extra ^ {key} if add else {key})

    def _site(self, key):
        """Select the residues, and the other ligands, around the ligand `key` (as the Protein panel does for the chains that are not its protein)."""
        residues, ligands = structure.binding_site(self.view.canvas.model, key, tool_settings.value(TOOL, "radius"))
        self._set_extra(residues | ligands | {key})

    def closeEvent(self, event):
        self.settings.setValue("size", self.size())
        super().closeEvent(event)
