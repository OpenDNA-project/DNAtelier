"""A PDB or mmCIF file of the user's, opened to look at (Import > Proteins > Structure File): a tab of the window, the 3D view and under it
the Complex section.

It belongs to no protein of any file (nothing is asked online, nothing is matched), so every chain is listed in the Complex section as a
chain of its own, whatever it is: the target and the binder designed for it, DNA, a ligand. The two selections of the Protein panel
collapse into one here, the 3D-only selection: letters of a chain, a chip, a click in 3D. The window's menus, Settings and shortcuts work
around it as around any tab; the buttons above are those of the 3D Structure window (the page in the browser, the file as PDB).
"""
from pathlib import Path

from PySide6.QtCore import Qt, QUrl
from PySide6.QtGui import QDesktopServices
from PySide6.QtWidgets import QFileDialog, QHBoxLayout, QMessageBox, QPushButton, QScrollArea, QSplitter, QVBoxLayout, QWidget

import structure
import tool_settings
from complex_view import ComplexSection
from structure_view import TOOL, StructureView


class StructureTab(QWidget):
    let_go_on_close = True   # (workspace.close_tab deletes it: one tab for each file)

    def __init__(self, found, name):
        """`found`: the structure.Structure of the file (structure.from_file) called `name`."""
        super().__init__()
        self.found, self.name, self.extra = found, name, set()
        self.view, self.complex = StructureView(), ComplexSection()
        self.view.close_button.hide()   # (the tab's own ✕ closes it: hiding the view would leave nothing)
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
        browser = QPushButton("Open 3D View in the Browser", toolTip="A self-contained page (3Dmol.js) with a molecular surface; nothing is sent",
                              clicked=self.open_in_browser)
        save = QPushButton("Save PDB…", toolTip="The structure as a PDB file (an mmCIF file is converted)", clicked=self.save_pdb)
        buttons = QHBoxLayout()
        buttons.addWidget(browser)
        buttons.addWidget(save)
        buttons.addStretch(1)
        scroll = QScrollArea(widgetResizable=True)   # (a file of twenty chains is a long section)
        scroll.setWidget(self.complex)
        split = QSplitter(Qt.Vertical)
        split.addWidget(self.view)
        split.addWidget(scroll)
        split.setStretchFactor(0, 1)
        split.setSizes([560, 190])
        layout = QVBoxLayout(self)
        layout.addLayout(buttons)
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

    def open_in_browser(self):
        try:
            page = structure.cache_key(self.found.pdb, "", "view").with_suffix(".html")
            page.write_text(structure.viewer_html(self.found, self.name), encoding="utf-8")
        except OSError as e:   # a full disk, a cache folder that cannot be written: said, not a traceback
            QMessageBox.warning(self, "3D Structure", f"The 3D page could not be written:\n{e}")
            return
        QDesktopServices.openUrl(QUrl.fromLocalFile(str(page)))

    def save_pdb(self):
        path, _ = QFileDialog.getSaveFileName(self, "Save Structure", f"{Path(self.name).stem}.pdb", "PDB files (*.pdb)")
        if path:
            try:
                Path(path).write_text(self.found.pdb)
            except OSError as e:
                QMessageBox.warning(self, "Save Structure", f"{path}\n\n{e}")
