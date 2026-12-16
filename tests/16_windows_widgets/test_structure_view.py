"""The 3D view of the Protein panel with a complex: its toolbar, the Complex section, and the two selections (offscreen)."""
from pathlib import Path

import pytest
from PySide6.QtCore import QEvent, Qt
from PySide6.QtGui import QDesktopServices, QImage, QTextDocumentFragment
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication, QFileDialog, QPushButton

from dnatelier_core import Document
from editor import Editor
from protein import ProteinView
import structure
import tool_settings
from structure_view import TOOL

DNA = "ATGAAATTTGGTGAAGATCTGTGG"   # M K F G E D L W
THREE = {one: name for name, one in structure.THREE.items() if name != "MSE"}


def atom(serial, res, chain, num, xyz, name="CA", record="ATOM  ", element="C"):
    return (f"{record}{serial:5d}  {name:<3s} {res:>3s} {chain}{num:4d}    {xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}  1.00 50.00"
            f"          {element:>2s}")


def complex_pdb():
    """The protein on chain A (alpha carbons 3.8 Å apart along x) and a copy of it on D, 60 Å off, three bases of DNA on chain B, ATP over residues 3 and 4, a water."""
    lines = [atom(i + 1, THREE[a], "A", i + 1, (3.8 * i, 0, 0)) for i, a in enumerate("MKFGEDLW")]
    lines += [atom(20 + n, "DA", "B", n + 1, (x, 4, 3), "P", element="P") for n, x in enumerate((9, 15.5, 22))]
    lines += [atom(30, "ATP", "A", 900, (8, 0, 3), "PG", "HETATM", "P"), atom(31, "ATP", "A", 900, (10, 0, 3), "O1G", "HETATM", "O"),
              atom(32, "HOH", "A", 901, (40, 40, 40), "O", "HETATM", "O")]
    lines += [atom(40 + i, THREE[a], "D", i + 1, (3.8 * i, 0, 60)) for i, a in enumerate("MKFGEDLW")]   # a copy, far away
    return "\n".join(lines) + "\n"


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


def panel(tmp_path):
    editor = Editor(Document.new_sequence("s", DNA, False), tmp_path / "s.gb")
    editor.select(0, len(DNA))
    view = ProteinView(editor)
    view.refresh(True)
    view._got_structure("MKFGEDLW", structure.Structure(complex_pdb(), "PDB", "PDB 9XYZ", False))
    view.resize(900, 700)
    view.show()
    QApplication.processEvents()
    return editor, view


def test_16_40_the_toolbar_sets_style_and_colouring_follows_settings_and_saves_a_picture_twice_the_size(app, tmp_path):
    """Style and Colouring chosen in the toolbar change the canvas and become the defaults in Settings, and a change on the Settings
    page comes back to the toolbar; Save image writes a PNG twice the view's size."""
    editor, view = panel(tmp_path)
    view3d, canvas = view.view3d, view.view3d.canvas
    try:
        assert (canvas.style, view3d.colour_button.text()) == ("Cartoon", "Rainbow"), "Confidence is Rainbow with no pLDDT"
        next(a for a in view3d.style_button.menu().actions() if a.text() == "Sticks").trigger()
        next(a for a in view3d.colour_menu.actions() if a.text() == "Chain").trigger()
        assert (canvas.style, canvas.colouring, view3d.style_button.text()) == ("Sticks", "Chain", "Sticks")
        assert (tool_settings.value(TOOL, "style"), tool_settings.value(TOOL, "colouring")) == ("Sticks", "Chain")
        assert canvas.scene().atoms, "Sticks draws the atoms"
        tool_settings.set_value(TOOL, "style", "Lines")   # as the Settings page does on OK
        tool_settings.notifier.changed.emit(TOOL)
        assert (canvas.style, view3d.style_button.text()) == ("Lines", "Lines")
        canvas.resize(300, 200)
        path = tmp_path / "view.png"
        assert view3d.save_image(str(path))
        assert QImage(str(path)).size().toTuple() == (600, 400)
    finally:
        for key in ("style", "colouring"):
            tool_settings.unset(TOOL, key)


def test_16_41_partner_chains_and_ligands_make_a_3d_only_selection_and_the_binding_site_selects_codons(app, tmp_path):
    """Letters of the DNA chain or a ligand's chip highlight in 3D and leave the file's selection alone; "Select the residues around
    it" selects the codons of residues 3 and 4 (within 5 Å of the ATP) and puts the base beside it in the 3D-only selection; Esc
    clears only that one."""
    editor, view = panel(tmp_path)
    canvas, section = view.view3d.canvas, view.complex
    assert section.isVisible() and canvas.partners == ["B"] and len(section.blocks) == 1
    moved = []
    editor.selection_changed.connect(lambda: moved.append(1))
    text, ks = section.blocks[0]
    assert text.toPlainText() == "AAA" and ks == [8, 9, 10]
    cursor = text.textCursor()
    cursor.setPosition(0)
    cursor.setPosition(2, cursor.MoveMode.KeepAnchor)
    text.setTextCursor(cursor)
    assert view.extra == {8, 9} and canvas.state().highlight == {8, 9}
    section._chip_clicked(section.ligands.item(0))
    assert view.extra == {"ATP A900"} and canvas.state().ligands_lit == {"ATP A900"}
    view.view3d.canvas.extra_picked.emit(9, False)   # a click on the second base in 3D
    assert view.extra == {9} and text.textCursor().selectedText() == "A", "its letter is marked in the Complex section"
    QTest.keyClick(text, Qt.Key_Escape)
    assert view.extra == set() and not text.textCursor().hasSelection(), "Esc in the Complex section clears it too"
    assert not moved and (editor.start, editor.end) == (0, len(DNA)), "the file's selection never moved"
    view.select_site("ATP A900")
    assert (editor.start, editor.end) == (6, 12), "the codons of F3 and G4"
    assert view.extra == {8, "ATP A900"} and canvas.lit == {2, 3}, "the site on chain A only, not on the copy far from the ATP"
    QTest.keyClick(canvas, Qt.Key_Escape)
    assert view.extra == set() and (editor.start, editor.end) == (6, 12), "Esc clears the 3D-only selection only"
    view.view3d._close()
    assert not section.isVisible() and view.extra == set(), "the Complex section goes with the 3D view"


def test_16_42_the_fields_under_the_buttons_say_what_the_cds_has_and_a_cached_structure_shows_at_once(app, tmp_path, monkeypatch):
    """A CDS with a UniProt db_xref and two PDB links: under Match to UniProt its entry (a link to uniprot.org), under 3D Structure… the
    two entries and the structure shown, which the cache held and the 3D view shows as soon as the CDS is, with nothing asked online;
    the link of that entry shows it again, with no window. A CDS with neither: "not matched", "none yet", no 3D view."""
    monkeypatch.setattr(structure, "fetch", lambda *a, **k: pytest.fail("nothing may be asked online"))
    bare = "ATGGCTGAAAAATTTGGTTAA"   # M A E K F G *
    doc = Document.new_sequence("s", DNA + "TAA" + "GGGGG" + bare, False)
    doc.add_features([("CDS", f"1..{len(DNA) + 3}", [("label", "kin"), ("db_xref", "UniProtKB/Swiss-Prot:P12345"),
                                                     ("db_xref", "PDB:9XYZ"), ("db_xref", "PDB:1ABC")]),
                      ("CDS", f"{len(DNA) + 9}..{len(DNA) + 8 + len(bare)}", [("label", "bare")])])
    structure.store("MKFGEDLW", "", structure.Structure(complex_pdb(), "PDB", "PDB 9XYZ", False, info={"Entry": "9XYZ"}))
    editor = Editor(doc, tmp_path / "s.gb")
    view = ProteinView(editor)
    view.resize(900, 700)
    view.show()
    pick = lambda label: (editor.select_feature(next(f.index for f in editor.features if f.label == label)), view.refresh(True))
    plain = lambda field: QTextDocumentFragment.fromHtml(field.text()).toPlainText()
    pick("kin")
    assert view.match.text() == "Match to UniProt" and view.get_domains_button.text() == "Domains…", "the buttons stay buttons"
    assert plain(view.uniprot_field) == "P12345" and "uniprot.org/uniprotkb/P12345" in view.uniprot_field.text()
    assert plain(view.structure_field) == "shown: 9XYZ · PDB 9XYZ, 1ABC" and plain(view.domains_field) == "none fetched"
    assert view.view3d.isVisibleTo(view) and view.view3d.protein == "MKFGEDLW", "the cached structure, shown at once"
    view.view3d._close()
    view.structure_field.linkActivated.emit("pdb:9XYZ")
    assert view.view3d.isVisibleTo(view) and not view.dialogs, "the cached entry's link shows it again, with no window"
    pick("bare")
    assert (plain(view.uniprot_field), plain(view.structure_field)) == ("not matched", "none yet")
    assert not view.view3d.isVisibleTo(view), "no structure for this protein"


def test_16_43_a_structure_file_opens_as_a_tab_of_the_window_with_every_chain_a_partner(app, tmp_path, monkeypatch):
    """Import > Proteins > Structure File: a tab of the window (even with no file open) with the 3D view, the Complex section and the buttons of
    the 3D Structure window. A file with a target, a binder and an ATP, with no protein: nothing is "in the model", every chain is listed, a
    chip or a click makes the selection, a ligand's site selects the residues around it (the radius of the Settings). The same file twice is
    two tabs; the page opens in the browser and the PDB is saved; a closed tab is forgotten by the window."""
    import main
    monkeypatch.setenv("DNATELIER_DATA_DIR", str(tmp_path / "data"))
    monkeypatch.setattr(tool_settings, "_cache", {})
    path = tmp_path / "design.pdb"
    path.write_text(complex_pdb())
    monkeypatch.setattr(QFileDialog, "getOpenFileName", staticmethod(lambda *a, **k: (str(path), "")))
    page = main.new_window()
    tab = page.import_structure()
    QApplication.processEvents()
    assert page.tool_host.indexOf(tab) >= 0 and page.tool_host.tabText(0) == "design.pdb", "a tab, though no file is open"
    canvas = tab.view3d.canvas
    assert "In the model" not in tab.view3d.shown_fields
    assert canvas.partners == ["A", "B", "D"] and [b[0].toPlainText() for b in tab.complex.blocks] == ["MKFGEDLW", "AAA", "MKFGEDLW"]
    tab._extra_picked("ATP A900", False)
    assert tab.extra == {"ATP A900"}
    tab.select_site("ATP A900")
    assert tab.extra == {2, 3, 8, "ATP A900"}, "residues 3 and 4 of chain A and the first base of the DNA, within the radius"
    tab.complex.cleared.emit()
    assert tab.extra == set()
    opened, saved = [], tmp_path / "saved.pdb"
    monkeypatch.setattr(QDesktopServices, "openUrl", lambda url: opened.append(url.toLocalFile()))
    monkeypatch.setattr(QFileDialog, "getSaveFileName", staticmethod(lambda *a, **k: (str(saved), "")))
    press = lambda text: next(b for b in tab.findChildren(QPushButton) if b.text() == text).click()
    press("Open 3D View in the Browser")
    press("Save PDB…")
    assert "3Dmol" in Path(opened[0]).read_text(encoding="utf-8") and saved.read_text() == tab.found.pdb
    second = page.import_structure()
    assert second is not tab and page.tool_host.tabText(1) == "design.pdb (2)"
    page.tool_host.close_tab(0)
    QApplication.sendPostedEvents(None, QEvent.DeferredDelete)
    assert list(page.tool_tabs) == ["design.pdb (2)"], "the closed tab is let go, not kept"
