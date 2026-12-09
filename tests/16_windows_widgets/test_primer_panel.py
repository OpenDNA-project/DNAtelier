"""The Primers panel and the New Primer dialog, driven as a user does (offscreen)."""
import random

import pytest
from PySide6.QtWidgets import QApplication

from dnatelier_core import Document
from editor import Editor
from primer_db import BINDING
from primer_panel import PrimerDialog, PrimerPanel
import tool_settings

rng = random.Random(7)
PRIMER = "".join(rng.choice("ACGT") for _ in range(25))
ALMOST = PRIMER[:3] + {"A": "C", "C": "A", "G": "T", "T": "G"}[PRIMER[3]] + PRIMER[4:]   # 1 mismatch, far from the 3' end
SEQ = "".join(rng.choice("ACGT") for _ in range(100)) + ALMOST + "".join(rng.choice("ACGT") for _ in range(200)) \
    + PRIMER + "".join(rng.choice("ACGT") for _ in range(100))


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


def test_16_22_a_primer_lists_its_best_site_first_and_a_click_selects_it(app, tmp_path):
    """A primer that binds at 101 with a mismatch and at 326 exactly: its sites are listed best first, and a click on its (collapsed) row
    selects 326..350, not the first site. Settings > Primers can list them along the sequence; the click still selects the best."""
    editor = Editor(Document.new_sequence("s", SEQ, False), tmp_path / "s.gb")
    editor.set_extra([("p", PRIMER)])
    sites = sorted((s.start, s.mismatches) for s in editor.primer_sites if s.label == "p")
    assert sites == [(100, 1), (325, 0)]
    panel = PrimerPanel(editor)
    top = next(panel.tree.topLevelItem(i) for i in range(panel.tree.topLevelItemCount()) if panel.tree.topLevelItem(i).text(0) == "p")
    assert [top.child(i).text(0) for i in range(top.childCount())] == ["326–350 →", "101–125 →"], "best first"
    panel.tree.setCurrentItem(top)
    assert (editor.start, editor.end) == (325, 350)
    with tool_settings.override({(BINDING, "sites_by_position"): True}):   # Settings > Primers: along the sequence
        panel.reload()
        top = panel.tree.topLevelItem(0)
        assert [top.child(i).text(0) for i in range(top.childCount())] == ["101–125 →", "326–350 →"]
        panel.tree.setCurrentItem(None)
        panel.tree.setCurrentItem(top)
        assert (editor.start, editor.end) == (325, 350), "still the best site"


def test_16_23_a_new_primer_has_its_name_selected_so_typing_replaces_it(app, tmp_path):
    """Ctrl+R on a selection: the dialog opens with the name box focused and all of its text selected."""
    editor = Editor(Document.new_sequence("s", SEQ, False), tmp_path / "s.gb")
    editor.select(325, 350)
    dialog = PrimerDialog(None, editor)
    dialog.show()
    QApplication.processEvents()
    assert dialog.focusWidget() is dialog.name
    assert dialog.name.selectedText() == dialog.name.text() != ""
    assert dialog.sequence.text().upper() == PRIMER
