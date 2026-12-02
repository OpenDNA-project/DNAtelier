"""A site between two bases (`340^341`) in the sequence view, driven as a user does: the bar that is drawn, the click on it, the right-click menu.

The only tests that build a real widget (offscreen); the rest of the suite stays below the window."""

import os
import tempfile

os.environ.setdefault("DNATELIER_DATA_DIR", tempfile.mkdtemp(prefix="dnatelier_test_"))

import pytest
from PySide6.QtCore import QPoint, QTimer
from PySide6.QtWidgets import QApplication, QDialog

from dnatelier_core import Document
from editor import Editor
from sequence_view import SequenceView, edit_menu

SEQ = "ACGT" * 100   # 400 bases


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


def view_of(site, circular, tmp_path):
    doc = Document.new_sequence("s", SEQ, circular)
    doc.add_features([("misc_feature", site, [("label", "ins")])])
    editor = Editor(doc, tmp_path / "s.gb")
    editor.set_cursor(5)   # (the blue caret at base 0 would be drawn over a bar there)
    view = SequenceView(editor)
    view.resize(1000, 1600)
    view.show()
    QApplication.processEvents()
    return view


def test_16_01_a_site_between_two_bases_is_drawn_between_them_and_can_be_clicked(app, tmp_path):
    """The bar of a site is in the feature's colour on the line between base k and base k+1, in a lane of its row. A site at the start of a
    row is drawn in that row only, the one after the last base of a line at the end of the last row, the origin of a circle at the start
    of the first. Clicking the bar (a pixel either side as well) gives the feature; clicking the same lane elsewhere gives nothing."""
    bpl = view_of("100^101", False, tmp_path).bases_per_line()
    cases = [   # (location, boundary k on the line, row, column, circular)
        (f"{2 * bpl + 7}^{2 * bpl + 8}", 2 * bpl + 7, 2, 7, False),   # inside a row
        (f"{3 * bpl}^{3 * bpl + 1}", 3 * bpl, 3, 0, False),           # at the start of a row (the row above does not draw it)
        ("400^401", 400, (400 - 1) // bpl, 400 - (400 - 1) // bpl * bpl, False),   # after the last base of a line
        ("400^1", 0, 0, 0, True),                                      # the origin of a circle
    ]
    for loc, k, row, col, circular in cases:
        view = view_of(loc, circular, tmp_path)
        f = view.editor.doc.features()[0]
        assert f.spans == [(k % 400 if circular else k,) * 2], loc
        assert row in view.lane_counts, f"{loc}: a lane is reserved in row {row}"
        assert view.lane_counts.get(row - 1, 0) == 0 or row == 0, f"{loc}: and not in the row before it"
        image = view.viewport().grab().toImage()
        y = int(view.offset(row) + view._parts(row)[3] + view.lane_h // 2) - view.verticalScrollBar().value()
        x = round(view.left + col * view.cw)
        color = view.editor.colors[f.index]
        away = 6 * view.cw if col < 6 else -6 * view.cw
        assert image.pixelColor(x, y).rgb() == color.rgb(), f"{loc}: the bar is in the feature's colour"
        assert image.pixelColor(round(x + away), y).rgb() != color.rgb(), f"{loc}: and only a bar"
        assert [view.feature_at(x + d, y) for d in (-1, 0, 1)] == [f.index] * 3, loc
        assert view.feature_at(x + away, y) is None, f"{loc}: elsewhere in the lane there is nothing"


def test_16_02_right_click_with_the_cursor_between_two_bases_offers_to_add_a_feature_there(app, tmp_path, monkeypatch):
    """The right-click menu of the sequence view with only a cursor (no bases selected) has "Add Feature Between Bases…"; it opens the
    New Feature dialog on the site at the cursor (`200^201`) and accepting adds that site. With bases selected it is not in the menu
    (the selection's menu has Add Feature… for them)."""
    import feature_dialog
    view = view_of("100^101", False, tmp_path)
    ed = view.editor

    def shown_menu(act=None):
        """Opens the real menu, reads its entries and, with `act`, chooses that one (a timer: exec() blocks until the menu closes)."""
        seen = {}

        def look():
            menu = QApplication.activePopupWidget()
            seen.update({a.text(): a for a in menu.actions() if a.text()})
            if act:
                seen[act].trigger()
            menu.close()
        QTimer.singleShot(50, look)
        edit_menu(view, ed, QPoint(10, 10), True, view._menu_action)
        return seen

    def accept_it(dialog):   # stands for the user typing a name and pressing OK
        assert dialog.location.text() == "200^201" and dialog.windowTitle() == "New Feature"
        dialog.name.setText("new site")
        dialog.accept()
        return QDialog.Accepted
    monkeypatch.setattr(feature_dialog.FeatureDialog, "exec", accept_it)
    ed.set_cursor(200)
    assert shown_menu("Add Feature Between Bases…")["Add Feature Between Bases…"].isEnabled()
    assert [(f.label, f.spans) for f in ed.doc.features()] == [("ins", [(100, 100)]), ("new site", [(200, 200)])]
    ed.select(10, 20)
    assert "Add Feature Between Bases…" not in shown_menu()
