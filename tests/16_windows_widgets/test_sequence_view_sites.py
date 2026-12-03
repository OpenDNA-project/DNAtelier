"""A site between two bases (`340^341`) in the sequence view, driven as a user does: the bar that is drawn, the click on it, the right-click menu.

The only tests that build a real widget (offscreen); the rest of the suite stays below the window."""



import random
from types import SimpleNamespace

import pytest
from PySide6.QtCore import QPoint, Qt, QTimer
from PySide6.QtWidgets import QApplication, QDialog

from dnatelier_core import Document
from editor import Editor
import search
from search_bar import SearchBar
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


def test_16_03_a_click_past_the_end_of_a_row_gives_nothing_of_the_next_row(app, tmp_path):
    """A feature or primer at the start of row 1 is not under a click in the blank right of row 0, and the one at the end of row 0 is not under
    a click in the left margin of row 1: the column is kept inside the row. (Both lanes sit at the same height, which is what lets the
    wrong row's feature through.)"""
    rng = random.Random(3)
    seq = "".join(rng.choice("ACGT") for _ in range(400))
    doc = Document.new_sequence("s", seq, False)
    bpl = view_of("100^101", False, tmp_path).bases_per_line()
    doc.add_features([("misc_feature", f"{bpl - 9}..{bpl}", [("label", "end of row 0")]),
                      ("misc_feature", f"{bpl + 1}..{bpl + 9}", [("label", "start of row 1")])])
    editor = Editor(doc, tmp_path / "s.gb")
    editor.set_extra([("fwd0", seq[bpl - 23:bpl - 3]), ("fwd1", seq[bpl + 3:bpl + 23])])
    editor.primer_sites = [s for s in editor.primer_sites if not s.tail]   # (the shorter partial matches of the same primers are left out)
    editor._pack_primers()
    editor.set_cursor(5)
    view = SequenceView(editor)
    view.resize(1000, 1600)
    view.show()
    QApplication.processEvents()
    end0, start1 = [f.index for f in doc.features()]
    right_of_row = view.left + (bpl + 1.5) * view.cw
    left_of_row = view.left - 1.5 * view.cw
    y0 = int(view.offset(0) + view._parts(0)[3] + view.lane_h // 2)
    y1 = int(view.offset(1) + view._parts(1)[3] + view.lane_h // 2)
    assert view.feature_at(view.left + (bpl - 1.5) * view.cw, y0) == end0 and view.feature_at(view.left + 1.5 * view.cw, y1) == start1
    assert view.feature_at(right_of_row, y0) is None, "right of the last base of row 0"
    assert view.feature_at(left_of_row, y1) is None, "left of the first base of row 1"
    assert editor.primer_lanes == {"fwd0#0": 0, "fwd1#0": 0}
    p0 = int(view.offset(0) + view._primer_lane_top(0, 1, 0) + view.primer_h // 2)
    p1 = int(view.offset(1) + view._primer_lane_top(1, 1, 0) + view.primer_h // 2)
    assert view.primer_at(view.left + (bpl - 5.5) * view.cw, p0) == "fwd0#0" and view.primer_at(view.left + 5.5 * view.cw, p1) == "fwd1#0"
    assert view.primer_at(view.left + (bpl + 4.5) * view.cw, p0) is None, "right of the last base of row 0"
    assert view.primer_at(view.left - 4.5 * view.cw, p1) is None, "left of the first base of row 1"


def test_16_04_end_puts_the_cursor_at_the_end_of_its_row_and_stays_there(app, tmp_path):
    """End goes to the last position drawn on the row (before its last base, since a position at the row end is drawn on the next
    row) and pressing it again changes nothing; on the last row it goes after the last base; with Shift the selection takes the row's last base
    too; Home goes back to the row start."""
    view = view_of("100^101", False, tmp_path)
    ed, bpl = view.editor, view.bases_per_line()
    for _ in range(2):
        view._move(Qt.Key_End, False)
        assert ed.start == ed.end == bpl - 1
    view._move(Qt.Key_Home, False)
    assert ed.start == 0
    view._move(Qt.Key_End, True)
    assert (ed.start, ed.end) == (0, bpl)
    ed.set_cursor(3 * bpl + 2)
    view._move(Qt.Key_End, False)
    assert ed.start == min(400, 4 * bpl - 1)


def test_16_05_next_and_previous_hit_of_a_file_search_follow_the_order_of_the_records_then_the_position(app):
    """Hits of the records of one file arrive record by record, in any order (the open record first); the list is kept in the order of the
    records of the file, then by position, so that Next goes to the nearest hit after the cursor and Previous to the one before it."""
    bar = SearchBar(SimpleNamespace())
    token = object()
    bar.editor = SimpleNamespace(fasta_record="a", start=0, end=0, set_search_hits=lambda hits: None)
    bar.rank, bar.file_path, bar.token, bar.total = {"a": 0, "b": 1, "c": 2}, "f.gb", token, 3
    for record, starts in (("c", [4]), ("a", [30, 10]), ("b", [7])):   # the order the records answered in
        bar._found(token, record, [search.hit(s, s + 2, "dna", "x", record=record) for s in starts])
    assert [(h.record, h.start) for h in bar.hits] == [("a", 10), ("a", 30), ("b", 7), ("c", 4)]
    assert bar.hits[bar._pick(1)].start == 10, "from the start of record a: its first hit"
    bar.editor.start = bar.editor.end = 11
    assert [bar.hits[bar._pick(d)].start for d in (1, -1)] == [30, 10]
    bar.editor.fasta_record, bar.editor.start, bar.editor.end = "c", 4, 6
    assert [(bar.hits[bar._pick(d)].record) for d in (1, -1)] == ["a", "b"], "Next wraps to the first record; Previous goes to the one before"


def test_16_06_compare_two_sequences_says_they_were_compared_as_linear_sequences(app, tmp_path):
    """Compare A with B (paired mode of the local alignment window) writes its status line: the sizes, the identity over the columns and the
    note that the two were compared as linear sequences (a circle's origin is not looked across); the same sequence in both is 100 %."""
    from PySide6.QtWidgets import QWidget
    from local_align import LocalAlignDialog
    seq = "ACGTTGCAAGCTTGGATCCAGGCATTCGA" * 2   # 58 bases
    editor = Editor(Document.new_sequence("s", SEQ, True), tmp_path / "s.gb")
    dialog = LocalAlignDialog(QWidget(), editor)
    dialog.paired.setChecked(True)
    dialog.query.setPlainText(seq)
    dialog.query_b.setPlainText(seq)
    dialog.run()
    status = dialog.status.text()
    assert "A 58 bp, B 58 bp: 100.0 % identity over 58 columns" in status
    assert status.endswith("Compared as linear sequences."), status
