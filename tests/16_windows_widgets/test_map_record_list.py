"""The Map's list of the records of a multi-record file, driven as a user does: the filter box, the collapsed group of contigs, a click, Sort.

Builds a real widget (offscreen), so it is in this category."""
import pytest
from PySide6.QtCore import QEvent, QPointF, Qt
from PySide6.QtGui import QKeyEvent, QMouseEvent
from PySide6.QtWidgets import QApplication

import records_list
import tool_settings
from dnatelier_core import Document
from editor import Editor
from map_view import MapView

PLACED = [(f"chr{i}", 1000 - 10 * i) for i in (1, 2, 10)] + [("chrX", 500), ("chrM", 20)]
CONTIGS = [(f"chrUn_KI{i}v1", 50 + i) for i in range(40)]


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


def list_view(tmp_path):
    editor = Editor(Document.new_sequence("chr1", "ACGT" * 50, False), tmp_path / "g.fa")
    editor.fasta_record = "chr1"
    editor.fasta_records = PLACED + CONTIGS
    view = MapView(editor)
    view.resize(500, 700)
    view.show()
    QApplication.processEvents()
    return view


def click(view, line_name):
    """A left click, press and release, on the line of the list that has `line_name` (a record's name or the group heading)."""
    lines = view._lines()
    k = next(i for i, x in enumerate(lines) if x[1] == line_name or (x[0] == "group" and line_name == "group"))
    point = QPointF(100, view._head() + 2 + (k - view._first_row() + 0.5) * view.row_h())
    for kind in (QEvent.MouseButtonPress, QEvent.MouseButtonRelease):
        view.event(QMouseEvent(kind, point, view.mapToGlobal(point), Qt.LeftButton, Qt.LeftButton, Qt.NoModifier))


def test_16_15_the_map_list_filters_groups_the_contigs_and_a_click_opens_a_record(app, tmp_path):
    """Without it a genome's 40 contigs push chr1..chrM out of reach, or typing a name finds nothing."""
    view = list_view(tmp_path)
    opened = []
    view.editor.record_requested.connect(opened.append)
    assert view.filter_box.isVisible() and view.sort_button.isVisible(), "a file of several records has the filter line"
    shown = lambda: [x[1] for x in view._lines() if x[0] == "rec"]
    assert shown() == [n for n, _ in PLACED], "45 records: the contigs start collapsed under one line, the placed ones are listed"
    assert view._lines()[-1] == ("group", 40, False)
    click(view, "group")
    assert shown() == [n for n, _ in PLACED + CONTIGS][:len(shown())] and len(shown()) == 45, "a click on the heading opens the group"
    view.filter_box.setText("chr1")
    assert shown() == ["chr1", "chr10"], "a substring of the name"
    view.filter_box.setText("ki3")
    assert len(shown()) == 11 and ("group", 11, True) in view._lines(), "any case; a match among the contigs opens their group"
    view.filter_box.setText("zzz")
    assert view._lines() == [] and view._rows() == 1, "no match: an empty list with a line saying so"
    view.filter_box.setText("chrX")
    key = lambda k: QKeyEvent(QEvent.KeyPress, k, Qt.NoModifier)
    assert view.eventFilter(view.filter_box, key(Qt.Key_Return))
    QApplication.processEvents()
    assert opened == ["chrX"], "Enter opens the first match"
    view.filter_box.clear()
    click(view, "chr10")
    QApplication.processEvents()
    assert opened == ["chrX", "chr10"], "a click opens the record"
    size = [a for a in view.sort_button.menu().actions() if a.text().startswith("Size")][0]
    size.trigger()   # Sort > Size
    try:
        assert shown()[:3] == ["chr1", "chr2", "chr10"] and view.sort_button.text().startswith("Sort: Size")
        assert not view._plain(), "a sorted list is not the file's order: its lines cannot be dragged"
    finally:
        tool_settings.set_value(records_list.TOOL, "sort", "file")
        tool_settings.notifier.changed.emit(records_list.TOOL)
