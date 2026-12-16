"""The window's frame around the views: the status bar's tip, and where a view a run brings back opens.

Builds a real window (offscreen), so it is in this category."""
import shutil
from pathlib import Path

import pytest
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QApplication

DEMO = Path(__file__).resolve().parents[2] / "demo"


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


def open_files(tmp_path, monkeypatch, names):
    import main
    import tool_settings
    monkeypatch.setenv("DNATELIER_DATA_DIR", str(tmp_path / "data"))   # (its settings and recent files stay its own)
    monkeypatch.setattr(tool_settings, "_cache", {})
    host = main.new_window().host
    for name in names:
        shutil.copy(DEMO / name, tmp_path / name)
        host.files.current.open_path(tmp_path / name)
        QApplication.processEvents()
    return host


def test_16_24_a_message_sent_to_a_background_file_tab_hides_its_tip(app, tmp_path, monkeypatch):
    host = open_files(tmp_path, monkeypatch, ["demo_vector.gb", "demo_insert.gb"])
    back, front = host.files.pages
    assert host.files.current is front and not back.isVisible()
    back.statusBar().showMessage("Autosave failed", 60_000)   # reaches the tab that is not shown
    host.select(back)
    QApplication.processEvents()
    assert back.statusBar().currentMessage() == "Autosave failed"
    assert not back.tip_label.isVisible(), "the tip and the message were drawn on top of each other"
    back.statusBar().clearMessage()
    QApplication.processEvents()
    assert back.tip_label.isVisible(), "the tip comes back once the message is gone"


def test_16_25_the_alignment_view_a_run_opens_takes_a_tab_of_its_own_beside_the_terminal(app, tmp_path, monkeypatch):
    from genome_view import GenomeView
    from workspace import Pane
    host = open_files(tmp_path, monkeypatch, ["demo_vector.gb"])
    page = host.files.current
    ws = page.workspace
    for view in ws.views(GenomeView):   # (a default layout with an Alignment pane: take it away, as a user may have)
        ws.close_pane(view.parentWidget())
    root = ws.currentWidget()
    root.insertWidget(0, Pane(ws, "Terminal"))   # the Terminal's pane, never built: no shell starts
    tabs = ws.count()
    ws.ensure(GenomeView, own_tab=True)   # what the Terminal asks before loading a run's BAM
    page.set_genome_visible(True)         # then what loading the BAM does: the view is there, nothing is added
    QApplication.processEvents()
    assert ws.count() == tabs + 1 and ws.currentWidget() is not root, "a new tab, shown"
    assert [p.view_name for p in ws.panes(ws.currentWidget())] == ["Alignment"]
    assert "Alignment" not in [p.view_name for p in ws.panes(root)], "never stacked on the Terminal (it grew the window off the screen)"


def test_16_26_a_maximised_window_is_never_shrunk_to_fit_the_screen(app, tmp_path, monkeypatch):
    host = open_files(tmp_path, monkeypatch, ["demo_vector.gb"])
    host.showMaximized()
    QApplication.processEvents()
    assert host.isMaximized()
    height = host.height()
    host._fit_height(200)   # what a resize while Windows maximises the window asks for, the state then still "normal"
    QApplication.processEvents()
    assert host.isMaximized() and host.height() == height, "shrunk, the old status bar stayed drawn under it"


def test_16_37_a_view_that_lives_in_its_own_tab_opens_there_from_any_pane_and_from_the_menus(app, tmp_path, monkeypatch):
    import workspace
    host = open_files(tmp_path, monkeypatch, ["demo_vector.gb"])
    page = host.files.current
    ws = page.workspace
    first = ws.currentWidget()
    tabs = ws.count()
    assert {"Assembly", "Recombineering", "Synthesis", "Plasmid Checkup"} == set(workspace.TAB_TOOLS)
    pane = next(p for p in ws.panes(first) if p.view_name == "Features")
    pane.set_view("Plasmid Checkup")   # what the picker does with its choice
    QApplication.processEvents()
    assert ws.count() == tabs + 1 and ws.currentWidget() is not first, "its own tab, shown"
    assert pane.view_name == "Features" and pane.picker.current() == "Features", "the picking pane keeps its view"
    assert sorted(p.view_name for p in ws.panes(ws.currentWidget())) == ["Map", "Plasmid Checkup", "Sequence"]
    assert [p.view_name for p in ws.panes(first)].count("Plasmid Checkup") == 0, "nothing squeezed into the first tab"
    tab = ws.currentWidget()
    ws.setCurrentWidget(first)
    pane.set_view("Plasmid Checkup")
    assert ws.count() == tabs + 1 and ws.currentWidget() is tab, "picked again: the same tab is shown"
    ws.setCurrentWidget(first)
    assert page.open_pane("Plasmid Checkup") is next(p for p in ws.panes(tab) if p.view_name == "Plasmid Checkup").view
    assert ws.count() == tabs + 1 and ws.currentWidget() is tab, "the menus and keys land on the same tab as the picker"
    other = next(p for p in ws.panes(tab) if p.view_name == "Map")   # picked from a pane of that very tab
    other.set_view("Plasmid Checkup")
    assert ws.count() == tabs + 1 and other.view_name == "Map"
    ws.close_tab(ws.indexOf(tab))   # closed: the next pick opens a tab again
    pane.set_view("Plasmid Checkup")
    assert ws.count() == tabs + 1 and ws.currentWidget() is not first
    new = ws.split(next(p for p in ws.panes(ws.currentWidget()) if p.view_name == "Plasmid Checkup"), Qt.Horizontal)
    assert new.view_name == "Sequence", "a split of a pane that holds an own-tab view starts on the Sequence: one checkup at a time"


def test_16_38_the_picker_marks_the_views_that_open_in_their_own_tab(app, tmp_path, monkeypatch):
    import workspace
    from PySide6.QtWidgets import QLabel, QPushButton
    host = open_files(tmp_path, monkeypatch, ["demo_vector.gb"])
    pane = host.files.current.workspace.panes()[0]
    popup = pane.picker.open_popup()
    items = {b.property("view"): b for b in popup.findChildren(QPushButton, "item")}
    assert set(workspace.TAB_TOOLS) <= set(items) and "Map" in items and "Digest" in items
    for name, item in items.items():
        marks = item.findChildren(QLabel, "ownTab")
        if name in workspace.TAB_TOOLS:
            assert len(marks) == 1 and not marks[0].pixmap().isNull() and "Opens in its own tab" in item.toolTip(), name
        else:
            assert marks == [] and "Opens in its own tab" not in item.toolTip(), name
    popup.close()
