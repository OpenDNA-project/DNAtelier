"""The open files of a window: the ▾ list at the end of the file tabs (type in its filter box, Down, Enter) and the Files side
panel that takes the tabs' place when Open Files is "In a side panel".

Builds a real widget (offscreen), so it is in this category."""
from pathlib import Path
from types import SimpleNamespace

import pytest
from PySide6.QtCore import QEvent, Qt
from PySide6.QtGui import QKeyEvent
from PySide6.QtWidgets import QApplication, QWidget

from file_tabs import FileList, FileSet


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


class Page:
    def __init__(self, path):
        self.path = Path(path)

    def file_path(self):
        return self.path

    def tab_title(self):
        return self.path.name

    def record_lengths(self):
        return [100]


def key(widget, k):
    QApplication.sendEvent(widget, QKeyEvent(QEvent.KeyPress, k, Qt.NoModifier))


def test_16_19_file_list_filters_by_name_or_folder_and_enter_shows_the_file(app):
    files = FileSet()
    for p in ("/lab/eAC437_argA_v1.gb", "/lab/eAC437_argA_v2.gb", "/old/eACNNN_cyaA.dna", "/lab/pSIM6.gb"):
        files.add(Page(p))
    shown = []
    host = SimpleNamespace(files=files, select=shown.append)
    strip = QWidget()
    strip.page = SimpleNamespace(host=host)
    popup = FileList(strip)
    popup.show()
    names = lambda: [popup.list.item(i).text() for i in range(popup.list.count())]
    assert names() == ["eAC437_argA_v1.gb", "eAC437_argA_v2.gb", "eACNNN_cyaA.dna", "pSIM6.gb"]
    assert popup.list.currentItem().text() == "pSIM6.gb"   # the shown file (the last added) is the one picked out
    popup.box.setText("argA")
    assert names() == ["eAC437_argA_v1.gb", "eAC437_argA_v2.gb"]
    key(popup.box, Qt.Key_Down)   # the arrows move the list while typing goes on in the box
    key(popup.box, Qt.Key_Return)
    assert [p.tab_title() for p in shown] == ["eAC437_argA_v2.gb"] and not popup.isVisible()
    popup = FileList(strip)
    popup.box.setText("old")   # by folder, too
    assert names() == ["eACNNN_cyaA.dna"]


def test_16_20_in_side_panel_mode_the_files_panel_replaces_the_tabs_and_stays_open_across_files(app, tmp_path, monkeypatch):
    import shutil
    import main
    import tool_settings
    monkeypatch.setenv("DNATELIER_DATA_DIR", str(tmp_path / "data"))   # (its settings and recent files stay its own)
    monkeypatch.setattr(tool_settings, "_cache", {})
    tool_settings.set_value(tool_settings.VIEW, "open_files", "panel")
    try:
        demo = Path(__file__).resolve().parents[2] / "demo"
        page = main.new_window()
        host = page.host
        for name in ("demo_vector.gb", "demo_insert.gb"):
            shutil.copy(demo / name, tmp_path / name)
            host.files.current.open_path(tmp_path / name)
            QApplication.processEvents()
            if name == "demo_vector.gb":
                one = host.files.current
                assert one.files_button.isVisible() and one.files_button.text() == "Files (1)", "shown from the first file"
                assert not one.files_dock.isVisible(), "one file: nothing to list yet"
        second = host.files.current
        assert not second.file_strip.isVisible(), "no file tabs in the top bar"
        assert second.files_dock.isVisible(), "the panel opens by itself with a second file"
        assert second.files_button.text() == "Files (2)"
        panel = second.files_panel
        names = [panel.list.item(i).data(Qt.AccessibleTextRole) for i in range(panel.list.count())]
        assert names == ["demo_vector.gb", "demo_insert.gb"]
        panel.list.itemClicked.emit(panel.list.item(0))
        QApplication.processEvents()
        first = host.files.current
        assert first is not second and first.editor.path.name == "demo_vector.gb"
        assert first.files_dock.isVisible(), "still open on the file shown"
        first.files_action.trigger()                     # Ctrl+Shift+E
        QApplication.processEvents()
        assert not first.files_dock.isVisible()
        host.select(second)
        QApplication.processEvents()
        assert not second.files_dock.isVisible(), "closed for the window, not for one file"
        host.close_page(first, ask=False)                # down to one file, then two again
        shutil.copy(demo / "demo_terminator.gb", tmp_path / "demo_terminator.gb")
        host.files.current.open_path(tmp_path / "demo_terminator.gb")
        QApplication.processEvents()
        assert len(host.files.pages) == 2 and not host.files.current.files_dock.isVisible(), "once closed, it stays closed"
    finally:
        tool_settings.set_value(tool_settings.VIEW, "open_files", "tabs")


def test_16_21_a_file_moved_to_a_new_window_leaves_no_link_to_the_closed_tab(app, tmp_path, monkeypatch):
    """Tabs, then View > Open Files changed, then a tab moved to a new window, then a choice changed again: the closed tab's menu
    items were still told of the change (a lambda kept them) and the program stopped on "Internal C++ object already deleted".
    A closed window is deleted, so nothing of it (its autosave) runs on."""
    import shutil
    import sys
    import genetic_code
    import main
    import tool_settings
    from PySide6.QtCore import QEvent
    from file_tabs import set_files_mode
    monkeypatch.setenv("DNATELIER_DATA_DIR", str(tmp_path / "data"))
    monkeypatch.setattr(tool_settings, "_cache", {})
    errors = []
    monkeypatch.setattr(sys, "excepthook", lambda kind, error, tb: errors.append(f"{kind.__name__}: {error}"))
    demo = Path(__file__).resolve().parents[2] / "demo"
    page = main.new_window()
    for name in ("demo_vector.gb", "demo_insert.gb"):
        shutil.copy(demo / name, tmp_path / name)
        page.host.files.current.open_path(tmp_path / name)
    set_files_mode("windows")
    page.host.files.current.move_to_new_window()
    QApplication.sendPostedEvents(None, QEvent.DeferredDelete)   # (the closed tab's page is deleted now, not at the next loop)
    for key in ("tabs", "panel", "windows", "tabs"):
        set_files_mode(key)
    tool_settings.notifier.changed.emit(genetic_code.TOOL)
    assert errors == []

    # An edited file's window closed with its changes discarded is deleted: kept alive, its autosave timer wrote the changes
    # back, and they were offered for recovery at the file's next opening.
    from shiboken6 import isValid
    monkeypatch.setattr(main.MainWindow, "confirm_discard", lambda self: True)
    edited = main.new_window()
    shutil.copy(demo / "demo_terminator.gb", tmp_path / "edited.gb")
    edited.open_path(tmp_path / "edited.gb")
    edited.editor.set_cursor(0)
    edited.editor.type_bases("A")
    window = edited.host
    window.close()
    QApplication.processEvents()   # (the window leaves the list of windows)
    QApplication.sendPostedEvents(None, QEvent.DeferredDelete)
    assert not isValid(window)
