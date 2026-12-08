"""The ▾ list of open files at the end of the file tabs, driven as a user does: type in its filter box, Down, Enter.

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
