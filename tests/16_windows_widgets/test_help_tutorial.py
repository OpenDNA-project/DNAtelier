"""Help > Tutorial, clicked as a user does: the tutorial plasmid opens as a new unsaved file and the browser is sent to the tutorial chapter."""
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest
from PySide6.QtGui import QDesktopServices
from PySide6.QtWidgets import QApplication

import main as M


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


def test_16_10_help_tutorial_opens_the_plasmid_unsaved_and_the_guide_at_the_tutorial(app, monkeypatch):
    """Without this menu entry a new user never finds the tutorial: the entry is in the Help menu; choosing it opens `tutorial_plasmid.gb` as
    a new file with no place on disk (Save asks where, so the program's own copy is never overwritten) and sends the browser to the
    local guide at `#chapter-0`."""
    opened = []
    monkeypatch.setattr(QDesktopServices, "openUrl", lambda url: opened.append(url) or True)
    win = M.new_window()
    help_menu = next(a.menu() for a in win.menuBar().actions() if a.text() == "&Help")
    entry = next(a for a in help_menu.actions() if a.text() == "&Tutorial")
    entry.trigger()
    QApplication.processEvents()
    assert win.editor.path.name == "tutorial_plasmid.gb" and win.editor.doc.length == 5936
    assert not win.editor.path.exists()   # an unsaved file: no file of that name was written anywhere
    assert [(u.isLocalFile(), u.fileName(), u.fragment()) for u in opened] == [(True, "DNAtelier-guide.html", "chapter-0")]
    # --- chosen again, from another tab of the window: the copy already open is shown, never a second one ---
    from file_tabs import all_pages
    other = win.new_page()
    assert win.host.files.current is other
    entry = next(a for a in next(a.menu() for a in other.menuBar().actions() if a.text() == "&Help").actions() if a.text() == "&Tutorial")
    entry.trigger()
    QApplication.processEvents()
    copies = [p for p in all_pages() if p.editor is not None and p.editor.path.name == "tutorial_plasmid.gb"]
    assert copies == [win] and win.host.files.current is win and len(opened) == 2
    win.editor.doc.modified = False
    win.window().close()
