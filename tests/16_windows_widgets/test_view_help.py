"""The "?" of a pane and of a database tab: the quick-guide window it opens."""
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from pathlib import Path

import pytest
from PySide6.QtGui import QDesktopServices
from PySide6.QtWidgets import QApplication, QLabel, QPushButton

import db_tabs
import main as M
import view_help
import workspace
from view_help_window import HelpWindow

ROOT = Path(__file__).resolve().parents[2]


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


def labels(window):
    return [w.text() for w in window.findChildren(QLabel)]


def test_16_12_the_quick_guide_of_a_view_shows_its_sections_and_opens_the_guide_there(app, monkeypatch):
    """Without this window the "?" would say nothing: it carries the view's own text and its controls, and its button opens
    that view's section of the guide (the copy that travels with the program, when there is one)."""
    opened = []
    monkeypatch.setattr(QDesktopServices, "openUrl", lambda url: opened.append(url) or True)
    entry = view_help.ENTRIES["Sequence"]
    box = HelpWindow(None, "Sequence", entry)
    shown = labels(box)
    assert box.windowTitle() == "Sequence: quick guide"
    assert entry.one_line in shown and {"What you see", "What you can do", "Good to know", "Controls"} <= set(shown)
    assert entry.see[0] in shown and entry.do[0] in shown and entry.good[0] in shown
    keys, what = entry.controls[0]
    assert keys in shown and what in shown
    assert box.read_more.text() == "Read the full section (chapter 6)"
    box.read_more.click()
    assert [(u.isLocalFile(), u.fragment()) for u in opened] == [(True, entry.anchor)]
    box.close()


def test_16_13_the_question_mark_of_a_pane_opens_the_quick_guide_of_the_view_it_shows(app, monkeypatch):
    """The button has to ask for the view the pane is showing, not for whatever it showed first."""
    asked = []
    monkeypatch.setattr(workspace, "show_view_help", lambda parent, view: asked.append(view))
    win = M.new_window()
    assert win.load(str(ROOT / "demo" / "pBAD30_eilR.gb"))   # a window with no file open has no panes
    pane = next(p for p in win.workspace.panes() if p.view_name == "Sequence")
    pane.help.click()
    pane.set_view("Map")
    pane.help.click()
    assert asked == ["Sequence", "Map"]
    win.editor.doc.modified = False
    win.window().close()


def test_16_14_the_database_tab_help_shows_its_guide_and_the_state_of_its_file(app):
    """The databases keep their help in the same window as the views: their quick guide, then where their file is and what is
    wrong in it, with the button that opens its folder."""
    box = db_tabs.help_dialog(None, db_tabs.FEATURES)
    shown = labels(box)
    assert view_help.ENTRIES["Features Database"].one_line in shown
    assert view_help.ENTRIES["Primer Database"].one_line not in shown
    assert "<b>Where it is kept, and its state</b>" in shown
    assert box.status.title == "Features Database"
    assert box.read_more.text() == "Read the full section (chapter 9)"
    assert [b.text() for b in box.findChildren(QPushButton) if b.text() == "Open Folder"] == ["Open Folder"]
    box.close()
