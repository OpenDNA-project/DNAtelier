"""The menu bar, walked as it stands, against Annex F (every menu item) and the shortcuts of the guide."""
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import re
from pathlib import Path

import pytest
from PySide6.QtWidgets import QApplication

import main as M

GUIDE = (Path(__file__).resolve().parents[2] / "docs" / "guide" / "DNAtelier-guide.md").read_text(encoding="utf-8")


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


def walk(menu, trail=()):
    """[(trail, action)] of every item of a menu and its submenus, separators and items with no text left out."""
    if "Open Recent" in trail:   # the files opened before: not a fixed item
        return
    for action in menu.actions():
        text = action.text().replace("&", "").strip()
        if action.menu():
            yield from walk(action.menu(), trail + (text,))
        elif text and not action.isSeparator() and text != "No Recent Files":
            yield trail, action, text


def test_16_11_every_menu_item_is_in_annex_f_and_every_shortcut_in_the_guide(app):
    """A menu entry or a key added without a line in the guide would be a function a reader of the guide never learns of."""
    win = M.new_window()
    annex_f = GUIDE[GUIDE.index("# Annex F:"):]
    items = [(t, a, x) for m in win.menuBar().actions() if m.menu() for t, a, x in walk(m.menu(), (m.text().replace("&", ""),))]
    assert len(items) >= 80
    normal = lambda s: re.sub(r"\s+", " ", s.replace("…", "").replace("...", "").replace("&", "")).strip().lower()
    wanted = normal(annex_f)
    missing = [" > ".join(t + (x,)) for t, a, x in items if normal(x) not in wanted]
    keys = {a.shortcut().toString() for _, a, _ in items if not a.shortcut().isEmpty()}
    lost = sorted(k for k in keys if k not in GUIDE and k.replace("Ctrl+", "Cmd+") not in GUIDE)
    win.window().close()
    assert not missing, ", ".join(missing)
    assert not lost, lost
