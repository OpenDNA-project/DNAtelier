"""Help > Tutorial: the guide's tutorial chapter in the browser, and its plasmid in a new unsaved file.

The guide (one HTML file with its pictures inside) and the tutorial files travel with the exe (packaging/DNAtelier.spec); run from source they
are the repository's own docs/guide and demo folders. With no local guide the page on GitHub is opened instead.
"""
from pathlib import Path

import project

PLASMID = "tutorial_plasmid.gb"
ANCHOR = "chapter-0"
GUIDE_HTML = "DNAtelier-guide.html"
def online(anchor=ANCHOR):
    """The guide on the website, at one of its anchors."""
    return f"{project.WEBSITE_URL}guide/#{anchor}"


ONLINE = online()


def _first(*paths):
    return next((p for p in paths if p.exists()), None)


def plasmid():
    """The tutorial plasmid, or None when the files are not there."""
    here = Path(__file__)
    return _first(here.with_name("demo") / PLASMID, here.parent.parent / "demo" / PLASMID)


def guide():
    """The local HTML guide, or None."""
    here = Path(__file__)
    return _first(here.with_name("guide") / GUIDE_HTML, here.parent.parent / "docs" / "guide" / GUIDE_HTML)


def guide_url(anchor=ANCHOR):
    """Where a section of the guide is read: the local guide at that anchor, else the page on GitHub."""
    from PySide6.QtCore import QUrl
    path = guide()
    if path is None:
        return QUrl(online(anchor))
    url = QUrl.fromLocalFile(str(path))
    url.setFragment(anchor)
    return url


def open_tutorial(window):
    """Open the plasmid as an unsaved file in `window` and the tutorial in the browser. A copy still open (unsaved, in any window) is shown
    instead of a second one."""
    from PySide6.QtGui import QDesktopServices
    from dnatelier_core import Document
    from file_tabs import all_pages
    path = plasmid()
    if path is not None:
        found = next((p for p in all_pages() if p.editor is not None and p.editor.untitled and Path(p.editor.path).name == PLASMID), None)
        if found is not None:
            found.host.select(found)
            found.window().raise_()
            found.window().activateWindow()
        else:
            window.open_untitled(Document(str(path)), Path(PLASMID))
    QDesktopServices.openUrl(guide_url())
