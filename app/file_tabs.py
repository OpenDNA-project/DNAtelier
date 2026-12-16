"""File tabs: the files of one window.

A window is a FileHost; each file in it is a *page* (a main.MainWindow embedded in the host, with its own editor, view tabs,
side panels, search box and timers: nothing is shared between pages, so one file's input can never reach another). FileSet
is the bookkeeping, without any widget: which pages, in which order, which one is shown, which are unsaved. Each page draws
the strip of file tabs itself (FileStrip) from the host's FileSet, so no widget is shared either.

The program-wide choice "open files in tabs, in the window's Files side panel, or in windows of their own" is `files_mode()`;
`open_in_tabs()` says whether a file opens in the window it is opened from (the first two).
"""
import os
from pathlib import Path

from PySide6.QtCore import QEvent, QObject, QSize, Qt, QTimer, QUrl, Signal
from PySide6.QtGui import QDesktopServices, QGuiApplication
from PySide6.QtWidgets import (QFrame, QHBoxLayout, QLabel, QLineEdit, QListWidget, QListWidgetItem, QMenu, QSizePolicy,
                               QStackedLayout, QTabBar, QToolButton, QVBoxLayout, QWidget)

from reference import short_size
from storage import window_state
import tool_settings


class FileSet:
    """Pages in tab order and the shown one. A page is any object with `file_path()` (a Path, None while untitled) and
    `has_unsaved()`."""

    def __init__(self):
        self.pages, self.current = [], None

    def add(self, page):
        """Append `page` and show it."""
        self.pages.append(page)
        self.current = page
        return page

    def find(self, path):
        """The page showing the file at `path`, or None: the same file whatever the spelling (case on Windows, relative path)."""
        key = os.path.normcase(os.path.realpath(path))
        return next((p for p in self.pages if p.file_path() is not None
                     and os.path.normcase(os.path.realpath(p.file_path())) == key), None)

    def close(self, page):
        """Remove `page`. If it was shown, the page that took its place (the one to its right, else to its left) is."""
        i = self.pages.index(page)
        self.pages.remove(page)
        if self.current is page:
            self.current = self.pages[min(i, len(self.pages) - 1)] if self.pages else None
        return self.current

    def move(self, src, dst):
        """Drag a tab from position `src` to `dst`."""
        self.pages.insert(dst, self.pages.pop(src))

    def step(self, by):
        """The page `by` places after the shown one, round the end."""
        return self.pages[(self.pages.index(self.current) + by) % len(self.pages)]

    def unsaved(self):
        return [p for p in self.pages if p.has_unsaved()]


HOSTS = []   # every open window: keeps them referenced so they stay open


def all_pages():
    """Every file page of every window."""
    return [p for h in HOSTS for p in h.files.pages]


_last = None   # the window that was in front last


def last_host():
    """The window in use last (the newest one if none was ever in front), None with no window."""
    return _last if _last in HOSTS else HOSTS[-1] if HOSTS else None


def usable_page(page):
    """`page` if its file is still open, else the page in front (a process that began on a file goes on after that file is closed), None
    with no window."""
    if page in all_pages():
        return page
    host = last_host()
    return host.files.current if host is not None else None


def find_open(path):
    """The page of any window that shows the file at `path`, or None."""
    return next((p for p in (h.files.find(path) for h in HOSTS) if p is not None), None)


def show_page(page):
    """Bring an open file's page to the front: its tab, then its window."""
    page.host.select(page)
    page.window().raise_()
    page.window().activateWindow()


def page_of(widget):
    """The file page (the main.MainWindow) a widget is inside: its window() is the host, which has none of a page's attributes."""
    while widget is not None and not getattr(widget, "is_file_page", False):
        widget = widget.parentWidget()
    return widget


def window_settings():
    return window_state()


class _Mode(QObject):
    changed = Signal()


mode = _Mode()   # told when files_mode() changes, so every window shows the choice


def files_mode():
    """View > Open Files: "tabs" (a file opens as a tab of the window), "panel" (in the window too, its files listed in the Files
    side panel instead of tabs) or "windows" (each file in a window of its own). The same for every window, kept between sessions."""
    return tool_settings.value(tool_settings.VIEW, "open_files")


def open_in_tabs():
    """A file opens in the window it is opened from (as a tab, or listed in the Files panel), not in a window of its own."""
    return files_mode() != "windows"


def set_files_mode(key):
    tool_settings.set_value(tool_settings.VIEW, "open_files", key)
    mode.changed.emit()


MIN_CHARS = 12   # the least of a file's name a tab shows, before the tabs go on a second row (then scroll)


def page_menu(page, parent):
    """Right-click on a file (a tab or a line of the Files panel): Close, Close Others, Copy Path, Reveal in Folder, Move to New Window."""
    host, path = page.host, page.file_path()
    menu = QMenu(parent)
    menu.addAction("Close", lambda: host.close_page(page))
    menu.addAction("Close Others", lambda: host.close_others(page)).setEnabled(len(host.files.pages) > 1)
    menu.addSeparator()
    menu.addAction("Copy Path", lambda: QGuiApplication.clipboard().setText(str(path))).setEnabled(path is not None)
    menu.addAction("Reveal in Folder", lambda: QDesktopServices.openUrl(QUrl.fromLocalFile(str(Path(path).parent)))
                   ).setEnabled(path is not None)
    menu.addSeparator()
    menu.addAction("Move to New Window", page.move_to_new_window).setEnabled(len(host.files.pages) > 1)
    return menu


class _Row(QTabBar):
    """One row of the file tabs (FileStrip has two; the second shows only when the tabs do not fit in the first)."""

    def __init__(self, strip):
        super().__init__()
        self.strip = strip
        self.setTabsClosable(True)
        self.setMovable(True)
        self.setExpanding(False)
        self.setDocumentMode(True)
        self.setElideMode(Qt.ElideRight)
        self.setUsesScrollButtons(True)
        self.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Fixed)
        self.currentChanged.connect(lambda i: strip.picked(self, i))
        self.tabCloseRequested.connect(lambda i: strip.closed(self, i))
        self.tabMoved.connect(lambda a, b: strip.moved(self, a, b))

    def min_width(self, text, i=0):
        """Width of a tab showing the first MIN_CHARS letters of `text` (and "…"), like the room around the text in tab `i`."""
        fm = self.fontMetrics()
        chrome = self.tabSizeHint(i).width() - fm.horizontalAdvance(self.tabText(i))
        return chrome + fm.horizontalAdvance(text if len(text) <= MIN_CHARS else text[:MIN_CHARS] + "…")

    def minimumTabSizeHint(self, i):   # Qt shrinks the tabs to fit down to this (then it scrolls)
        return QSize(self.min_width(self.tabText(i), i), super().minimumTabSizeHint(i).height())

    def sizeHint(self):
        # No wish of its own: the toolbar gives it what the search box and the range box leave (it would otherwise push them into
        # the overflow » of a narrow window before the tabs themselves do)
        return QSize(1, super().sizeHint().height())

    def minimumSizeHint(self):
        return QSize(1, super().minimumSizeHint().height())

    def contextMenuEvent(self, event):
        self.strip.context(self, event)

    def wheelEvent(self, event):
        # The wheel scrolls the row, as its arrows do: it does not switch files (Qt's way, which showed each file in passing)
        delta = event.angleDelta().y() or event.angleDelta().x()
        event.accept()
        if not delta:   # (a touchpad's start / end of a gesture)
            return
        arrow = Qt.LeftArrow if delta > 0 else Qt.RightArrow
        for button in self.findChildren(QToolButton):
            if button.arrowType() == arrow and button.isVisible() and button.isEnabled():
                button.click()


UNSAVED = "● "   # before a file's name while it has unsaved changes (main.MainWindow.tab_title)


def size_text(lengths):
    """'5,386 bp' for one sequence, '3 sequences · 6.7 Mb' for several, '' for none."""
    if len(lengths) > 1:
        return f"{len(lengths)} sequences · {short_size(sum(lengths))}"
    return f"{lengths[0]:,} bp" if lengths else ""


def file_rows(pages, query="", sort="tabs"):
    """The lines of the Files panel and of the ▾ list, for the pages that have every word of `query` in their name or folder:
    ("file", page, name, folder, size) in tab order; with sort="folder", ("group", folder) before the files of each folder (A to Z,
    the unsaved mark aside), the folders A to Z and the files not saved yet last under "Unsaved"."""
    words = query.lower().split()
    lines = []
    for page in pages:
        path = page.file_path()
        folder = str(path.parent) if path is not None else ""
        if all(w in f"{page.tab_title()} {folder}".lower() for w in words):
            lines.append(("file", page, page.tab_title(), folder, size_text(page.record_lengths())))
    if sort != "folder":
        return lines
    grouped = []
    for folder in sorted({x[3] for x in lines}, key=lambda f: (f == "", f.lower())):
        grouped.append(("group", folder or "Unsaved"))
        grouped += sorted((x for x in lines if x[3] == folder), key=lambda x: x[2].removeprefix(UNSAVED).lower())
    return grouped


def _screen_area(widget):
    """The available geometry of the screen `widget` is on (the primary one before it is shown)."""
    return (widget.screen() or QGuiApplication.primaryScreen()).availableGeometry()


def _list_keys(view, event, enter):
    """A key pressed in a filter box above `view`: the arrows move the list while the box keeps the focus, Enter calls `enter` with
    the current item. True when the key was used."""
    if event.key() in (Qt.Key_Up, Qt.Key_Down, Qt.Key_PageUp, Qt.Key_PageDown):
        view.keyPressEvent(event)
        return True
    if event.key() in (Qt.Key_Return, Qt.Key_Enter) and view.currentItem() is not None:
        enter(view.currentItem())
        return True
    return False


class FileList(QFrame):
    """The ▾ at the end of the file tabs: every open file of the window in a list under a filter box (name or folder); Enter or a
    click shows it. With many files the tabs shrink to a few letters, alike: this finds one by any part of its name."""

    def __init__(self, strip):
        super().__init__(strip, Qt.Popup)
        self.setFrameShape(QFrame.StyledPanel)
        self.setAttribute(Qt.WA_DeleteOnClose)   # (one per click on ▾)
        self.host = strip.page.host
        column = QVBoxLayout(self)
        self.box = QLineEdit(placeholderText="Filter open files…", clearButtonEnabled=True)
        self.box.textChanged.connect(self._fill)
        self.box.installEventFilter(self)
        self.list = QListWidget()
        self.list.itemActivated.connect(self._pick)
        self.list.itemClicked.connect(self._pick)
        column.addWidget(self.box)
        column.addWidget(self.list)
        self._fill()
        self.resize(420, min(480, 70 + 22 * len(self.host.files.pages)))

    def _fill(self):
        self.list.clear()
        for _, page, name, *_ in file_rows(self.host.files.pages, self.box.text()):
            item = QListWidgetItem(name)
            item.setToolTip(str(page.file_path() or name))
            item.setData(Qt.UserRole, page)
            self.list.addItem(item)
            if page is self.host.files.current:
                self.list.setCurrentItem(item)
        if self.list.currentRow() < 0:
            self.list.setCurrentRow(0)

    def eventFilter(self, obj, event):
        used = obj is self.box and event.type() == QEvent.KeyPress and _list_keys(self.list, event, self._pick)
        return used or super().eventFilter(obj, event)

    def _pick(self, item=None):
        item = item or self.list.currentItem()
        if item is not None and self.isVisible():   # (one click is both clicked and activated on some systems)
            self.close()
            self.host.select(item.data(Qt.UserRole))

    def showEvent(self, event):
        super().showEvent(event)
        self.box.setFocus()


class FileStrip(QWidget):
    """The file tabs as one page shows them. It takes the room the toolbar has left (never more than the tabs need), so the search
    box stays at the right. Each tab keeps at least MIN_CHARS letters of its name; when the tabs do not fit like that they go on
    two rows, and only past that do they scroll."""

    def __init__(self, page):
        super().__init__()
        self.page = page
        self.rows = [_Row(self), _Row(self)]
        self.split = 0   # tabs in the first row
        self.list_button = QToolButton(text="▾", autoRaise=True, toolTip="Every open file, with a filter box")
        self.list_button.clicked.connect(self.show_list)
        line = QHBoxLayout(self)
        line.setContentsMargins(0, 0, 0, 0)
        line.setSpacing(0)
        layout = QVBoxLayout()
        layout.setSpacing(0)
        for row in self.rows:
            layout.addWidget(row)
        line.addLayout(layout, 1)
        line.addWidget(self.list_button, 0, Qt.AlignTop)
        self.rows[1].hide()
        self.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Fixed)

    def sizeHint(self):
        return QSize(1, self.rows[0].sizeHint().height() * (2 if self.rows[1].isVisible() else 1))

    def minimumSizeHint(self):
        return self.sizeHint()

    def _titles(self):
        return [p.tab_title() for p in self.page.host.files.pages]

    def _split(self, titles):
        """How many tabs go in the first row: all of them when they fit at MIN_CHARS letters, else half (or what fits, if less)."""
        row, room, used, fits = self.rows[0], self.width() - self.list_button.sizeHint().width() - 70, 0, 0   # (70: the scroll arrows)
        if row.count() == 0:
            return len(titles)
        # A second row only if the screen has the height for it: else the window's minimum height passes the screen's (a tall
        # tool tab, Assembly, on a laptop) and the window runs under the Dock with both rows squeezed into one
        window = self.window()
        screen = _screen_area(window).height()
        if window.minimumSizeHint().height() + (0 if self.rows[1].isVisible() else row.sizeHint().height()) > screen:
            return len(titles)
        for t in titles:
            used += row.min_width(t)
            if used > room:
                break
            fits += 1
        return len(titles) if fits >= len(titles) else max(1, min(fits, (len(titles) + 1) // 2))

    def show_list(self):
        popup = FileList(self)
        corner = self.list_button.mapToGlobal(self.list_button.rect().bottomRight())
        popup.move(corner.x() - popup.width(), corner.y())
        popup.show()

    def _shown(self):
        return [r.tabText(i) for r in self.rows for i in range(r.count())]

    def sync(self):
        """The tabs the host's FileSet says, the shown one current. The tabs are only rebuilt when the files changed: a click on a
        tab comes here from a row's currentChanged, which must not tear the tabs down under the mouse."""
        host = self.page.host
        pages, titles = host.files.pages, self._titles()
        split = self._split(titles)
        for r in self.rows:
            r.blockSignals(True)
        if self._shown() != titles or split != self.split:
            for r in self.rows:
                while r.count():
                    r.removeTab(0)
            for i, p in enumerate(pages):
                r = self.rows[0 if i < split else 1]
                r.setTabToolTip(r.addTab(titles[i]), str(p.file_path() or titles[i]))
            self.split = split
        two = split < len(pages)
        if self.rows[1].isVisible() != two:
            self.rows[1].setVisible(two)
        if self.height() != self.sizeHint().height():   # (a page not shown when its rows changed keeps the old height until told)
            self.updateGeometry()
        now = pages.index(host.files.current)
        self.rows[0].setCurrentIndex(now if now < split else -1)
        self.rows[1].setCurrentIndex(now - split if now >= split else -1)
        for r in self.rows:
            r.blockSignals(False)

    def resizeEvent(self, event):
        super().resizeEvent(event)
        self.refit()

    def refit(self):
        """Rows again if the room for them changed (the strip's width, or the window's height a tool tab raised)."""
        host = getattr(self.page, "host", None)   # (not yet set while the page is being built)
        if host is not None and host.files.pages and self._split(self._titles()) != self.split:
            self.sync()

    def retitle(self):
        """A file's name or "unsaved" mark changed: only the text of the tabs, not the tabs (an edit does this at typing speed)."""
        titles = self._titles()
        for i, title in enumerate(titles):
            row, j = self._at(i)
            if row.tabText(j) != title:
                row.setTabText(j, title)
        if self._split(titles) != self.split:
            self.sync()

    def _at(self, i):
        """(row, index in it) of the file tab `i`."""
        return (self.rows[0], i) if i < self.split else (self.rows[1], i - self.split)

    def _global(self, row, i):
        return i if row is self.rows[0] else i + self.split

    def picked(self, row, i):
        if i >= 0:
            self.page.host.select(self.page.host.files.pages[self._global(row, i)])

    def closed(self, row, i):
        self.page.host.close_page(self.page.host.files.pages[self._global(row, i)])

    def moved(self, row, a, b):
        self.page.host.moved(self, self._global(row, a), self._global(row, b))

    def context(self, row, event):
        i = row.tabAt(event.pos())
        if i < 0:
            return
        page_menu(self.page.host.files.pages[self._global(row, i)], self).exec(event.globalPos())


class _FileLine(QWidget):
    """One file of the Files panel: its name, its folder and size in grey under it, and a ✕ that shows while the mouse is over it."""

    def __init__(self, page, name, folder, size, current):
        super().__init__()
        line = QHBoxLayout(self)
        line.setContentsMargins(6, 2, 2, 2)
        text = QVBoxLayout()
        text.setSpacing(0)
        title = QLabel(name)
        if current:
            font = title.font()
            font.setBold(True)
            title.setFont(font)
        # the size first (it is short), then the folder's own name: the whole path would push the size out (the tooltip has it)
        detail = QLabel("  ·  ".join(x for x in (size, Path(folder).name if folder else "") if x))
        detail.setEnabled(False)   # (grey, in the theme's colour for secondary text)
        for label in (title, detail):
            label.setTextFormat(Qt.PlainText)
            label.setMinimumWidth(1)   # cut rather than widen the panel
            text.addWidget(label)
        line.addLayout(text, 1)
        self.close_button = QToolButton(text="✕", autoRaise=True, toolTip="Close this file")
        self.close_button.clicked.connect(lambda: page.host.close_page(page))
        self.close_button.setVisible(False)
        line.addWidget(self.close_button)
        self.setToolTip(str(page.file_path() or name))

    def enterEvent(self, event):
        self.close_button.setVisible(True)
        super().enterEvent(event)

    def leaveEvent(self, event):
        self.close_button.setVisible(False)
        super().leaveEvent(event)


class FilesPanel(QWidget):
    """View > Open Files > In a Side Panel: the files of the window as a list in a side panel (main.MainWindow.files_dock), in
    place of the tabs. A filter box (name or folder) and Sort: tab order (drag a line to move the file) or by folder (headings
    that fold, A to Z). A click shows the file; right-click is the tab's menu."""

    SORTS = {"tabs": "Tab order", "folder": "Folder"}

    def __init__(self, page):
        super().__init__()
        self.page = page
        column = QVBoxLayout(self)
        column.setContentsMargins(4, 4, 4, 4)
        top = QHBoxLayout()
        self.box = QLineEdit(placeholderText="Filter open files…", clearButtonEnabled=True)
        self.box.textChanged.connect(self.refresh)
        self.box.installEventFilter(self)
        self.sort_button = QToolButton(popupMode=QToolButton.InstantPopup, autoRaise=True, toolTip="The order of the list")
        sort_menu = QMenu(self)
        for key, label in self.SORTS.items():
            sort_menu.addAction(label, lambda key=key: self.set_sort(key))
        self.sort_button.setMenu(sort_menu)
        top.addWidget(self.box, 1)
        top.addWidget(self.sort_button)
        column.addLayout(top)
        self.list = QListWidget()
        self.list.setTextElideMode(Qt.ElideMiddle)   # (a folder heading keeps its drive and its last folder)
        self.list.setContextMenuPolicy(Qt.CustomContextMenu)
        self.list.customContextMenuRequested.connect(self._context)
        self.list.itemClicked.connect(self._clicked)
        self.list.itemActivated.connect(self._clicked)
        self.list.model().rowsMoved.connect(self._dropped)
        column.addWidget(self.list)
        self._show_sort(self.sort())
        self._names = None   # the files' names when the list was last made
        self._later = QTimer(self, singleShot=True, interval=300, timeout=self.refresh)

    def sort(self):
        key = window_state("files_panel").value("sort", "tabs")
        return key if key in self.SORTS else "tabs"

    def set_sort(self, key):
        window_state("files_panel").setValue("sort", key)
        self.refresh()   # (the other files' panels, and other windows', when they are next shown)

    def _show_sort(self, sort):
        self.sort_button.setText(f"Sort: {self.SORTS[sort]}")
        by_tabs = sort == "tabs"   # a line is dragged only in tab order (by folder, the order is not the tabs')
        self.list.setDragDropMode(QListWidget.InternalMove if by_tabs else QListWidget.NoDragDrop)

    def refresh(self):
        """The list again (files opened, closed, moved, renamed, the filter or the sort changed)."""
        host = getattr(self.page, "host", None)   # (not yet set while the page is being built)
        if host is None or not self.isVisible():   # (a hidden one is made again when shown: showEvent)
            return
        sort, self._names = self.sort(), [p.tab_title() for p in host.files.pages]
        self._show_sort(sort)
        self.list.clear()
        folder, by_folder, folded = None, sort == "folder", host.folded
        for line in file_rows(host.files.pages, self.box.text(), sort):
            item = QListWidgetItem()
            if line[0] == "group":
                folder = line[1]
                item.setText(("▸ " if folder in folded else "▾ ") + folder)
                item.setData(Qt.UserRole + 1, folder)
                item.setToolTip(folder)
                item.setFlags(Qt.ItemIsEnabled)
                self.list.addItem(item)
                continue
            _, page, name, where, size = line
            item.setData(Qt.AccessibleTextRole, name)   # (not its text: the list would draw it under the line's own name)
            item.setData(Qt.UserRole, page)
            self.list.addItem(item)
            item.setHidden(folder in folded)
            row = _FileLine(page, name, "" if by_folder else where, size, page is host.files.current)
            item.setSizeHint(row.sizeHint())
            self.list.setItemWidget(item, row)
            if page is host.files.current:
                self.list.setCurrentItem(item)

    def retitled(self):
        """A file's title changed: a new name (or unsaved mark) shows at once; a new length, at typing speed, once typing pauses."""
        if self._names != [p.tab_title() for p in self.page.host.files.pages]:
            self.refresh()
        else:
            self._later.start()

    def _clicked(self, item):
        if item.data(Qt.UserRole) is not None:
            self.page.host.select(item.data(Qt.UserRole))
        elif (folder := item.data(Qt.UserRole + 1)) is not None:
            self.page.host.folded ^= {folder}
            self.refresh()

    def showEvent(self, event):
        super().showEvent(event)
        self.refresh()

    def _dropped(self, parent, start, end, destination, row):
        """A line dragged in tab order: the file moves (its tab too, should the window go back to tabs)."""
        if self.box.text():   # (only some of the files are listed: their place among the others is not known)
            QTimer.singleShot(0, self.refresh)
            return
        QTimer.singleShot(0, lambda: self.page.host.moved(None, start, row if row < start else row - 1))

    def _context(self, pos):
        item = self.list.itemAt(pos)
        if item is not None and item.data(Qt.UserRole) is not None:
            page_menu(item.data(Qt.UserRole), self).exec(self.list.viewport().mapToGlobal(pos))

    def eventFilter(self, obj, event):
        used = obj is self.box and event.type() == QEvent.KeyPress and _list_keys(self.list, event, self._clicked)
        return used or super().eventFilter(obj, event)


class FileHost(QWidget):
    """The window itself: size and place (remembered between sessions), title, closing. It shows its current page.
    `make_page` makes an empty page (main.MainWindow)."""

    def __init__(self, make_page):
        super().__init__()
        self.setAttribute(Qt.WA_DeleteOnClose)   # (else a closed window, its files and their timers live on)
        self.make_page = make_page
        self.files = FileSet()
        self.files_open = None    # the Files side panel (files_mode "panel"): open or closed for the window, whichever file is
        #                           shown; None until the user (or a second file) first opens or closes it
        self.folded = set()       # the folders folded in the Files panel (sort by folder)
        self.stack = QStackedLayout(self)
        self.stack.setContentsMargins(0, 0, 0, 0)
        HOSTS.append(self)
        self._restore()
        mode.changed.connect(self.sync)

    # ---- the pages ----------------------------------------------------------------------------------------------------
    def add_page(self, page):
        self.files.add(page)
        page.host = self
        self.stack.addWidget(page)
        page.windowTitleChanged.connect(lambda title, page=page: self._retitled(page))
        if files_mode() == "panel" and len(self.files.pages) == 2 and self.files_open is None:
            self.files_open = True   # (a second file: the panel is the way back to the first; once closed, it stays closed)
        self.select(page, ask=False)   # (a file opened in a tab of its own: the page left is not asked)

    def new_page(self):
        """A page with nothing in it, added after the others and shown."""
        page = self.make_page()
        self.add_page(page)
        return page

    def select(self, page, ask=True):
        """Show `page`. A Plasmid Checkup in progress in the page being left asks first ("Cancel the Plasmid Checkup?"); No stays where it was and gives False."""
        current = self.files.current
        if ask and current is not None and page is not current and not current.confirm_cancel_checkup():
            self.sync()   # (the strips show the tab that is still the current one)
            return False
        self.files.current = page
        self.stack.setCurrentWidget(page)
        self.setWindowTitle(page.windowTitle())
        self.sync()
        page.focus_view()
        return True

    def _retitled(self, page):
        if page is self.files.current:
            self.setWindowTitle(page.windowTitle())
        for p in self.files.pages:   # (the tab's name and its "unsaved" mark follow the title)
            p.file_strip.retitle()
            p.files_panel.retitled()

    def sync(self):
        """Every page's strip shows the same tabs; the strips show when files are in tabs (or more than one is open)."""
        pages, panel = self.files.pages, files_mode() == "panel"
        shown = not panel and (open_in_tabs() or len(pages) > 1) and any(p.editor is not None for p in pages)
        for p in pages:
            p.file_strip.sync()
            p.file_strip.setVisible(shown)
            p.file_mode_changed()
            p.show_files_panel(bool(panel and self.files_open), len(pages), panel)
            p.files_panel.refresh()

    def set_files_open(self, on):
        """The Files button or Ctrl+Shift+E (opening Filters or History closes it): for the window, whichever file is shown."""
        if on != self.files_open:
            self.files_open = on
            self.sync()

    def moved(self, strip, src, dst):
        """A tab was dragged in `strip`: the order of the files follows, in the other pages' strips too."""
        self.files.move(src, dst)
        for p in self.files.pages:
            if p.file_strip is not strip:
                p.file_strip.sync()
            p.files_panel.refresh()

    def cycle(self, by):
        if len(self.files.pages) > 1:
            self.select(self.files.step(by))

    def jump(self, n):
        """Ctrl+1..9: the n-th tab (the 9th is the last one, as in a browser)."""
        pages = self.files.pages
        i = len(pages) - 1 if n == 9 else n - 1
        if 0 <= i < len(pages):
            self.select(pages[i])

    def close_page(self, page, ask=True):
        """Close a file tab. False when the user cancels (unsaved changes). The last file's tab leaves an empty page (the empty
        window is shown); closing the empty page itself closes the window."""
        if page.editor is None and len(self.files.pages) == 1:
            self.close()
            return True
        if ask and not self._confirm(page):
            return False
        page.shut_down()
        was_shown = page is self.files.current
        self.stack.removeWidget(page)
        page.hide()
        page.deleteLater()
        after = self.files.close(page)
        if after is None:
            self.new_page()
        elif was_shown:
            self.select(after, ask=False)
        else:
            self.sync()
        return True

    def _confirm(self, page):
        """False if the user cancels closing `page`: an unsaved file is shown first, so the question is asked over it."""
        if page.has_unsaved():
            self.select(page, ask=False)
        return page.confirm_discard()

    def close_others(self, page):
        for p in list(self.files.pages):
            if p is not page and not self.close_page(p):
                return

    # ---- the window ---------------------------------------------------------------------------------------------------
    def _restore(self):
        geometry = window_settings().value("window/geometry")
        if geometry is None or not self.restoreGeometry(geometry):
            # first start: most of the screen, centred (a fixed 1400 x 850 was taller than a 1366 x 768 laptop screen)
            screen = _screen_area(self)
            w, h = min(1400, int(screen.width() * 0.85)), min(850, int(screen.height() * 0.85))
            self.resize(w, h)
            self.move(screen.center().x() - w // 2, screen.center().y() - h // 2)

    def resizeEvent(self, event):
        super().resizeEvent(event)
        if self.files.current is None:
            return
        self.files.current.file_strip.refit()   # (a tool tab that raised the minimum height may leave no room for a second row)
        room = _screen_area(self).height()
        room -= self.frameGeometry().height() - self.height()   # (the title bar)
        if self.height() > room and not self.isMaximized() and not self.isFullScreen():   # (grown for a row it no longer has)
            QTimer.singleShot(0, lambda: self._fit_height(room))

    def _fit_height(self, room):
        """Back within the screen's height (never under the minimum)."""
        # Asked again now: while Windows maximises the window (its button, or a drag to the top) the resize comes before the state,
        # and shrinking it then left the maximised window a few pixels short, the old status bar still drawn under it.
        if self.files.current is None or self.isMaximized() or self.isFullScreen():
            return
        for layout in (self.files.current.layout(), self.layout()):   # (else the minimum still counts the row just dropped)
            layout.activate()
        self.resize(self.width(), max(room, self.minimumSizeHint().height()))

    def changeEvent(self, event):
        if event.type() == QEvent.ActivationChange and self.isActiveWindow():
            global _last
            _last = self
        super().changeEvent(event)

    def closeEvent(self, event):
        pages = list(self.files.pages)
        if not all(self._confirm(p) for p in pages):   # each unsaved file asks; one Cancel keeps the window and every file
            event.ignore()
            return
        for p in pages:
            p.shut_down()
        s = window_settings()
        s.setValue("window/geometry", self.saveGeometry())   # size, place and maximised (restoreGeometry keeps it on a screen)
        s.remove("panel_width")   # (the side panels were once as wide as dragged: they all have one fixed width now)
        event.accept()
        # Not now: this object is still being closed. (The list's reference is what keeps a window alive.)
        QTimer.singleShot(0, lambda host=self: HOSTS.remove(host) if host in HOSTS else None)
