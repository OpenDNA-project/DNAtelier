"""The view picker of a pane: a button that opens a popup with one column per category (Views, Annotations, Tools).
Each column has a dark heading band and, under it, the views on a lighter background, lined up with the heading. The colours come
from theme.py (roles "group_*"), so the popup follows the light / dark theme and the same roles can be used for any
other grouped list."""
from PySide6.QtCore import QEvent, QObject, QPoint, Qt, Signal
from PySide6.QtWidgets import QFrame, QHBoxLayout, QLabel, QPushButton, QVBoxLayout, QWidget

import icons
import theme
import tool_settings
import wip

OWN_TAB_SIZE = 13   # px: the own-tab mark
OWN_TAB_TIP = "Opens in its own tab"
INDENT = 16   # px: left padding of an item: the same as its heading's, so each column lines up (the columns already group them)


def popup_style():
    """The stylesheet of the popup, from the current theme's group colours."""
    c = theme.hex
    return (f"QFrame#viewPicker {{ background: {c('group_border')}; border: 1px solid {c('group_border')}; }}"
            f"QWidget#column {{ background: {c('group_item_bg')}; }}"
            f"QLabel#heading {{ background: {c('group_header_bg')}; color: {c('group_header_fg')}; font-weight: 700; padding: 7px 16px; }}"
            f"QPushButton#item {{ background: {c('group_item_bg')}; color: {c('group_item_fg')}; text-align: left; border: none;"
            f" padding: 5px 16px 5px {INDENT}px; }}"
            f"QPushButton#item:hover {{ background: {c('group_item_hover_bg')}; }}"
            f"QPushButton#item[current=\"true\"] {{ font-weight: 700; }}"
            f"QFrame#divider {{ background: {c('group_border')}; border: none; margin: 0 {INDENT}px; }}")


class _Hover(QObject):
    """Event filter of the popup's items: the pointer entering one shows its submenu column (if it has one) and hides the others."""

    def __init__(self, popup, side):
        super().__init__(popup)
        self.popup, self.side, self.shown = popup, side, None

    def eventFilter(self, item, event):
        if event.type() == QEvent.Enter and self.side:
            shown = item.property("view") if item.property("view") in self.side else None
            if shown != self.shown:
                self.shown = shown
                for name, column in self.side.items():
                    column.setVisible(name == shown)
                self.popup.adjustSize()
                over = self.popup.frameGeometry().right() - self.popup.screen().availableGeometry().right()
                if over > 0:   # the side column ran off the screen: shift the popup left
                    self.popup.move(self.popup.x() - over, self.popup.y())
        return False


class ViewPicker(QPushButton):
    """Shows the current view's name; a click opens the popup. `groups()` returns [(category, [view names])] when it opens."""
    chosen = Signal(str)

    def __init__(self, groups, submenus=None, own_tab=()):
        super().__init__()
        # `submenus`: {view name: [labels]}: hovering that view shows the labels in a column beside; a label emits "view: label".
        # `own_tab`: the views that open in a tab of their own: their entry carries a small mark and says so in its tooltip.
        self.groups, self.name, self.popup, self.submenus, self.own_tab = groups, "", None, submenus or {}, own_tab
        # As wide as the longest view name it can show: picking "Plasmid Checkup" after "Map" no longer widens the button and
        # pushes the options and help buttons beside it along.
        names = [n for _, group in groups() for n in group if n]
        widest = max((self.fontMetrics().horizontalAdvance(f"{tool_settings.LABELS.get(n, n)}  ▾") for n in names), default=0)
        self.setFixedWidth(max(140, widest + 32))
        self.clicked.connect(self.open_popup)

    def current(self):
        return self.name

    def set_current(self, name):
        self.name = name
        self.setText(f"{tool_settings.LABELS.get(name, name)}  ▾")   # (the saved name of a view can differ from the one shown)

    def open_popup(self, anchor=None):
        """Open the popup under the button, or under `anchor` (any widget: lets another button use this picker), a column
        per category, and return it."""
        popup = QFrame(self, Qt.Popup)
        popup.setObjectName("viewPicker")
        popup.setStyleSheet(popup_style())
        row = QHBoxLayout(popup)
        row.setContentsMargins(1, 1, 1, 1)
        row.setSpacing(1)
        side = {}   # view name -> its hidden submenu column, shown while the pointer is on that view
        hover = _Hover(popup, side)
        for category, names in self.groups():
            column, box = self._column(category)
            for name in names:
                if name is None:   # a thin line between two sets of views
                    line = QFrame(frameShape=QFrame.HLine)
                    line.setObjectName("divider")
                    line.setFixedHeight(1)
                    box.addSpacing(4)
                    box.addWidget(line)
                    box.addSpacing(4)
                    continue
                item = self._item(tool_settings.LABELS.get(name, name) + ("   ›" if name in self.submenus else ""), name)
                item.setProperty("current", name == self.name)
                item.setProperty("view", name)
                item.installEventFilter(hover)
                if name in self.submenus:
                    side[name] = self._submenu(name)
                marks, tips = QHBoxLayout(item), []   # at the right end of the entry: the WIP tag of an unfinished view, then the own-tab mark
                marks.setContentsMargins(0, 0, 16, 0)
                marks.setSpacing(wip.GAP)
                marks.addStretch()
                room = item.fontMetrics().horizontalAdvance(item.text()) + 2 * INDENT   # (the popup's padding is not applied yet: sizeHint would leave it out)
                if name in wip.VIEWS and wip.is_wip(wip.VIEWS[name]):
                    tag = wip.Badge(wip.VIEWS[name], mouse=False)
                    marks.addWidget(tag)
                    room += tag.width() + wip.GAP
                    tips.append(wip.tip(wip.VIEWS[name]))
                if name in self.own_tab:
                    marks.addWidget(self._own_tab_mark())
                    room += OWN_TAB_SIZE + wip.GAP
                    tips.append(OWN_TAB_TIP)
                item.setMinimumWidth(room)
                item.setToolTip("\n\n".join(tips))
                box.addWidget(item)
            box.addStretch()
            row.addWidget(column)
        for column in side.values():
            row.addWidget(column)
        anchor = anchor or self
        popup.move(anchor.mapToGlobal(QPoint(0, anchor.height())))
        popup.show()
        self.popup = popup
        return popup

    @staticmethod
    def _column(title):
        """(a popup column, its layout) under a heading."""
        column = QWidget()
        column.setObjectName("column")
        column.setAttribute(Qt.WA_StyledBackground, True)
        box = QVBoxLayout(column)
        box.setContentsMargins(0, 0, 0, 6)
        box.setSpacing(0)
        heading = QLabel(title)
        heading.setObjectName("heading")
        box.addWidget(heading)
        return column, box

    @staticmethod
    def _own_tab_mark():
        """The small icon of an entry that opens in a tab of its own, in the popup's text colour."""
        mark = QLabel(objectName="ownTab", scaledContents=True)
        mark.setAttribute(Qt.WA_TransparentForMouseEvents)
        mark.setFixedSize(OWN_TAB_SIZE, OWN_TAB_SIZE)
        mark.setPixmap(icons.own_tab_pixmap(theme.color("group_item_fg")))
        return mark

    def _item(self, text, choice):
        """A flat button of the popup that chooses `choice`."""
        item = QPushButton(text)
        item.setObjectName("item")
        item.setFlat(True)
        item.setCursor(Qt.PointingHandCursor)
        item.clicked.connect(lambda _checked=False: self._choose(choice))
        return item

    def _submenu(self, name):
        """The hidden column of `name`'s choices."""
        column, box = self._column(name)
        for label in self.submenus[name]:
            box.addWidget(self._item(label, f"{name}: {label}"))
        box.addStretch()
        column.hide()
        return column

    def _choose(self, name):
        if self.popup is not None:
            self.popup.close()
        self.chosen.emit(name)
