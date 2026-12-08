"""The "Go to sequence" popup (Ctrl+K): a filter box over the records of the open file, one line per record with its size; Enter or a
double click chooses. Same list and order as the Map's (records_list.arranged), every group open."""
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QDialog, QLabel, QLineEdit, QListWidget, QListWidgetItem, QVBoxLayout

import records_list


class GoToSequence(QDialog):
    def __init__(self, parent, records, current):
        super().__init__(parent)
        self.setWindowTitle("Go to Sequence")
        self.resize(420, 420)
        self.records, self.current, self.chosen = records, current, None
        column = QVBoxLayout(self)
        self.box = QLineEdit(placeholderText="Filter by name…")
        self.box.textChanged.connect(self._fill)
        self.box.installEventFilter(self)
        self.list = QListWidget()
        self.list.itemActivated.connect(self._pick)
        self.list.itemClicked.connect(self._pick)
        column.addWidget(self.box)
        column.addWidget(self.list)
        column.addWidget(QLabel("Up / Down and Enter, or click. Alt+Down / Alt+Up: next / previous sequence."))
        self._fill()

    def _fill(self):
        self.list.clear()
        for line in records_list.arranged(self.records, query=self.box.text(), other_open=True):
            if line[0] == "group":
                item = QListWidgetItem(f"Other sequences ({line[1]})")
                item.setFlags(Qt.NoItemFlags)
            else:
                item = QListWidgetItem(f"{line[1]}    {line[2]:,} bp")
                item.setData(Qt.UserRole, line[1])
                if line[1] == self.current and not self.box.text():
                    self.list.setCurrentItem(item)
            self.list.addItem(item)
        if self.list.currentRow() < 0:
            self.list.setCurrentRow(next((i for i in range(self.list.count()) if self.list.item(i).data(Qt.UserRole)), -1))

    def eventFilter(self, obj, event):
        if obj is self.box and event.type() == event.Type.KeyPress and event.key() in (Qt.Key_Up, Qt.Key_Down):
            self.list.keyPressEvent(event)   # the arrows move the list while the box keeps the focus
            return True
        return super().eventFilter(obj, event)

    def _pick(self, item=None):
        item = item or self.list.currentItem()
        if item is not None and item.data(Qt.UserRole):
            self.chosen = item.data(Qt.UserRole)
            self.accept()

    def keyPressEvent(self, event):
        if event.key() in (Qt.Key_Return, Qt.Key_Enter):
            self._pick()
        else:
            super().keyPressEvent(event)


def choose(parent, records, current):
    """The name picked in the popup, or None."""
    dialog = GoToSequence(parent, records, current)
    return dialog.chosen if dialog.exec() else None
