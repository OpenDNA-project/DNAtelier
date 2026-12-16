"""The table of hits you tick, shared by Detect Features and the Plasmid Checkup's phases: one row per hit (or element) with a box to tick on
its name, the sort and filter of DataTable, and the hits the user ticked given back. What is ticked at the start (annotation.default_choice)
and what applying the ticks does (annotation.apply_hits) are in annotation.py, with the hits themselves."""
from PySide6.QtCore import QSignalBlocker, Qt
from PySide6.QtWidgets import QAbstractItemView

from data_table import DataTable
from uikit import fit_columns

HIT_COLUMNS = ["Name", "Type", "Location", "Identity", "Strength", "Source", "Found by", "In the file"]
HIT_FILTERED = ["Type", "Source", "Found by", "In the file"]


def location_text(start, end, strand, length):
    """"101–160 →": 1-based, `end` (and `start`) through the origin wrapped, the arrow of the strand."""
    return f"{start % length + 1:,}–{(end - 1) % length + 1:,} {'→' if strand > 0 else '←'}"


def hit_cells(h, length):
    """([the cells of a hit under HIT_COLUMNS], {column: sort key}): Location and Identity sort by number, the others by their text."""
    import annotation   # (it imports this module)
    ident = f"{h.identity * 100:.0f} %{' (protein)' if h.protein else ''}"
    return ([h.name, h.kind, location_text(h.start, h.end, h.strand, length), ident, h.measured, h.source, h.origin, annotation.status(h)],
            {2: (h.start, h.end), 3: h.identity})


def hit_tip(h):
    """What the tooltip of a hit's name says of its row, or ""."""
    import annotation   # (it imports this module)
    if h.reversed is not None:
        return "Annotated in the other direction: ticked, Add turns the file's feature round (its name and notes stay)"
    if h.update is not None:
        ticked = annotation.update_default(h)
        return (f"The file has {h.update.label or h.update.kind} here. Ticked, it is replaced by this part (its type, place and name; your name and "
                f"notes are kept in a note; your colours and genetic code stay, and your reading frame when the part starts on the same base)." + ("" if ticked else " Not ticked at the start: the bases or the name differ."))
    if h.known:
        return "Already annotated"
    if annotation.is_fragment(h):
        return "A fragment of a part: not ticked at the start"
    if h.origin == annotation.BOTH:
        return f"Found by both. pLannotate calls it {h.also.name} ({h.also.source.split(': ')[-1]}, {h.also.identity * 100:.0f} % identity)."
    return ""


def freeze(table):
    """The ticks of a table of rows to tick are shown but cannot be changed (a confirmed phase)."""
    with QSignalBlocker(table):
        for r in range(table.rowCount()):
            item = table.item(r, 0)
            if item is not None:
                item.setFlags(item.flags() & ~Qt.ItemIsUserCheckable)


class HitTable(DataTable):
    """A DataTable of rows you tick. `columns`, `filtered` as for DataTable; `right`: the numbers of the columns written as numbers (right-aligned)."""

    def __init__(self, columns=HIT_COLUMNS, filtered=HIT_FILTERED, right=(3,), parent=None):
        super().__init__(columns, filtered=filtered, parent=parent)
        self.right, self.rows = set(right), []
        self.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.setEditTriggers(QAbstractItemView.NoEditTriggers)
        fit_columns(self, stretch=len(columns) - 1, fill=True)

    def fill(self, rows, cells, ticked, tip=None):
        """One row per item of `rows`. `cells(item)`: ([texts], {column: sort key}); `ticked`: the items to tick; `tip(item)`: the tooltip of its
        name. Signals are blocked meanwhile (each tick written would tell the owner of a half-filled table)."""
        on = set(map(id, ticked))
        self.rows = list(rows)
        with QSignalBlocker(self), self.refilling(len(self.rows)):
            for i, h in enumerate(self.rows):
                texts, keys = cells(h)
                for c, text in enumerate(texts):
                    item = self.put(i, c, text, key=keys.get(c), right=c in self.right)
                    if c == 0:
                        item.setCheckState(Qt.Checked if id(h) in on else Qt.Unchecked)
                        if tip and tip(h):
                            item.setToolTip(tip(h))

    def ticked(self):
        """The items ticked, in the order shown."""
        return [self.rows[self.data_row(r)] for r in range(self.rowCount()) if self.item(r, 0).checkState() == Qt.Checked]
