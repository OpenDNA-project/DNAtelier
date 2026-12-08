"""The legend of the Alignment view (its "?" button): small drawings of what the view draws, in its own colours, each with a line of words.

The drawings are painted from the view's colour constants (genome_view, alignments), so a colour changed there changes here. Several
marks of a kind share one drawn read (the four mismatch bases, a small and a large insertion); the groups that are not in use (the
colouring of the reads by strand, or by pair) are folded. Only what the view draws is in it: how to work the tracks is in the quick guide.
"""
from PySide6.QtCore import QPointF, QRectF, Qt, Signal
from PySide6.QtGui import QBrush, QColor, QLinearGradient, QPainter, QPen, QPolygonF
from PySide6.QtWidgets import QFrame, QGridLayout, QLabel, QScrollArea, QToolButton, QVBoxLayout, QWidget

from sequence_view import TEMP_COLOR

SAMPLE_W, SAMPLE_H = 150, 18   # px: the drawing in front of each line


class Sample(QWidget):
    """One drawing: `paint(painter, rect, view)` draws it in a SAMPLE_W x SAMPLE_H box (`view` is the genome_view module for its colours)."""

    def __init__(self, paint, view):
        super().__init__()
        self.paint_fn, self.view = paint, view
        self.setFixedSize(SAMPLE_W, SAMPLE_H)

    def paintEvent(self, event):
        p = QPainter(self)
        p.setRenderHint(QPainter.Antialiasing)
        self.paint_fn(p, QRectF(0, 0, SAMPLE_W, SAMPLE_H), self.view, self.palette())
        p.end()


# ---------------------------------------------------------------------------------------------------- the drawings

def read_bar(p, r, colour, x0=6, x1=SAMPLE_W - 6):
    """A read: a bar across the drawing, the colour it would have. Returns its rectangle."""
    bar = QRectF(x0, r.height() / 2 - 5, x1 - x0, 10)
    p.fillRect(bar, colour)
    return bar


def read_of(colour, *marks):
    """A drawing of a read in `colour` with the `marks` ("name", x) drawn on it (the view's own marks)."""
    def paint(p, r, v, pal):
        bar = read_bar(p, r, QColor(colour))
        for kind, x, *rest in marks:
            if kind == "base":
                p.fillRect(QRectF(x, bar.top(), 3, bar.height()), QColor(v.BASE_COLORS[rest[0]]))
            elif kind == "ins":
                p.fillRect(QRectF(x - 1, bar.top() - 1, 2, bar.height() + 2), QColor(v.INSERTION_COLOR))
            elif kind == "big":   # a large insertion: wide, outlined, its length beside it
                p.setPen(QPen(pal.text().color(), 1))
                p.setBrush(QColor(v.INSERTION_COLOR))
                p.drawRect(QRectF(x - 3, bar.top() - 1, 6, bar.height() + 2))
                p.setBrush(Qt.NoBrush)
                p.drawText(QPointF(x + 6, bar.bottom()), "+25")
            elif kind == "del":   # a gap with a line
                p.fillRect(QRectF(x, bar.top(), rest[0], bar.height()), pal.base().color())
                p.setPen(pal.mid().color())
                p.drawLine(QPointF(x, r.center().y()), QPointF(x + rest[0], r.center().y()))
            elif kind == "clip":   # the end (left, right or both) fades to the break colour, as the view paints it
                ends = {"left": [(bar.left(), bar.left() + v.CLIP_FADE)], "right": [(bar.right(), bar.right() - v.CLIP_FADE)]}
                for edge, inner in ends["left"] + ends["right"] if x == "both" else ends[x]:
                    c = QColor(v.JUNCTION_COLOR)
                    g = QLinearGradient(inner, 0, edge, 0)
                    g.setColorAt(0, QColor(c.red(), c.green(), c.blue(), 0))
                    g.setColorAt(1, c)
                    p.fillRect(QRectF(min(edge, inner), bar.top(), v.CLIP_FADE, bar.height()), QBrush(g))
            elif kind == "outline":   # the mate is unmapped
                p.setPen(QPen(QColor(v.MATE_UNMAPPED_COLOR), 1))
                p.setBrush(Qt.NoBrush)
                p.drawRect(bar)
    return paint


def solid(colour, alpha=255):
    def paint(p, r, v, pal):
        c = QColor(colour(v) if callable(colour) else colour)
        c.setAlpha(alpha)
        p.fillRect(QRectF(6, 2, 22, r.height() - 4), c)
    return paint


def boxes(label_colours, texts=None):
    """Variant boxes side by side: one per colour, each with its short label."""
    def paint(p, r, v, pal):
        x = 6.0
        for i, c in enumerate(label_colours):
            c = QColor(c(v) if callable(c) else c)
            box = QRectF(x, 1, 32, r.height() - 2)
            p.fillRect(box, c)
            if texts:
                p.setPen(QColor("white"))
                p.drawText(box, Qt.AlignCenter, texts[i])
            x += 36
    return paint


def depth(p, r, v, pal):
    """Coverage: the depth as grey bars, higher in the middle."""
    base = r.height() - 1
    for i, h in enumerate((5, 9, 13, 16, 16, 15, 11, 6)):
        p.fillRect(QRectF(6 + i * 14, base - h, 13, h), QColor(v.COVERAGE_COLOR))


def split_depth(p, r, v, pal):
    """Coverage where the reads differ: the bar is split by base."""
    base = r.height() - 1
    p.fillRect(QRectF(6, base - 14, 40, 14), QColor(v.COVERAGE_COLOR))
    p.fillRect(QRectF(46, base - 14, 14, 14 * 0.4), QColor(v.COVERAGE_COLOR))
    p.fillRect(QRectF(46, base - 14 * 0.6, 14, 14 * 0.6), QColor(v.BASE_COLORS["G"]))
    p.fillRect(QRectF(60, base - 14, 40, 14), QColor(v.COVERAGE_COLOR))


def flag_mark(p, r, v, pal):
    """The consensus-change triangle at the top of the coverage."""
    c = QColor(v.FLAG_COLOR)
    p.setBrush(c)
    p.setPen(Qt.NoPen)
    p.drawPolygon(QPolygonF([QPointF(10, 3), QPointF(22, 3), QPointF(16, 14)]))


def gap_box(p, r, v, pal):
    c = QColor(v.FLAG_COLOR)
    box = QRectF(6, 2, 40, r.height() - 4)
    p.fillRect(box, QBrush(c, Qt.BDiagPattern))
    p.setPen(c)
    p.drawRect(box)


def faded_pair(p, r, v, pal):
    """A minority variant (faded, its share beside it) next to a consensus one (solid)."""
    c = QColor(v.BASE_COLORS["T"])
    c.setAlpha(110)
    p.fillRect(QRectF(6, 1, 32, r.height() - 2), c)
    p.setPen(pal.text().color())
    p.drawText(QRectF(42, 0, 34, r.height()), Qt.AlignVCenter | Qt.AlignLeft, "12%")
    p.fillRect(QRectF(82, 1, 32, r.height() - 2), QColor(v.BASE_COLORS["T"]))


def line_of(colour):
    def paint(p, r, v, pal):
        p.setPen(QPen(QColor(colour(v)), 2))
        p.drawLine(QPointF(6, r.center().y()), QPointF(60, r.center().y()))
    return paint


def region(p, r, v, pal):
    p.fillRect(QRectF(6, 2, 60, r.height() - 4), QColor("#ffe082"))


# ---------------------------------------------------------------------------------------------------- the window

class Fold(QWidget):
    """A group of lines that opens and closes (the head is a flat button with an arrow)."""

    def __init__(self, title, open_):
        super().__init__()
        self.button = QToolButton(text=title, checkable=True, checked=open_, toolButtonStyle=Qt.ToolButtonTextBesideIcon,
                                  arrowType=Qt.DownArrow if open_ else Qt.RightArrow, autoRaise=True)
        font = self.button.font()
        font.setBold(True)
        self.button.setFont(font)
        self.button.setStyleSheet("QToolButton, QToolButton:checked { border: none; background: transparent; }")
        self.body = QWidget(visible=open_)
        self.grid = QGridLayout(self.body)
        self.grid.setContentsMargins(0, 0, 0, 0)
        self.grid.setColumnStretch(1, 1)
        box = QVBoxLayout(self)
        box.setContentsMargins(0, 4, 0, 0)
        box.addWidget(self.button)
        box.addWidget(self.body)
        self.button.toggled.connect(self._toggle)

    def _toggle(self, on):
        self.button.setArrowType(Qt.DownArrow if on else Qt.RightArrow)
        self.body.setVisible(on)


def section(title, rows, view, fold=None):
    """A titled group of (drawing, words) lines. `fold`: None for a plain title, else whether the group starts open."""
    if fold is None:
        group = QWidget()
        grid = QGridLayout(group)
        grid.setContentsMargins(0, 4, 0, 0)
        grid.setColumnStretch(1, 1)
        head = QLabel(f"<b>{title}</b>")
        grid.addWidget(head, 0, 0, 1, 2)
        first = 1
    else:
        group = Fold(title, fold)
        grid, first = group.grid, 0
    for i, (paint, text) in enumerate(rows, first):
        grid.addWidget(Sample(paint, view), i, 0)
        label = QLabel(text, wordWrap=True)
        label.setTextFormat(Qt.RichText)
        grid.addWidget(label, i, 1)
    return group


def build(view):
    """The legend's content; `view` is the genome_view module (colours, limits) and its settings are read now."""
    from alignments import COLORS, LABELS, MIN_CLIP, setting
    pct, consensus, min_depth = setting("variant_pct"), setting("consensus_pct"), setting("min_depth")
    grey = QColor(COLORS["normal"])
    pair_keys = ("normal", "larger", "smaller", "LL", "RR", "RL", "elsewhere")
    pairs = [(read_of(COLORS[k]), LABELS[k] or "normal pair, or an unpaired read") for k in pair_keys]
    by_pair = setting("color_by") == "Pair orientation & insert size"
    body = QWidget()
    column = QVBoxLayout(body)
    column.setContentsMargins(10, 6, 10, 10)
    column.addWidget(section("Coverage (the grey bars over the reads)", [
        (depth, "how many reads cover each base; the peak is written at the left (right-click: log scale)"),
        (split_depth, f"split by base where over {pct} % of the reads differ from the sequence"),
        (flag_mark, f"consensus change: over {consensus} % of the reads differ, {min_depth}+ reads deep"),
    ], view))
    column.addWidget(section("Variants (the row under the coverage)", [
        (boxes([lambda v, b=b: v.BASE_COLORS[b] for b in "ACGT"], ["A", "C", "G", "T"]), "substitution, in the colour of the new base"),
        (boxes([lambda v: v.DELETION_COLOR, lambda v: v.INSERTION_COLOR], ["−3 bp", "+A"]), "deletion (grey) and insertion (purple)"),
        (boxes([lambda v: v.JUNCTION_COLOR], ["break"]), "reads break here: they stop matching, as at the edge of an insertion or a rearrangement"),
        (gap_box, "hatched: no read covers this stretch, between covered ones"),
        (faded_pair, "faded: only some of the reads, their share beside it; solid: consensus change"),
    ], view))
    column.addWidget(section("Reads (the grey bars)", [
        (read_of(grey, ("base", 30, "A"), ("base", 55, "C"), ("base", 80, "G"), ("base", 105, "T")), "mismatch, in the colour of the read's base"),
        (read_of(grey, ("ins", 45), ("big", 100)), "insertion: a thin bar; 10 bases or more: wide and outlined, with its length"),
        (read_of(grey, ("del", 55, 30)), "deletion: a gap with a line"),
        (read_of(grey, ("clip", "both")), f"clipped end ({MIN_CLIP}+ bases the aligner left out): fades to the break colour; "
                                          "its size is in the read's details"),
        (read_of(QColor(grey.red(), grey.green(), grey.blue(), 90)), "faded: mapping quality 0, it could map elsewhere"),
        (read_of(grey, ("outline", 0)), "purple outline: its mate is not mapped"),
    ], view))
    column.addWidget(section("Read colours by pair orientation and insert size", pairs, view, fold=by_pair))
    column.addWidget(section("Read colours by strand", [
        (read_of(COLORS["forward"]), "forward strand"), (read_of(COLORS["reverse"]), "reverse strand"),
    ], view, fold=not by_pair))
    column.addWidget(section("Other tracks", [
        (line_of(lambda v: v.GC_COLOR), "GC % of the sequence, 20 to 80 %"),
        (solid("#5e35b1"), "primer site in this file; orange when it has mismatches"),
        (solid(lambda v: TEMP_COLOR), "primer not in this file: designed here, or only in the primer database"),
        (solid(lambda v: v.SIGNAL_COLOR), "signal (bigWig, bedGraph, wig): bars, a line or a heatmap, light low and dark high"),
        (region, "highlighted region"),
    ], view))
    column.addStretch(1)
    return body


class LegendWindow(QScrollArea):
    """The legend in its own small window (stays on top of the app), until closed or its button is clicked again."""
    closed = Signal()

    def __init__(self, parent):
        super().__init__(parent)
        import genome_view
        self.view = genome_view
        self.setWindowFlags(Qt.Tool)
        self.setWindowTitle("Alignment View Legend")
        self.setFrameShape(QFrame.NoFrame)
        self.setWidgetResizable(True)
        self.refresh()
        self.resize(470, 640)

    def refresh(self):
        """Draw it again (a threshold or the colouring changed)."""
        self.setWidget(build(self.view))

    def closeEvent(self, event):
        self.closed.emit()
        super().closeEvent(event)
