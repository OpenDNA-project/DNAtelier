"""The Assembly panel: a tab of its own (Tools > Assembly; not a pane, so it is not in the pane drop-down).
Top: the method and its options, then the map: small fragment boxes with a compact pill for every junction between
them (what joins, Tm, GC, and the verdict of its checks), an arrow that loops back to Fragment 1 when the product
is a circle, and, beside it, the product as a ring (circle) or a bar (line). Bottom: the program's own sequence view,
read-only, on the file behind the selected fragment: select the stretch to use, or click the two primers that
amplify it. The primers designed for the fragment are drawn there too, with their tails. A click on a junction opens the
junction inspector (JunctionDialog): the same sequence view on the product around the joint, the top strand alone, with
what each fragment and each primer contributes marked on it and the checks of that junction under it.

Flow: choose a method and the number of fragments; click a gray box and say where its DNA comes from;
select a stretch (or two primers) in the sequence view and press Use; the junctions are checked at
once; "Design Primers" designs primers that carry what the method needs; when every junction
checks out, "Perform Assembly" makes the exact product. The references are in Help > Citations.
"""
import math
import re
from html import escape, unescape
from pathlib import Path
from types import SimpleNamespace

from PySide6.QtCore import QPointF, QRectF, Qt, Signal
from PySide6.QtGui import (
    QColor, QFont, QFontMetrics, QFontMetricsF, QKeySequence, QPainter, QPainterPath, QPalette, QPen, QPolygonF,
)
from PySide6.QtWidgets import (
    QAbstractItemView, QCheckBox, QComboBox, QDialog, QDoubleSpinBox, QFileDialog, QFrame, QGridLayout,
    QHBoxLayout, QLabel, QListWidget, QListWidgetItem, QMenu, QMessageBox, QPushButton, QRadioButton, QScrollArea, QSpinBox, QSplitter,
    QTableWidget, QStackedWidget, QTableWidgetItem, QTabWidget, QTextBrowser, QVBoxLayout, QWidget,
)

import recombineering as R
import runner
from assembly import (
    FRAG_COLORS, GG_ENZYMES, GIBSON_DEFAULTS, GIBSON_LIMITS, JOINED_BY, MAX_EXISTING, RESTRICTION, TAIL_COLOR, Frag, analyse, auto_primers, cut_fragment, digest_pieces,
    end_words, joint_line, joints_html, junction_cards, junction_html, piece_verdict, junction_summary, oligo_checks, piece_doc, row_template, row_tm, simulate, snapshot,
)
from kld import KldPage
from editor import STORED_KINDS, Editor, annotations, complement, feature_color, mono_font, stored_primers
from primer_db import add_primers, db
from primer_panel import MARKS, checks_html, score, worst
from sequence_view import SequenceView
from sourcefiles import OPEN_FILTER, add_recent, reachable, read_document, recent_files, shown_name
from uikit import fit_columns, plural, right_aligned, run_busy
import button_style
import theme
import units
from user_error import UserError
import wip

MAX_FRAGMENTS = 12
DIGEST_MAX = 200_000          # bp: a source longer than this is not digested to propose fragments (select a stretch first)
WHOLE_FILE_MAX = 200_000    # bp: a file up to this size is used whole as soon as it is chosen
LEVEL_COLORS = theme.Live({"ok": "status_ok", "warn": "status_warn", "bad": "status_bad", "info": "status_info"})


def region_of(start, end, length):
    """The region a recombineering target loses, from a slot that holds what it keeps: that slot runs from the region's
    end round to its start, so the region is everything in between."""
    return end - length, start


# ---- the map ----------------------------------------------------------------------------------------------


class AssemblyMap(QWidget):
    """The assembly in order: small fragment boxes and, between them, a junction. An empty fragment is a gray
    box named Fragment N; a filled one is an arrow (the way it is read: left = reverse-complemented) with a mini
    map of its features. A junction is a compact pill: what joins the two neighbours and its Tm and GC, in the
    colour of its verdict (green ✓ passed; orange ? and red ✗ name the checks that did not pass, the reasons are in
    its tooltip and its detail). A circular assembly has one junction more, the last, and an arrow that leaves it,
    runs back over the boxes and enters Fragment 1: the loop is closed where the eye follows the fragments, not only
    in the product. Click a gray box (or the ▾ of a filled one) to choose where its DNA comes from, click a filled
    one to select it, drag to reorder, double-click to reverse-complement, click a junction for its full detail.
    The product itself is the ProductTile beside the map."""

    picked = Signal(int)                 # a fragment was selected
    source_asked = Signal(int, object)   # (index, global position): choose where this fragment's DNA comes from
    menu_asked = Signal(int, object)     # right-click: everything that can be done to this fragment
    reordered = Signal(int, int)         # drag: move fragment i to position j
    flip_asked = Signal(int)             # double-click
    junction_clicked = Signal(int)

    BOX_W, BOX_H, TOP = 124, 78, 8
    LANE, LANES = 8, 2                   # height of a feature lane in a box, lanes per box
    GAP, PILL_MIN = 46, 84
    LOOP_H, LOOP_X, LOOP_R = 30, 34, 7   # the return arrow: the band above the boxes, the room left of Fragment 1, its corner radius
    EMPTY_HINT = "click to choose a source"
    BOTTOM = 8                           # room under the boxes
    # How to use it, as the map's tooltip where nothing else is under the pointer (it was a permanent line under the map).
    HELP = ("Click a gray box to choose its source · drag a fragment to reorder · right-click a fragment for everything else · "
            "click a junction for details")

    def __init__(self):
        super().__init__()
        self.slots, self.circular, self.cards, self.hints, self.fchecks = [], False, [], [], {}
        self.titles = None   # recombineering: what the boxes are called instead of "Fragment n"
        self.target = None   # the box that only marks a region to replace (the target of an edit): a plain rectangle, fixed in place
        self.current, self.dragging, self.tracks, self.counts = -1, False, [], []
        self.boxes, self.card_rects = [], []   # card_rects: where each junction (its pill) is
        self.loop = None                       # the return arrow of a circular assembly: (leave x, y, right x, top y, left x)
        self.small = QFont(self.font())
        self.small.setPointSizeF(max(7.0, self.small.pointSizeF() - 1.5))
        self.bold = QFont(self.small)
        self.bold.setBold(True)
        self.setMouseTracking(True)
        self._compute()

    def refresh(self, slots, circular, cards=(), select=None, hints=(), fchecks=None):
        """`cards`: junction_cards(design) after an analysis, else none. `hints`: a line for each empty box.
        `fchecks`: {fragment: [(name, level, text)]} drawn as a mark on the box."""
        self.slots, self.circular, self.cards = list(slots), circular, list(cards)
        self.hints, self.fchecks = list(hints), dict(fchecks or {})
        if select is not None:
            self.current = select
        self.current = min(self.current, len(self.slots) - 1)
        self.tracks = [self._track(f) if f else [] for f in self.slots]
        self.counts = [len(annotations(f.doc.features(), STORED_KINDS)) if f else 0 for f in self.slots]   # for the tooltip, not at every move
        self._compute()
        self.update()

    # -- the features drawn inside a box
    def _track(self, f):
        """[(parts, lane, colour, strand, label)], parts as fractions of the fragment's length; features that would
        overlap go in the next lane (2 lanes, 300 features)."""
        length, lanes, out = max(len(f.seq), 1), [], []
        for ft in sorted((x for x in annotations(f.doc.features(), STORED_KINDS) if x.spans), key=lambda x: x.spans[0][0])[:300]:
            parts = [(s / length, e / length) for s, e in units.pieces(ft, f.doc.length, f.doc.circular)]
            first, last = min(a for a, _ in parts), max(b for _, b in parts)
            lane = next((k for k, end in enumerate(lanes) if end <= first), len(lanes))
            if lane >= self.LANES:
                continue
            if lane == len(lanes):
                lanes.append(last)
            else:
                lanes[lane] = last
            out.append((parts, lane, feature_color(ft), ft.strand, ft.label))
        return out

    def _inner(self, i):
        box, flipped = self.boxes[i], self.slots[i].flipped
        head = 0.0 if i == self.target else min(12.0, box.width() / 4)   # a plain box has no arrow head to keep clear of
        return box.left() + 5 + (head if flipped else 0), box.width() - 10 - head, box.top() + 34

    def _feature_rect(self, inner, part, lane):
        left, width, top = inner
        a, b = part
        x0 = left + a * width
        return QRectF(x0, top + lane * self.LANE, max(2.0, left + b * width - x0), self.LANE - 1.5)

    def _draw_features(self, p, i):
        inner = self._inner(i)
        left, width, top = inner
        p.setPen(Qt.NoPen)
        p.setBrush(QColor(255, 255, 255, 90))
        p.drawRoundedRect(QRectF(left - 2, top - 2, width + 4, self.LANE * self.LANES + 2), 3, 3)
        p.setPen(QPen(QColor(0, 0, 0, 110), 0.7))
        for parts, lane, color, strand, _ in self.tracks[i]:
            p.setBrush(color)
            for part in parts:
                r = self._feature_rect(inner, part, lane)
                tip, mid = min(4.0, r.width() / 2), r.center().y()
                pts = ([(r.right(), r.top()), (r.left() + tip, r.top()), (r.left(), mid), (r.left() + tip, r.bottom()), (r.right(), r.bottom())]
                       if strand < 0 else
                       [(r.left(), r.top()), (r.right() - tip, r.top()), (r.right(), mid), (r.right() - tip, r.bottom()), (r.left(), r.bottom())])
                p.drawPolygon(QPolygonF([QPointF(x, y) for x, y in pts]))

    def _feature_at(self, i, pos):
        inner = self._inner(i)
        for parts, lane, _, _, label in self.tracks[i]:
            if any(self._feature_rect(inner, part, lane).contains(pos) for part in parts):
                return label

    # -- geometry: boxes with a junction between each pair, left to right
    @staticmethod
    def _failed(card):
        """The short names of the checks of a junction that did not pass (an orange ? or a red ✗), worst first."""
        return [name for name, level, _ in sorted(card.chips, key=lambda c: c[1] != "bad") if level in ("warn", "bad")]

    def _pill_lines(self, card):
        """(bold line, second line, level of the second): what joins, then Tm and GC when it is fine, else what is wrong."""
        main = ("↻ " if card.closing else "") + MARKS.get(card.level, ("", ""))[0] + " " + card.brief[0]
        if card.level not in ("warn", "bad"):
            return main, card.brief[1], "ok"
        failed = self._failed(card)
        return main, (" · ".join(failed[:3]) + (" …" if len(failed) > 3 else "")) if card.brief[1] else "click for why", card.level

    def _pill_size(self, j, card):
        main, second, _ = self._pill_lines(card)
        sm = QFontMetrics(self.small)
        widest = max(QFontMetrics(self.bold).horizontalAdvance(main), sm.horizontalAdvance(second), sm.horizontalAdvance(self.junction_name(j)))
        return max(self.PILL_MIN, widest + 22), 3 * sm.height() + 10

    @staticmethod
    def junction_name(j):
        """What the junction between box j and the next is called, in every assembly panel."""
        return f"Junction {j + 1}"

    def box_name(self, i):
        """What box i is called, in every assembly panel: its role in an edit, else its number."""
        return self.titles[i] if self.titles and 0 <= i < len(self.titles) else f"Fragment {i + 1}"

    def _compute(self):
        n = len(self.slots)
        sizes = [self._pill_size(j, c) for j, c in enumerate(self.cards)]
        # The band above the boxes is kept in a line too: ticking Circular moves nothing below the map.
        mid = self.TOP + self.LOOP_H + (self.BOX_H + 16) / 2
        self.boxes, self.card_rects, self.loop = [], [], None
        x = float(self.LOOP_X if self.circular else 10)
        for i in range(n):
            self.boxes.append(QRectF(x, mid - self.BOX_H / 2, self.BOX_W, self.BOX_H))
            x += self.BOX_W
            if i < len(sizes):
                w, h = sizes[i]
                self.card_rects.append(QRectF(x + 8, mid - h / 2, w, h))
                x += 16 + w
            elif i < n - 1:
                x += self.GAP
        if self.circular and self.boxes:
            # It leaves the last junction (the last box while there are no junctions yet), runs back above the boxes, enters Fragment 1.
            leave = self.card_rects[-1].right() if len(self.card_rects) == n else self.boxes[-1].right()
            x = leave + 2 * self.LOOP_R + 6
            self.loop = (leave, mid, x - self.LOOP_R, self.TOP + 20, self.LOOP_R + 1)
        self.setMinimumSize(int(x + 10), self.typical_height())
        self.setFixedHeight(self.typical_height())

    def typical_height(self):
        """The map's height, always the same (the boxes, the band of the return arrow, a little room under): the panel keeps
        it whatever the junctions, so the sequence view below does not jump as they come and go."""
        return int(self.TOP + self.LOOP_H + self.BOX_H + 16 + self.BOTTOM)

    def _at(self, pos):
        if not self.boxes:
            return -1
        return min(range(len(self.boxes)), key=lambda i: abs(self.boxes[i].center().x() - pos.x()))

    @staticmethod
    def _arrow(box, flipped):
        head = min(12.0, box.width() / 4)
        t, b, m = box.top(), box.bottom(), box.center().y()
        if flipped:
            pts = [(box.right(), t), (box.left() + head, t), (box.left(), m), (box.left() + head, b), (box.right(), b)]
        else:
            pts = [(box.left(), t), (box.right() - head, t), (box.right(), m), (box.right() - head, b), (box.left(), b)]
        return QPolygonF([QPointF(x, y) for x, y in pts])

    @staticmethod
    def _source_rect(box):
        return QRectF(box.right() - 24, box.top() + 1, 18, 15)

    # -- painting
    def paintEvent(self, event):
        p = QPainter(self)
        p.setRenderHint(QPainter.Antialiasing)
        dim = self.palette().color(QPalette.PlaceholderText)
        for i, (box, f) in enumerate(zip(self.boxes, self.slots)):
            self._draw_box(p, i, box, f)
            if i < len(self.card_rects):
                self._draw_pill(p, i)
            elif i < len(self.boxes) - 1:   # nothing to say yet: an arrow
                y = box.center().y()
                p.setPen(QPen(dim, 1.4))
                p.drawLine(QPointF(box.right() + 6, y), QPointF(box.right() + self.GAP - 6, y))
                p.drawLine(QPointF(box.right() + self.GAP - 12, y - 4), QPointF(box.right() + self.GAP - 6, y))
                p.drawLine(QPointF(box.right() + self.GAP - 12, y + 4), QPointF(box.right() + self.GAP - 6, y))
        if self.loop:
            self._draw_loop(p, dim)

    def _draw_loop(self, p, dim):
        """The arrow that closes a circle, in the colour of the closing junction's verdict (gray until there is one)."""
        leave, y, right, top, left = self.loop
        n, r, first = len(self.slots), self.LOOP_R, self.boxes[0].left()
        closing = self.cards[-1] if len(self.cards) == n else None
        color = QColor(LEVEL_COLORS.get(closing.level, LEVEL_COLORS["info"])) if closing else dim
        path = QPainterPath(QPointF(leave, y))
        path.lineTo(right - r, y)
        path.quadTo(right, y, right, y - r)
        path.lineTo(right, top + r)
        path.quadTo(right, top, right - r, top)
        path.lineTo(left + r, top)
        path.quadTo(left, top, left, top + r)
        path.lineTo(left, y - r)
        path.quadTo(left, y, left + r, y)
        path.lineTo(first - 8, y)
        p.setBrush(Qt.NoBrush)
        p.setPen(QPen(color, 1.8))
        p.drawPath(path)
        p.setBrush(color)
        p.setPen(Qt.NoPen)
        p.drawPolygon(QPolygonF([QPointF(first - 1, y), QPointF(first - 10, y - 5), QPointF(first - 10, y + 5)]))
        p.setFont(self.small)
        p.setPen(color)
        p.drawText(QRectF(left + 12, self.TOP, max(right - left - 24, 0), 14), Qt.AlignLeft | Qt.AlignVCenter,
                   f"junction {n} → 1 closes the circle" if n > 1 else "the end closes onto the start")

    def _draw_pill(self, p, j):
        card, rect = self.cards[j], self.card_rects[j]
        color = QColor(LEVEL_COLORS.get(card.level, LEVEL_COLORS["info"]))
        base = self.palette().color(QPalette.Base)   # the theme's background with a tenth of the verdict's colour in it
        p.setBrush(QColor(int(base.red() * 0.9 + color.red() * 0.1), int(base.green() * 0.9 + color.green() * 0.1),
                          int(base.blue() * 0.9 + color.blue() * 0.1)))
        p.setPen(QPen(color, 2.4 if card.level == "bad" else 1.5))
        p.drawRoundedRect(rect, 12, 12)
        main, second, level = self._pill_lines(card)
        line = QFontMetrics(self.small).height()
        inner = rect.adjusted(6, 2, -6, -2)
        p.setFont(self.small)
        p.setPen(self._faint())
        p.drawText(QRectF(inner.left(), inner.top(), inner.width(), line), Qt.AlignCenter, self.junction_name(j))
        p.setFont(self.bold)
        p.setPen(color)
        p.drawText(QRectF(inner.left(), inner.top() + line, inner.width(), line), Qt.AlignCenter, main)
        p.setFont(self.small)
        p.setPen(self.palette().color(QPalette.Text) if level == "ok" else QColor(LEVEL_COLORS[level]))
        p.drawText(QRectF(inner.left(), inner.top() + 2 * line + 1, inner.width(), line), Qt.AlignCenter, second)

    # The gray boxes (an empty fragment) take the theme's grays: fixed light grays glared in the dark.
    def _gray(self, current=False):
        return self.palette().color(QPalette.Button if current else QPalette.Midlight)

    def _faint(self):
        c = QColor(self.palette().color(QPalette.Text))
        c.setAlpha(170)
        return c

    def _draw_box(self, p, i, box, f):
        text = self.palette().color(QPalette.Text)
        if f is None:
            p.setBrush(self._gray(i == self.current))
            p.setPen(QPen(text if i == self.current else self.palette().color(QPalette.PlaceholderText), 2.5 if i == self.current else 1.2,
                          Qt.DashLine))
            p.drawRoundedRect(box, 6, 6)
            p.setPen(text)
            p.setFont(self.font())
            p.drawText(box.adjusted(4, 8, -4, -34), Qt.AlignCenter, self.box_name(i))
            p.setFont(self.small)
            p.setPen(self._faint())
            hint = self.hints[i] if i < len(self.hints) and self.hints[i] else self.EMPTY_HINT
            p.drawText(box.adjusted(4, 40, -4, -4), Qt.AlignCenter | Qt.TextWordWrap, hint)
            return
        color = QColor(FRAG_COLORS[i % len(FRAG_COLORS)])
        p.setBrush(color.lighter(135) if i == self.current else color)
        p.setPen(QPen(text if i == self.current else color.darker(150), 2.5 if i == self.current else 1.2,
                      Qt.DashLine if f.vector else Qt.SolidLine))
        if i == self.target:
            p.drawRect(box)
        else:
            p.drawPolygon(self._arrow(box, f.flipped))
        p.setPen(QColor("#1b1b1b"))
        flags = self.fchecks.get(i, [])
        level = "bad" if any(c[1] == "bad" for c in flags) else "warn" if any(c[1] == "warn" for c in flags) else None
        p.setFont(self.bold)
        p.drawText(box.adjusted(6, 2, -38 if level else -26, -(box.height() - 18)), Qt.AlignLeft | Qt.AlignVCenter,
                   p.fontMetrics().elidedText(self.box_name(i), Qt.ElideRight, int(box.width()) - (44 if level else 32)))
        p.setFont(self.small)
        p.drawText(box.adjusted(6, 17, -6, -(box.height() - 33)), Qt.AlignLeft | Qt.AlignVCenter,
                   p.fontMetrics().elidedText(f.name, Qt.ElideMiddle, int(box.width()) - 12))
        p.drawText(self._source_rect(box), Qt.AlignCenter, "▾")
        if level:
            p.setPen(QColor(LEVEL_COLORS[level]))
            p.drawText(QRectF(box.right() - 40, box.top() + 1, 16, 15), Qt.AlignCenter, MARKS[level][0])
            p.setPen(QColor("#1b1b1b"))
        self._draw_features(p, i)
        tails = f.tails[0] + f.tails[1]
        p.drawText(box.adjusted(6, box.height() - 18, -6, -2), Qt.AlignCenter,
                   f"{len(f.seq):,} bp" + (f" +{tails}" if tails else "") + ("  ◂" if f.flipped and i != self.target else "")
                   + ("  [vector]" if f.vector else ""))

    # -- mouse
    def mousePressEvent(self, event):
        for j, r in enumerate(self.card_rects):
            if r.contains(event.position()):
                self.junction_clicked.emit(j)
                return
        i = self._at(event.position())
        if i < 0 or not self.boxes[i].contains(event.position()):   # only a box answers a click, not the bar around it
            return
        f = self.slots[i]
        self.current, self.dragging = i, False
        self.picked.emit(i)
        if event.button() == Qt.RightButton:
            self.menu_asked.emit(i, event.globalPosition().toPoint())
            return
        if f is None or self._source_rect(self.boxes[i]).contains(event.position()):
            self.source_asked.emit(i, event.globalPosition().toPoint())
            return
        self.dragging = event.button() == Qt.LeftButton and self.target is None
        self.update()

    def mouseMoveEvent(self, event):
        over = any(b.contains(event.position()) for b in self.boxes) or any(r.contains(event.position()) for r in self.card_rects)
        self.setCursor(Qt.PointingHandCursor if over else Qt.ArrowCursor)   # boxes and junctions can be clicked
        for r, card in zip(self.card_rects, self.cards):
            if r.contains(event.position()):
                # The pill shows two short lines, so its tooltip is the rest in words: what joins, then every check.
                self.setToolTip(f"{card.title}\n\n{card.text}".strip())
                return
        i = self._at(event.position())
        if self.dragging and i >= 0 and i != self.current and self.slots[i] is not None:
            self.reordered.emit(self.current, i)
        elif not self.dragging and i >= 0 and self.boxes[i].contains(event.position()):
            f = self.slots[i]
            if f is None:
                self.setToolTip(f"{self.box_name(i)}: click to choose where its DNA comes from")
                return
            feature = self._feature_at(i, event.position())
            flags = "\n".join(f"{MARKS[lv][0]} {t}" for _, lv, t in self.fchecks.get(i, []))
            self.setToolTip((f"{feature}\n\n" if feature else "") + f"{f.name}\n{len(f.seq):,} bp, {plural(self.counts[i], 'feature')}"
                            + ("\nreverse-complemented" if f.flipped else "") + ("\nvector (kept whole, cut by the design)" if f.vector else "")
                            + (f"\n\n{flags}" if flags else ""))
        else:
            self.setToolTip(self.HELP)

    def mouseReleaseEvent(self, event):
        self.dragging = False

    def mouseDoubleClickEvent(self, event):
        i = self._at(event.position())
        if i >= 0 and i != self.target and self.slots[i] is not None and self.boxes[i].contains(event.position()):
            self.flip_asked.emit(i)   # the target box keeps a stretch as it lies: there is nothing to turn round


class ProductTile(QFrame):
    """The product, at the right end of the map, which scrolls (when there are too many fragments to fit) while this does not: a ring when the assembly is a circle, a bar when it is
    a line, built from the fragments' own colours and lengths, with a dot on each junction in the colour of its verdict (the one
    at the top of a ring closes the circle). A dashed gray outline until every junction fits; then a click shows the exact
    sequence below."""

    clicked = Signal()
    WIDTH, RING, BAND = 132, 60, 9
    MIN_SHARE = 0.05   # a very short fragment still gets this much of the ring (or bar), so that it can be seen

    def __init__(self):
        super().__init__()
        self.setFrameShape(QFrame.StyledPanel)   # the same frame as the map beside it
        self.parts, self.levels, self.circular, self.text, self.selected = [], [], False, None, False
        self.inset = 0   # room kept free at the bottom (the map keeps some for its scroll bar), so the ring lines up with the boxes
        self.small = QFont(self.font())
        self.small.setPointSizeF(max(7.0, self.small.pointSizeF() - 1.5))
        self.setFixedWidth(self.WIDTH)
        self.refresh(False)

    def refresh(self, circular, parts=(), levels=(), text=None):
        """`parts`: [(bases, colour)] of the fragments in product order; `levels`: the verdict of each junction (a circle's last one
        closes it); `text`: the size line ("4,323 bp circular") when the product can be previewed, else None."""
        self.circular, self.parts, self.levels, self.text = circular, list(parts), list(levels), text
        self.setCursor(Qt.PointingHandCursor if self.ready() else Qt.ArrowCursor)
        self.setToolTip("The exact sequence this assembly makes: click to see it below" if self.ready()
                        else "The product can be shown once every junction fits")
        self.update()

    def ready(self):
        return self.text is not None and bool(self.parts)

    def _ends(self):
        """Where each fragment ends, in turns of the whole (0..1), each given at least MIN_SHARE."""
        sizes = [max(b, 1) for b, _ in self.parts]
        shares = [max(s / sum(sizes), self.MIN_SHARE) for s in sizes]
        out, end = [], 0.0
        for s in shares:
            end += s / sum(shares)
            out.append(end)
        return out

    def mousePressEvent(self, event):
        if self.ready() and event.button() == Qt.LeftButton:
            self.clicked.emit()

    def paintEvent(self, event):
        super().paintEvent(event)   # the frame
        p = QPainter(self)
        p.setRenderHint(QPainter.Antialiasing)
        pal = self.palette()
        dim, text, base = pal.color(QPalette.PlaceholderText), pal.color(QPalette.Text), pal.color(QPalette.Base)
        ready, size, band, cx = self.ready(), self.RING, self.BAND, self.width() / 2
        line = QFontMetrics(self.small).height()
        group = size + 8 + 2 * line
        top = max(6.0, (self.height() - self.inset - group) / 2)
        ring = QRectF(cx - size / 2 + band / 2, top + band / 2, size - band, size - band)
        mid = QPointF(cx, top + size / 2)
        if self.selected:
            p.setPen(QPen(text, 2))
            p.setBrush(Qt.NoBrush)
            p.drawRoundedRect(QRectF(3, top - 5, self.width() - 6, group + 10), 8, 8)
        ends = self._ends() if ready else []
        if self.circular:
            if not ready:
                p.setPen(QPen(dim, 1.6, Qt.DashLine))
                p.setBrush(Qt.NoBrush)
                p.drawEllipse(ring)
            for k, end in enumerate(ends):
                start = ends[k - 1] if k else 0.0
                p.setPen(QPen(QColor(self.parts[k][1]), band, Qt.SolidLine, Qt.FlatCap))
                # Qt measures angles counter-clockwise from 3 o'clock, in sixteenths of a degree; the ring starts at 12 and runs clockwise.
                p.drawArc(ring, int((90 - (start * 360 + 1)) * 16), int(-((end - start) * 360 - 2) * 16))
            for k, end in enumerate(ends):
                if k < len(self.levels):
                    turn = math.radians(end * 360)
                    self._dot(p, QPointF(mid.x() + ring.width() / 2 * math.sin(turn), mid.y() - ring.height() / 2 * math.cos(turn)),
                              self.levels[k], base)
        else:
            width = self.width() - 36
            bar = QRectF(18, mid.y() - band / 2, width, band)
            if not ready:
                p.setPen(QPen(dim, 1.6, Qt.DashLine))
                p.setBrush(Qt.NoBrush)
                p.drawRoundedRect(bar, 4, 4)
            for k, end in enumerate(ends):
                start = ends[k - 1] if k else 0.0
                p.setPen(Qt.NoPen)
                p.setBrush(QColor(self.parts[k][1]))
                p.drawRect(QRectF(bar.left() + start * width + (1 if k else 0), bar.top(), (end - start) * width - (1 if k else 0), band))
            for k, end in enumerate(ends[:-1]):
                if k < len(self.levels):
                    self._dot(p, QPointF(bar.left() + end * width, bar.center().y()), self.levels[k], base)
        y = top + size + 8
        if ready:
            size_line, _, shape = self.text.rpartition(" ")
            p.setPen(text)
            p.setFont(self.font())
            p.drawText(QRectF(0, y, self.width(), line + 2), Qt.AlignHCenter | Qt.AlignTop, size_line)
            p.setFont(self.small)
            p.drawText(QRectF(0, y + line + 2, self.width(), line), Qt.AlignHCenter | Qt.AlignTop, shape)
        else:
            p.setPen(dim)
            p.setFont(self.small)
            p.drawText(QRectF(6, y - 2, self.width() - 12, 2 * line + 2), Qt.AlignHCenter | Qt.AlignTop | Qt.TextWordWrap,
                       "Product, when every junction fits")

    @staticmethod
    def _dot(p, at, level, base):
        p.setPen(QPen(base, 1.6))
        p.setBrush(QColor(LEVEL_COLORS.get(level, LEVEL_COLORS["info"])))
        p.drawEllipse(at, 4.6, 4.6)


# ---- the sequence view ----------------------------------------------------------------------------------


class FragmentEditor(Editor):
    """An Editor on a copy of a source file, behind the panel's sequence view. Besides the primer database it looks
    for the file's own primers and the ones designed for the fragment (`set_extra`), so they are drawn like any primer, tail included."""


class ReadOnlyView(SequenceView):
    """The sequence view of the program with its editing taken away: select, scroll, zoom and copy only."""

    def keyPressEvent(self, event):
        key = event.key()
        typing = event.text() and not event.modifiers() & (Qt.ControlModifier | Qt.AltModifier)
        if event.matches(QKeySequence.Cut) or event.matches(QKeySequence.Paste) or key in (Qt.Key_Backspace, Qt.Key_Delete) or typing:
            return
        super().keyPressEvent(event)

    def mousePressEvent(self, event):
        if event.button() != Qt.RightButton:   # its menus edit features and the sequence
            super().mousePressEvent(event)


# ---- details, on request ------------------------------------------------------------------------------------


class ReportDialog(QDialog):
    """Everything about the current design in text: every junction in detail, every check, every oligo."""

    def __init__(self, parent, d):
        super().__init__(parent)
        self.setWindowTitle("Assembly Report")
        self.resize(900, 700)
        junctions, report = QTextBrowser(), QTextBrowser()
        junctions.setHtml(junction_html(d))
        how = "".join(f"<li>{escape(j)}</li>" for j in d.junctions)
        report.setHtml(f"<b>Checks</b>{checks_html(d.checks)}<br><b>Junctions</b>{joints_html(d)}<br><b>How each junction is made</b><ul>{how}</ul>")
        table = QTableWidget(len(d.rows), 6)
        table.setHorizontalHeaderLabels(["Name", "Sequence 5′→3′ (tail in lowercase)", "Anneal Tm", "Length", "Score", "Checks"])
        table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        fit_columns(table, stretch=1, cap=480)   # an oligo's whole sequence, up to 480 px
        for r, row in enumerate(d.rows):
            checks = [c for c in oligo_checks(row, row_template(d, row)) if row[2] or c[0] in ("Hairpin", "Self-dimer")]
            t = row_tm(row)
            for c, v in enumerate([row[0], row[1], f"{t:.1f} °C" if t else "", f"{len(row[1])} nt",
                                   f"{score(checks):.1f}", MARKS[worst(checks)][0]]):
                item = QTableWidgetItem(v)
                if c in (2, 3, 4):
                    right_aligned(item)
                item.setToolTip(checks_html(checks))
                table.setItem(r, c, item)
        tabs = QTabWidget()
        for widget, title in ((junctions, "Junctions"), (report, "Checks"), (table, "Oligos")):
            tabs.addTab(widget, title)
        QVBoxLayout(self).addWidget(tabs)


JUNCTION_FLANK = 30   # bases of each fragment shown beside the ones the two share
NB = "&nbsp;"


def _tail_at(frag, d, i, five):
    """The stretch of `d.seqs[i]` that a primer's tail added at one end of fragment `i`, as (start, end), or None.
    `d.seqs[i]` can be a piece of the fragment rather than all of it (a Golden Gate insert is digested), so the tail is
    placed through `d.offsets[i]`, and a tail the digest cut away comes back empty."""
    length = frag.tails[0 if five else 1]
    if not length:
        return None
    whole, off, shown = frag.doc.length, d.offsets[i], len(d.seqs[i])
    lo, hi = (0, length) if five else (whole - length, whole)
    lo, hi = max(0, lo - off), min(shown, hi - off)
    return (lo, hi) if hi > lo else None


def _side(frags, d, j, left):
    """One side of junction `j`: the bases to show, where a primer's tail is in them, the primer that made that end, and how far
    each of its two strands reaches into the joint (a sticky end is staggered: one strand reaches across, the other stops short)."""
    jt, n = d.joints[j], len(d.names)
    i = (j if left else j + 1) % n
    seq, shared = d.seqs[i], len(jt.seq)
    # The joint's bases are stored once, at the end of one side or the start of the other: an overlap both sides share sits in
    # both, an overhang in one. `carries` says whether this side's own bases include them.
    carries = bool(shared) and (seq.endswith(jt.seq) if left else seq.startswith(jt.seq))
    edges = (jt.a if left else jt.b) or (None, None)
    hold = shared if carries else 0
    window = seq[max(0, len(seq) - hold - JUNCTION_FLANK):] if left else seq[:hold + JUNCTION_FLANK]
    tail, dropped = _tail_at(frags[i], d, i, five=not left), len(seq) - len(window)
    if tail is not None:   # the same stretch, counted from the start of the window
        lo, hi = (tail[0] - dropped, tail[1] - dropped) if left else tail
        lo, hi = max(0, lo), min(len(window), hi)
        tail = (lo, hi) if hi > lo else None
    # Columns of the joint this side's top and bottom strand cover, counted from the joint's left edge.
    clip = lambda k: min(max(k, 0), shared)
    reach = tuple(shared if e is None else clip(e - jt.pos if left else shared - (e - jt.pos)) for e in edges[:2])
    return SimpleNamespace(
        num=i, name=d.names[i], flipped=d.flipped[i], seq=window, tail=tail, carries=carries, reach=reach,
        cut=d.ends[i][1 if left else 0],   # what made this end, where an enzyme did
        first=dropped if left else 0, total=len(seq), more=len(window) < len(seq),
        colour=theme.hex("junction_left" if left else "junction_right"),
        primer=(frags[i].rev if left else frags[i].fwd), fwd=not left)


def _picture_bases(side, lo, hi, top):
    """Bases [lo, hi) of one strand of a side's window: its own in the fragment's colour, what a primer's tail added in orange."""
    seq = side.seq if top else complement(side.seq)
    out, run, colour = [], [], None
    for k in range(lo, hi):
        c = TAIL_COLOR if (side.tail and side.tail[0] <= k < side.tail[1]) else side.colour
        if c != colour and run:
            out.append(f'<span style="color:{colour}">{"".join(run)}</span>')
            run = []
        colour = c
        run.append(seq[k])
    if run:
        out.append(f'<span style="color:{colour}">{"".join(run)}</span>')
    return "".join(out)


def _picture_primer(side, columns):
    """The primer that made this end, as a line as wide as the window with its head at the 3' end, and its name.
    Real spaces pad it: the caller cuts the line at the band's edge, and an &nbsp; cannot be cut in half."""
    p = side.primer
    if not p:
        return None
    span = min(len(p[1]), columns)
    run = ("─" * (span - 1) + "▶") if side.fwd else ("◀" + "─" * (span - 1))
    name = f"{p[0]} · {len(p[1])} nt, {p[2]} annealing"
    return ((run + " " * (columns - span)) if side.fwd else (" " * (columns - span) + run)), name


def junction_picture(frags, d, j, width, box_name):
    """Junction `j` as a picture: the two fragments one under the other, both strands, each with the bases it brings to the joint
    (what a primer's tail added in orange, the rest in the fragment's colour), the primer that made that end drawn over them with
    its name beside it, and the joint itself shaded in one band across every line. `width(n)`: how wide n characters of the
    picture's font are in pixels, which is what the shading needs: it is a table column, and Qt sizes table columns in pixels
    only. `box_name(i)`: what the panel's map calls box i, so the inspector and the map never give a fragment two names."""
    jt = d.joints[j]
    a, b = _side(frags, d, j, True), _side(frags, d, j, False)
    shared = len(jt.seq)
    la = shared if a.carries else 0
    cut = len(a.seq) - la            # where the joint begins in the left fragment's window
    lead = 6 + cut                   # the columns before it: two spaces, "5'-", the ellipsis, then the bases
    sp = lambda n: NB * max(0, n)
    printable = lambda text: text.replace(" ", NB)
    dots = lambda more: "\u2026" if more else NB
    plain = lambda side, text: f'<span style="color:{side.colour}">{text}</span>' if text else ""

    def label(side):
        swatch = f'<span style="background-color:{side.colour}">{NB * 3}</span>'
        turn = "\u25c0 reverse-complemented" if side.flipped else "\u25b6 as given"
        end = "" if side.more else " \u25c2 the end of the fragment"
        made = f" · {escape(side.cut)}" if side.cut else ""
        return (f'<div class="lab">{swatch} <b>{escape(box_name(side.num))}</b> \u00b7 {escape(side.name)} \u00b7 '
                f'{side.first + 1:,}\u2025{side.first + len(side.seq):,} of {side.total:,} \u00b7 {turn}{made}{end}</div>')

    def joint_part(side, strand, top):
        """What one strand of one side shows inside the band: the bases it has there, where the band is its own, and nothing
        where the strand stops short. A side that does not store the joint's bases still carries them on the strand that reaches
        across, so they are written from the joint itself, in that fragment's colour."""
        n = side.reach[strand]
        if side is a:
            got = _picture_bases(a, cut, cut + n, top) if a.carries else plain(a, (jt.seq if top else complement(jt.seq))[:n])
            return got + sp(shared - n)
        got = (_picture_bases(b, shared - n, shared, top) if b.carries else
               plain(b, (jt.seq if top else complement(jt.seq))[shared - n:]))
        return sp(shared - n) + got

    rows = []
    for strand, top in ((0, True), (1, False)):
        mark, tip = ("5'-", "-3'") if top else ("3'-", "-5'")
        rows.append((sp(2) + mark + dots(a.more) + _picture_bases(a, 0, cut, top), joint_part(a, strand, top), tip))
    for one, before in ((a, True), (b, False)):   # between the fragments: each primer over the bases it made
        drawn = _picture_primer(one, len(one.seq))
        if drawn is None:   # no primer made this end (a region simply replaced): no line, and no empty row either
            continue
        run, name = drawn
        tag = lambda text: f'<span class="pname">{escape(text)}</span>'
        line = lambda text: f'<span class="pr">{printable(text)}</span>' if text else ""
        if before:   # a reverse primer: its 5' end is at the right of the band, and its name goes there
            rows.append((sp(6) + line(run[:cut]), line(run[cut:]) + sp(shared - la), NB + tag(name)))
        else:        # a forward primer: its 5' end is at the band's left edge, so its name stands to the left of it
            lb = shared if b.carries else 0
            if len(name) + 1 > lead:   # no room there: as much of its name as fits
                name = name[:max(1, lead - 2)] + "\u2026"
            rows.append((sp(lead - len(name) - 1) + tag(name) + NB,
                         sp(shared - lb) + line(run[:lb]), line(run[lb:])))
    for strand, top in ((0, True), (1, False)):
        mark, tip = ("5'-", "-3'") if top else ("3'-", "-5'")
        rows.append((sp(lead - 3) + mark, joint_part(b, strand, top),
                     _picture_bases(b, shared if b.carries else 0, len(b.seq), top) + dots(b.more) + tip))

    columns = lambda cell: len(unescape(re.sub(r"<[^>]+>", "", cell)))
    after = max(columns(post) for _, _, post in rows)
    # Qt gives a table all the width it has and spreads the slack over its columns, which would widen the shaded one past the
    # bases it covers: the table and all three columns carry exact pixels. Nothing shared, no band rather than a hairline of one.
    band = f' bgcolor="{theme.hex("junction_band")}"' if shared else ""
    body = "".join(f'<tr><td class="c" width="{width(lead)}">{pre}</td>'
                   f'<td class="c" width="{width(shared)}"{band}>{mid}</td>'
                   f'<td class="c" width="{width(after)}">{post}</td></tr>' for pre, mid, post in rows)
    under = (f'{shared:,} {"nt" if jt.kind == "overhang" else "bp"} {JOINED_BY.get(jt.kind, "homology")}' if shared else
             f'{JOINED_BY.get(jt.kind, "blunt end")}: the two ends are flush, with nothing to share' if jt.kind != "none" else
             '<span class="bad">\u2717 the two ends do not fit</span>')
    return (label(a)
            + f'<table cellspacing="0" cellpadding="0" border="0" '
              f'width="{width(lead) + width(shared) + width(after)}">{body}</table>'
            + f'<div class="under">{sp(lead)}{under}</div>' + label(b))


class JunctionDialog(QDialog):
    """The junction inspector: the two fragments that meet at one junction, one under the other, both strands, each carrying the
    bases it brings to the joint as PCR leaves them. A fragment's own bases are in its colour (the left one, the right one), what
    a primer's tail added is orange, and the bases the two share are shaded in one band across every line, the primer that made
    each end drawn over them. A sentence says how much of the joint a primer adds and how much the two fragments already shared;
    the checks of the junction are listed underneath. A junction whose ends do not fit is the same picture with no band."""

    def __init__(self, parent, slots, d, j, box_name=None):
        super().__init__(parent)
        self.box_name = box_name or (lambda i: f"Fragment {i + 1}")
        n, jt = len(d.names), d.joints[j]
        a, b = j % n, (j + 1) % n
        self.setWindowTitle(f"{AssemblyMap.junction_name(j)}: {jt.left} → {jt.right}")
        level = d.jlevels[j] if j < len(d.jlevels) else "ok"
        colour = LEVEL_COLORS.get(level, LEVEL_COLORS["info"])
        if jt.kind == "none":
            what = "✗ the two ends do not fit"
        else:
            what = f"{MARKS.get(level, ('', ''))[0]} {joint_line(jt)}"
        head = QLabel(f"<b>{AssemblyMap.junction_name(j)}</b> &nbsp;{self.box_name(a)} → {self.box_name(b)} &nbsp;<span style='color:{colour};font-weight:600'>{escape(what)}</span>")
        orient = lambda i: f"{self.box_name(i)} = {escape(d.names[i])} {'◀ reverse-complemented' if d.flipped[i] else '▶ as given'}"
        summary = QLabel(f"<span style='color:gray'>{orient(a)} &nbsp;·&nbsp; {orient(b)}</span><br>{escape(junction_summary(d, j, self.box_name))}", wordWrap=True)
        box = QVBoxLayout(self)
        swatch = lambda colour: f"<span style='background-color:{colour}'>&nbsp;&nbsp;&nbsp;&nbsp;</span>"
        legend = QLabel(f"{swatch(theme.hex('junction_left'))} {self.box_name(a)} &nbsp;{swatch(theme.hex('junction_right'))} {self.box_name(b)}"
                        f" &nbsp;&nbsp;{swatch(TAIL_COLOR)} added by a primer's tail"
                        f" &nbsp;{swatch(theme.hex('junction_band'))} the bases the two share"
                        f" &nbsp;<span style='color:{theme.hex('primer')}'><b>━▸</b></span> the primer that made that end"
                        f" &nbsp;·&nbsp; both strands, 5′ → 3′ on top; … means the fragment goes on")
        labels = [head, summary, legend]
        body = QTextBrowser()
        body.setLineWrapMode(QTextBrowser.NoWrap)   # a picture of bases is never broken across lines: it scrolls
        body.setHtml(self._picture(slots, d, j))
        body.document().setTextWidth(-1)   # measure the picture itself, not the width the widget happens to have
        picture = body.document().size()
        body.setMaximumHeight(math.ceil(picture.height()) + 2 * body.frameWidth() + 8)   # the checks get the rest
        for label in labels:
            label.setTextFormat(Qt.RichText)
            label.setWordWrap(True)
            label.setTextInteractionFlags(Qt.TextSelectableByMouse)
            box.addWidget(label)
        box.addWidget(body)
        box.addWidget(QLabel("<b>Checks</b>"))
        checks = QTextBrowser()
        checks.setHtml(checks_html(d.jchecks.get(j, [])))
        checks.document().setTextWidth(-1)
        box.addWidget(checks, 1)
        edge = 2 * body.frameWidth() + 2 * box.contentsMargins().left()
        wide = math.ceil(picture.width()) + edge + 24
        tall = picture.height() + checks.document().size().height() + edge + 170   # the three labels and the "Checks" line
        self.resize(min(max(wide, 820), 1600), min(max(math.ceil(tall), 420), 820))

    def _picture(self, slots, d, j):
        """The picture of the junction, in the dialog's own fixed-width font: it is measured here, because the band behind
        the shared bases is a table column and Qt sizes those in pixels, not in characters."""
        font = mono_font(round(self.font().pointSizeF()))
        metrics = QFontMetricsF(font)
        width = lambda n: math.ceil(metrics.horizontalAdvance("A" * n)) if n else 0
        return (f"<style>"
                f" td.c, div.under {{ font-family: '{font.family()}'; font-size: {font.pointSizeF()}pt;"
                f"   line-height: 120%; white-space: pre; }}"
                f" div.lab {{ color: {theme.hex('status_info')}; margin: 3px 0; }}"
                f" .pr {{ color: {theme.hex('primer')}; }}"
                f" .pname {{ color: {theme.hex('status_info')}; }}"
                f" .bad {{ color: {theme.hex('status_bad')}; }}"
                f"</style>{junction_picture(slots, d, j, width, self.box_name)}")


# ---- the panel ---------------------------------------------------------------------------------------------


METHOD_WIP = [None, "golden_gate", None, None]   # per method of the list: its feature in wip.FEATURES, if unfinished


class AssemblyPanel(QWidget):
    """See the module docstring. `win`: the main window (for the open files and for opening the product)."""

    METHODS = ["Gibson / HiFi", "Golden Gate", "Restriction / ligation", "KLD"]
    KLD = True       # the last entry of METHODS is KLD (its own page); in the Recombineering panel it is Recombineering
    WIP = METHOD_WIP

    def __init__(self, win):
        super().__init__()
        self.win = win
        self.slots = [None] * 3          # Frag or None, in assembly order
        self.sources = [None] * 3        # per slot: SimpleNamespace(doc, label, path, editor, view, file_primers) or None
        self.design, self.error, self.dialogs = None, "", []
        self.product_view, self.product_shown = None, False   # the preview of the product, in the sequence stack
        self.method = QComboBox()
        self.method.addItems(self.METHODS)
        # The unfinished methods carry the "WIP" tag: in the list, and beside the box while one is chosen (wip.FEATURES).
        self.method.setItemDelegate(wip.Delegate(lambda index: self.WIP[index.row()], self.method))
        self.method_wip = wip.Badge(None)
        if any(wip.is_wip(k) for k in self.WIP if k):   # its room kept when hidden: the options on its right stay put
            keep = self.method_wip.sizePolicy()
            keep.setRetainSizeWhenHidden(True)
            self.method_wip.setSizePolicy(keep)
        method_box = QWidget()
        method_row = QHBoxLayout(method_box)
        method_row.setContentsMargins(0, 0, 0, 0)
        method_row.setSpacing(wip.GAP)
        method_row.addWidget(self.method)
        method_row.addWidget(self.method_wip)
        self.method.currentIndexChanged.connect(lambda m: self.method_wip.set_key(self.WIP[m]))
        self.count = QSpinBox(minimum=1, maximum=MAX_FRAGMENTS, value=3)
        self.enzyme = QComboBox()
        self.enzyme.addItems(list(GG_ENZYMES))
        self.circular = QCheckBox("Circular product (plasmid)", checked=True)
        self.min_ov = QSpinBox(minimum=GIBSON_LIMITS["min_overlap"][0], maximum=GIBSON_LIMITS["min_overlap"][1], value=GIBSON_DEFAULTS["min_overlap"], suffix=" bp")
        self.max_ov = QSpinBox(minimum=GIBSON_LIMITS["max_overlap"][0], maximum=GIBSON_LIMITS["max_overlap"][1], value=GIBSON_DEFAULTS["max_overlap"], suffix=" bp")
        self.ov_tm = QDoubleSpinBox(minimum=GIBSON_LIMITS["overlap_tm"][0], maximum=GIBSON_LIMITS["overlap_tm"][1], value=GIBSON_DEFAULTS["overlap_tm"], suffix=" °C")
        self.anneal_tm = QDoubleSpinBox(minimum=R.LIMITS["annealing_tm"][0], maximum=R.LIMITS["annealing_tm"][1], value=R.DEFAULT_TM, suffix=" °C")
        self.homology = [QSpinBox(minimum=R.LIMITS["homology"][0], maximum=R.LIMITS["homology"][1], value=R.HOMOLOGY, suffix=" bp", minimumWidth=110) for _ in range(2)]   # recombineering: left, right
        self.report_button = QPushButton("Full Report…", clicked=self.show_report, toolTip="Every junction, check and oligo in detail")
        self.options = []   # (label, widget, methods it belongs to) shown only for those methods
        grid = QGridLayout()
        grid.setHorizontalSpacing(8)
        # (label, widget, methods, column): the options of different methods share columns, only one of them is shown at a time
        for label, w, only, col in (("Method", method_box, None, 0), ("Fragments", self.count, None, 1), ("Enzyme", self.enzyme, (1,), 2),
                                    ("Overlap", self.min_ov, (0,), 3), ("to", self.max_ov, (0,), 4), ("Overlap Tm ≥", self.ov_tm, (0,), 5),
                                    ("Annealing Tm", self.anneal_tm, (0, 1, 3), 6),
                                    ("Left homology", self.homology[0], (3,), 3), ("Right homology", self.homology[1], (3,), 4)):
            lab = QLabel(label)
            grid.addWidget(lab, 0, col)
            grid.addWidget(w, 1, col)
            for x in (lab, w):   # a hidden option keeps its room: "Annealing Tm" and "Circular" stay put when the method changes
                keep = x.sizePolicy()
                keep.setRetainSizeWhenHidden(True)
                x.setSizePolicy(keep)
            self.options.append((lab, w, only))
        grid.addWidget(self.circular, 1, 7)
        grid.setColumnStretch(8, 1)
        self.strip = AssemblyMap()
        self.strip.picked.connect(self._pick)
        self.strip.source_asked.connect(self._ask_source)
        self.strip.menu_asked.connect(self._context_menu)
        self.strip.reordered.connect(self._move_to)
        self.strip.flip_asked.connect(self._flip_at)
        self.strip.junction_clicked.connect(self._show_junction)
        self.map_area = QScrollArea()
        self.map_area.setWidget(self.strip)
        self.map_area.setWidgetResizable(True)   # the map fills the whole width; a scroll bar only when the fragments do not fit
        self.map_area.setToolTip(AssemblyMap.HELP)
        # One height whatever the junctions, so the splitter below never jumps; the map keeps room for its scroll bar.
        room = self.map_area.horizontalScrollBar().sizeHint().height() + 6
        self.map_area.setFixedHeight(self.strip.typical_height() + room)
        # The product stays in view while the fragments scroll: the end of the line is always on screen.
        self.product_tile = ProductTile()
        self.product_tile.setFixedHeight(self.strip.typical_height() + room)
        self.product_tile.inset = room
        self.product_tile.clicked.connect(self._show_product)
        # "Perform Assembly" (the run) at the right end of the settings row; the verdict and the other actions in a bar under the map.
        self.buttons = {}
        for key, text, tip, fn in (
                ("homology", "Design Primers", "Design new primers that carry what the method needs at each junction "
                 "(an overlap tail for Gibson, a site + spacer + overhang for Golden Gate)", self.add_homology),
                ("save", "Save Fragments…", "Write each fragment as it is after PCR to its own GenBank file", self.save_fragments),
                ("primers", "Save Primers to Database", "Keep the primers of this design in the primer database", self.save_primers),
                ("perform", "Perform Assembly", "Make the exact sequence the assembly would give (needs every junction to check out)",
                 self.perform)):
            self.buttons[key] = QPushButton(text, clicked=fn, toolTip=tip)
        grid.addWidget(button_style.primary(self.buttons["perform"]), 1, 9)
        self.status = QLabel(wordWrap=True)
        self.notes = QLabel(wordWrap=True, textFormat=Qt.RichText, visible=False)   # hidden while empty: no band under the bar
        upper = QWidget()
        box = QVBoxLayout(upper)
        box.setContentsMargins(6, 4, 6, 0)
        box.addLayout(grid)
        row = QHBoxLayout()
        row.setSpacing(4)
        row.addWidget(self.map_area, 1, Qt.AlignTop)
        row.addWidget(self.product_tile, 0, Qt.AlignTop)
        box.addLayout(row)
        box.addLayout(button_style.action_bar(self.status, self.report_button, *(self.buttons[k] for k in ("homology", "save", "primers"))))
        box.addWidget(self.notes)
        box.addStretch(1)
        # the sequence view: one per source, the selected fragment's on top; its controls are a column on its right
        self.seqstack = QStackedWidget()
        self.nothing = QLabel("Choose a source for the selected fragment.", alignment=Qt.AlignCenter)
        self.seqstack.addWidget(self.nothing)
        self.which = QLabel()
        self.by_region = QRadioButton("Selected stretch", checked=True)
        self.by_primers = QRadioButton("PCR with two primers")
        self.forward, self.reverse = QComboBox(minimumContentsLength=14), QComboBox(minimumContentsLength=14)
        self.use = QPushButton("Use as Fragment", clicked=self.use_selection)
        self.chosen = QLabel(wordWrap=True, styleSheet="color: gray")
        # Restriction / ligation: the site at each end of this fragment (the same one twice is allowed), and the fragments the source gives
        # when cut with them. A click on one uses it; a PCR product (the primers' tails carry the sites) is cut at the same two sites.
        self.site_a, self.site_b = QComboBox(), QComboBox()
        for box, name, tip in ((self.site_a, "EcoRI", "left"), (self.site_b, "BamHI", "right")):
            box.addItems(list(RESTRICTION))
            box.setCurrentText(name)
            box.setToolTip(f"The enzyme that cuts the {tip} end of this fragment. A site a PCR adds (in a primer's tail) is cut too.")
            box.activated.connect(self._sites_changed)
        self.candidates = QListWidget(maximumHeight=170, wordWrap=True)
        self.candidates.itemClicked.connect(self._use_candidate)
        self.site_widgets = [QLabel("Left end site"), self.site_a, QLabel("Right end site"), self.site_b,
                             QLabel("Fragments cut by these sites (click one to use it)"), self.candidates]
        controls = QWidget()
        controls.setFixedWidth(250)
        side = QVBoxLayout(controls)
        side.setContentsMargins(4, 0, 0, 0)
        # Choosing a stretch by PCR: not for a box that only marks a region (the genome of an edit), where they are all hidden.
        self.primer_widgets = [self.by_region, self.by_primers, QLabel("Forward primer"), self.forward, QLabel("Reverse primer"), self.reverse]
        for w in (*self.site_widgets, *self.primer_widgets):
            side.addWidget(w)
        side.addSpacing(8)
        side.addWidget(self.chosen)
        side.addStretch()
        side.addLayout(button_style.action_bar(final=self.use))   # the final action of this column: its bottom right
        lower = QWidget()
        lbox = QVBoxLayout(lower)
        lbox.setContentsMargins(6, 0, 6, 4)
        lbox.addWidget(self.which)
        middle = QHBoxLayout()
        left = QVBoxLayout()
        left.addWidget(self.seqstack, 1)
        middle.addLayout(left, 1)
        middle.addWidget(controls)
        lbox.addLayout(middle, 1)
        split = QSplitter(Qt.Vertical)
        split.setChildrenCollapsible(False)
        split.addWidget(upper)
        split.addWidget(lower)
        split.setStretchFactor(1, 1)   # the room goes to the sequence view, not to empty space under the action bar
        split.setSizes([upper.sizeHint().height(), 600])
        outer = QVBoxLayout(self)
        outer.setContentsMargins(0, 0, 0, 0)
        self.pages = QStackedWidget()   # the fragments (every method but KLD), or the KLD page
        self.pages.addWidget(split)
        self.kld_page = KldPage(self) if self.KLD else QWidget()
        self.pages.addWidget(self.kld_page)
        outer.addWidget(self.pages)
        self.method.currentIndexChanged.connect(self._method_changed)
        self.count.valueChanged.connect(self._count_changed)
        self.enzyme.currentIndexChanged.connect(self.analyse)
        self.circular.toggled.connect(self.analyse)
        # The shortest overlap never exceeds the longest: moving one pushes the other along.
        self.min_ov.valueChanged.connect(lambda v: self.max_ov.setValue(max(v, self.max_ov.value())))
        self.max_ov.valueChanged.connect(lambda v: self.min_ov.setValue(min(v, self.min_ov.value())))
        for w in (self.min_ov, self.max_ov, self.ov_tm, self.anneal_tm, *self.homology):
            w.valueChanged.connect(self.analyse)
        self._method_changed()

    @property
    def view(self):
        """The sequence view on show (None when no source is chosen)."""
        w = self.seqstack.currentWidget()
        return w if isinstance(w, ReadOnlyView) else None

    # -- state helpers
    @property
    def current(self):
        return self.strip.current

    def is_circular(self):
        return self.recombining() or self.circular.isChecked()   # recombineering edits a circular genome

    def _target_box(self, i):
        """Box `i` is the target of a recombineering edit: the genome (or big plasmid) a region is cut out of."""
        return i == self.strip.target

    def recombining(self):
        return not self.KLD and self.method.currentIndex() == 3

    def kld_mode(self):
        return self.KLD and self.method.currentIndex() == 3

    def _method_changed(self):
        m = self.method.currentIndex()
        self.pages.setCurrentIndex(1 if self.kld_mode() else 0)
        if self.kld_mode():   # its own page: the fragments below do not apply
            return
        rec = self.recombining()
        if rec and len(self.slots) != 2:
            self.count.setValue(2)      # the cassette and the target
        self.strip.titles = ["Cassette", "Target"] if rec else None
        self.strip.target = 1 if rec else None   # the target keeps a stretch: no direction, and its place is fixed
        for lab, w, only in self.options:
            lab.setVisible(only is None or m in only)
            w.setVisible(only is None or m in only)
        self.buttons["perform"].setText("Perform Edition" if rec else "Perform Assembly")
        for lab, w, _ in self.options[:2]:   # recombineering has one method and two boxes, always: nothing to choose
            lab.setVisible(not rec)
            w.setVisible(not rec)
        self.circular.setVisible(not rec)   # recombineering always edits a circular genome: nothing to choose
        self.buttons["save"].setText("Save Cassette…" if rec else "Save Fragments…")
        self.buttons["save"].setToolTip("Write the cassette with its primer tails to a GenBank file" if rec else
                                        "Write each fragment as it is after PCR to its own GenBank file")
        for w in self.site_widgets:
            w.setVisible(m == 2)
        self.buttons["homology"].setToolTip(
            "Design new primers that carry what the method needs at each junction (an overlap tail for Gibson, a site + "
            "spacer + overhang for Golden Gate)" if m < 2 else
            "Restriction / ligation uses the sites the fragments already have: there is nothing to design" if m == 2 else
            "Give the cassette primers whose 5' tails are the target's homologies on each side of the region to replace")
        self.analyse()

    def _count_changed(self, n):
        chosen = [i + 1 for i, src in enumerate(self.sources[n:], n) if src is not None]
        if chosen and QMessageBox.question(   # No by default: the sources chosen would be lost
                self, "Fewer Fragments", f"{'Fragment' if len(chosen) == 1 else 'Fragments'} {', '.join(map(str, chosen))} "
                f"{'has' if len(chosen) == 1 else 'have'} a source chosen. Drop {'it' if len(chosen) == 1 else 'them'}?",
                QMessageBox.Yes | QMessageBox.No, QMessageBox.No) != QMessageBox.Yes:
            self.count.blockSignals(True)
            self.count.setValue(len(self.slots))
            self.count.blockSignals(False)
            return
        for src in self.sources[n:]:
            self._drop_source(src)
        self.slots = (self.slots + [None] * n)[:n]
        self.sources = (self.sources + [None] * n)[:n]
        self.strip.current = min(max(self.strip.current, 0), n - 1)
        self.analyse()

    def _free_name(self, name, skip=None):
        names = {f.name for i, f in enumerate(self.slots) if f and i != skip}
        return name if name not in names else next(f"{name} ({k})" for k in range(2, 999) if f"{name} ({k})" not in names)

    # -- choosing a source
    def _source_entries(self, menu, i):
        """Where fragment i's DNA can come from: open files, recent files, or a file to browse to."""
        opened = menu.addMenu("Currently Open Files")
        docs = self.win.open_documents()
        for label, doc in docs:
            opened.addAction(label, lambda label=label, doc=doc: self._set_source(i, snapshot(doc), label, None))
        opened.setEnabled(bool(docs))
        recent = menu.addMenu("Recently Opened Files")
        paths = recent_files()
        for path in paths:
            recent.addAction(shown_name(path), lambda path=path: reachable(self, path) and self._open_path(i, path)).setToolTip(path)
        recent.setEnabled(bool(paths))
        menu.addAction("Browse…", lambda: self._browse(i))

    def _ask_source(self, i, pos):
        """A click on a gray box (or the arrow of a filled one): choose where its DNA comes from."""
        menu = QMenu(self)
        self._source_entries(menu, i)
        menu.exec(pos)

    def _context_menu(self, i, pos):
        """Right-click: show the menu of fragment i."""
        self._build_context_menu(i).exec(pos)

    def _build_context_menu(self, i):
        """Everything that can be done to fragment i."""
        menu = QMenu(self)
        self._source_entries(menu.addMenu("Source"), i)
        f = self.slots[i]
        if f is not None:
            menu.addSeparator()
            if self.strip.target is None:   # the cassette goes in, the target receives it: swapping them would swap their meaning
                menu.addAction("Move Left", lambda: self._move_to(i, i - 1)).setEnabled(i > 0)
                menu.addAction("Move Right", lambda: self._move_to(i, i + 1)).setEnabled(i < len(self.slots) - 1)
            if not self._target_box(i):
                menu.addAction("Reverse Complement", lambda: self._flip_at(i))
            if self.method.currentIndex() in (1, 2):
                vector = menu.addAction("Destination Vector (Cut at Its Two Sites)" if self.method.currentIndex() == 1
                                        else "Vector (Cut at Its One or Two Sites)")
                vector.setCheckable(True)
                vector.setChecked(f.vector)
                vector.triggered.connect(lambda _checked=False: self._toggle_vector_at(i))
            menu.addSeparator()
            menu.addAction("Clear This Fragment", lambda: self._clear_at(i))
        return menu

    def _browse(self, i):
        path, _ = QFileDialog.getOpenFileName(self, f"Source of {self.strip.box_name(i).lower()}", "", OPEN_FILTER)
        if path:
            self._open_path(i, path)

    def _open_path(self, i, path):
        doc = read_document(self, path)
        if doc is not None:
            add_recent(path)
            self._set_source(i, snapshot(doc), Path(path).name, path)

    def _drop_source(self, src):
        """Forget a source: its view goes (its editor, linked weakly to the primer database, goes with it)."""
        if src is not None:
            self.seqstack.removeWidget(src.view)
            src.view.deleteLater()

    def _set_source(self, i, doc, label, path):
        """The DNA of fragment i comes from `doc`: show it below. A small file is used whole at once."""
        self._drop_source(self.sources[i])
        editor = FragmentEditor(doc, path or label)
        view = ReadOnlyView(editor)
        file_primers = stored_primers(doc, with_list=False)   # the primers stored in the file are looked for too, like any primer of the database
        editor.set_extra(file_primers)
        self.sources[i] = SimpleNamespace(doc=doc, label=label, path=path, editor=editor, view=view, file_primers=file_primers)
        self.seqstack.addWidget(view)
        # Bound methods, found again by the sender: a lambda holding `src` would keep the editor and the panel alive for ever.
        editor.selection_changed.connect(self._on_selection_changed)
        editor.primers_changed.connect(self._on_primers_changed)
        self.strip.current = i
        self._show_source(i)
        if self._target_box(i):
            self.slots[i] = None
            self.analyse()
            self.chosen.setText(f"{label} is the target: select the region to replace (nothing selected inserts at the cursor), then press Use.")
        elif doc.length <= WHOLE_FILE_MAX:
            self._use(i, 0, doc.length)
            self.chosen.setText(f"{self.strip.box_name(i)} uses the whole file ({doc.length:,} bp). Select a stretch, or click two "
                                "primers, below and press Use to change that.")
        else:
            self.slots[i] = None
            self.analyse()
            self.chosen.setText(f"{label} is {doc.length:,} bp: select the stretch to use, then press Use.")

    # -- the sequence view
    def _pick(self, i):
        self.strip.current = i
        self._show_source(i)

    def _source_of(self, editor):
        return next((s for s in self.sources if s is not None and s.editor is editor), None)

    def _on_selection_changed(self):
        src = self._source_of(self.sender())
        if src is not None:
            self._selection_changed(src)

    def _on_primers_changed(self):
        src = self._source_of(self.sender())
        if src is not None:
            self._fill_primer_lists(src)

    def _exact_sites(self, src, strand):
        return [s for s in src.editor.primer_sites if s.strand == strand and not s.mismatches]

    def _fill_primer_lists(self, src):
        """The forward and reverse lists: every primer that binds this sequence exactly."""
        if self.sources[self.current if self.current >= 0 else 0] is not src:
            return
        for box, strand in ((self.forward, 1), (self.reverse, -1)):
            keep = box.currentData().key if box.currentData() is not None else None
            box.clear()
            for s in self._exact_sites(src, strand):
                box.addItem(f"{s.label}  {s.start + 1:,}–{s.end:,}", s)
                if s.key == keep:
                    box.setCurrentIndex(box.count() - 1)
        self.by_primers.setEnabled(bool(self.forward.count() and self.reverse.count()))

    def _drop_product(self):
        if self.product_view is not None:
            self.seqstack.removeWidget(self.product_view)
            self.product_view.deleteLater()
        self.product_view, self.product_shown, self.product_tile.selected = None, False, False
        self.product_tile.update()

    def _product_ready(self):
        """The preview needs a design whose every junction fits (the product is then well defined, checks aside)."""
        d = self.design
        return d is not None and all(j.kind != "none" for j in d.joints)

    def _show_product(self):
        """The exact product below, like a fragment: each fragment a coloured bar, each homology / overhang amber."""
        if not self._product_ready():
            return
        self._drop_product()
        doc = self._edited(True) if self.recombining() else simulate(self.slots, self.design, preview=True, tails=False)   # (the tails are for the junction inspector)
        self.product_view = ReadOnlyView(Editor(doc, "Assembly product"))
        self.seqstack.addWidget(self.product_view)
        self.seqstack.setCurrentWidget(self.product_view)
        self.product_shown, self.product_tile.selected = True, True
        self.product_tile.update()
        self.which.setText(f"<b>Product</b> · {doc.length:,} bp {'circular' if doc.circular else 'linear'} · {len(self.slots)} fragments")
        for w in (self.by_region, self.by_primers, self.forward, self.reverse):
            w.setEnabled(False)   # they are about choosing a fragment; _show_source turns them back on
        self.buttons_update()   # (Use as Fragment too, with the reason)
        self.chosen.setText("Each fragment is a coloured bar named after it; the homologies (Gibson), or overhangs (Golden Gate) "
                            "that join them are slate. The primers that made the fragments are drawn as primers: hover or "
                            "click one to see where it is. Click a junction on the map to see what its primers added.")

    def _show_source(self, i):
        target = self._target_box(i)
        if self.product_shown:
            self._drop_product()
            for w in (self.by_region, self.forward, self.reverse):
                w.setEnabled(True)
        src = self.sources[i] if 0 <= i < len(self.sources) else None
        f = self.slots[i] if 0 <= i < len(self.slots) else None
        self.which.setText(f"<b>{self.strip.box_name(i)}</b>" + (f" · {src.label} · {src.doc.length:,} bp" if src else " · choose a source"))
        if f is not None and f.enzymes:
            for box, name in zip((self.site_a, self.site_b), f.enzymes):
                box.setCurrentText(name)
        self._refresh_candidates()
        self.use.setText("Use as Region to Replace" if target else f"Use as {self.strip.box_name(i)}")
        for w in self.primer_widgets:   # the region is only marked on the target: it is never amplified
            w.setVisible(not target)
        if target:
            self.by_region.setChecked(True)
        if src is None:
            self.seqstack.setCurrentWidget(self.nothing)
            self.forward.clear()
            self.reverse.clear()
            self.by_primers.setEnabled(False)
            self.chosen.setText("")
        else:
            self.seqstack.setCurrentWidget(src.view)
            self._refresh_primers()
            self._fill_primer_lists(src)
            if f is not None:
                ed = src.editor
                start, end = region_of(f.start, f.end, f.src.length) if target else (f.start, f.end)   # the region it loses
                ed.select(start, end)
                ed.reveal.emit(start)
                for box, p in ((self.forward, f.fwd), (self.reverse, f.rev)):
                    for k in range(box.count()):
                        if p and box.itemData(k).label == p[0]:
                            box.setCurrentIndex(k)
        self.buttons_update()

    def _refresh_primers(self):
        """The primers of the selected fragment are drawn by the view (arrow, tail beside it; teal and "temporary" until they are in
        the database, details on hover)."""
        i = self.current
        f = self.slots[i] if 0 <= i < len(self.slots) else None
        src = self.sources[i] if 0 <= i < len(self.sources) else None
        if src is not None:
            known = {r["name"]: r["sequence"].upper() for r in db().rows}
            designed = [(p[0], p[1]) for p in ((f.fwd, f.rev) if f else ()) if p]
            src.editor.set_extra(src.file_primers, [p for p in designed if known.get(p[0]) != p[1].upper()])

    def _selection_changed(self, src):
        """Something was selected in a source's view: a stretch, or primers (click one, or shift-click a second one on the
        other strand to select what they amplify, as in the editor)."""
        if self.sources[self.current if self.current >= 0 else 0] is not src:
            return
        ed, n = src.editor, src.doc.length
        target = self._target_box(self.current)   # a primer click on the target stays a region: it is never amplified
        site = None if target else ed.site_by_key.get(ed.current_primer)
        pair = None
        if not target and ed.end > ed.start:
            fw = next((s for s in self._exact_sites(src, 1) if s.start == ed.start % n), None)
            rv = next((s for s in self._exact_sites(src, -1) if s.end == ed.end or s.end == ed.end - n * (ed.end > n)), None)
            pair = (fw, rv) if fw and rv else None
        if pair:
            for box, s in ((self.forward, pair[0]), (self.reverse, pair[1])):
                for k in range(box.count()):
                    if box.itemData(k).key == s.key:
                        box.setCurrentIndex(k)
            self.by_primers.setChecked(True)
            self.chosen.setText(f"Primers {pair[0].label} + {pair[1].label} selected: press Use to make the PCR product.")
        elif site is not None and not site.mismatches:
            box = self.forward if site.strand > 0 else self.reverse
            for k in range(box.count()):
                if box.itemData(k).key == site.key:
                    box.setCurrentIndex(k)
            self.chosen.setText(f"Primer {site.label} selected: shift-click one on the other strand for the PCR product.")
        else:
            self.by_region.setChecked(True)
            self.chosen.setText(f"Selected {ed.start + 1:,}–{ed.end:,} ({ed.end - ed.start:,} bp)" if ed.end > ed.start else
                                "Nothing selected: drag over the bases, or click a feature.")

    def use_selection(self):
        i = self.current
        src = self.sources[i] if 0 <= i < len(self.sources) else None
        if src is None:
            return
        L = src.doc.length
        if self.by_primers.isChecked():
            fw, rv = self.forward.currentData(), self.reverse.currentData()
            if fw is None or rv is None:
                self.chosen.setText("Pick a forward and a reverse primer.")
                return
            end = rv.end if rv.end > fw.start else rv.end + L if src.doc.circular else None
            if end is None:
                self.chosen.setText("The reverse primer lies before the forward primer on this linear sequence.")
                return
            self._use(i, fw.start, end, (fw.label, fw.sequence, fw.end - fw.start), (rv.label, rv.sequence, rv.end - rv.start))
        else:
            a, b = src.editor.start, src.editor.end
            if self._target_box(i):   # the target slot holds what is kept: from the region's end round to its start
                if not src.doc.circular:
                    self.chosen.setText("Recombineering needs a circular target.")
                    return
                if b - a >= L:   # nothing would be left to recombine into, and no homology to do it with
                    self.chosen.setText("You cannot replace the whole target: leave at least the two homology arms.")
                    return
                self._use(i, b, a + L)
                return
            if b <= a:
                self.chosen.setText("Select a stretch first (drag over the bases, or click a feature).")
                return
            self._use(i, a, b)

    def _use(self, i, start, end, fwd=None, rev=None, vector=None):
        src, old = self.sources[i], self.slots[i]
        stem = Path(src.label).stem
        if self._target_box(i):   # it holds what is kept; what the user chose is the region that goes
            a, b = region_of(start, end, src.doc.length)
            name = self._free_name(f"{stem} Δ{a + 1}-{b}" if b > a else f"{stem} ins {b}", i)
            said = (f"{src.label}: replacing {a + 1:,}–{b:,} ({b - a:,} bp)" if b > a else
                    f"{src.label}: inserting before base {b + 1:,} (nothing is replaced)")
        else:
            name, said = self._free_name(stem if (start, end) == (0, src.doc.length) else f"{stem} {start + 1}-{end}", i), None
        # A whole circular file is a vector in restriction / ligation: cut as a ring, not as a line.
        if vector is None:
            vector = bool(old and old.vector) or (self.method.currentIndex() == 2 and src.doc.circular and (start, end) == (0, src.doc.length))
        f = Frag(name, src.doc, start, end, fwd, rev, vector=vector, source=src.label)
        f.enzymes = (self.site_a.currentText(), self.site_b.currentText())
        self.slots[i] = f
        self.analyse()
        self.chosen.setText(said if said is not None else
                            f"{self.strip.box_name(i)} = {src.label} {start + 1:,}–{end:,} ({f.doc.length:,} bp"
                            + (", PCR with " + " + ".join(p[0] for p in (fwd, rev)) if fwd else "") + ")")

    # -- editing the list
    def _move_to(self, i, j):
        if self.strip.target is not None:   # the boxes have fixed roles: swapping them would swap what they mean
            return
        if 0 <= i < len(self.slots) and 0 <= j < len(self.slots) and i != j:
            for lst in (self.slots, self.sources):
                lst.insert(j, lst.pop(i))
            self.strip.current = j
            self.analyse()
            self._show_source(j)

    def _flip_at(self, i):
        if self._target_box(i):   # it keeps a stretch of the target as it lies: there is nothing to turn round
            return
        if 0 <= i < len(self.slots) and self.slots[i]:
            self.slots[i].flip()
            self.analyse()

    def _toggle_vector_at(self, i):
        f = self.slots[i] if 0 <= i < len(self.slots) else None
        if f:
            f.vector = not f.vector
            if f.vector:
                f.fwd = f.rev = None   # a vector is cut, not amplified
            f.rebuild()
            self.analyse()

    def _clear_at(self, i):
        if 0 <= i < len(self.slots):
            self._drop_source(self.sources[i])
            self.slots[i] = self.sources[i] = None
            self._show_source(i)
            self.analyse()

    # -- restriction / ligation: sites and the fragments they cut out
    def _sites_changed(self):
        f = self.slots[self.current] if 0 <= self.current < len(self.slots) else None
        if f is None:
            self._refresh_candidates()
        else:
            f.enzymes = (self.site_a.currentText(), self.site_b.currentText())
            self.analyse()

    def _neighbour_ends(self, i):
        """(the right End of the fragment ahead of fragment i, the left End of the one behind it): None where there is none or it cannot be cut."""
        n, ring = len(self.slots), self.is_circular() and len(self.slots) > 1
        ahead, behind = (i - 1 if i else n - 1 if ring else None), (i + 1 if i < n - 1 else 0 if ring else None)

        def end(j, side):
            f = self.slots[j] if j is not None else None
            try:
                return cut_fragment(f, f.enzymes)[side] if f is not None and f.enzymes else None
            except ValueError:
                return None
        return end(ahead, 3), end(behind, 2)

    def _refresh_candidates(self):
        """List the fragments the source of the selected fragment gives when cut at the two chosen sites, each judged against its neighbours:
        its ends must fit theirs (red if not), and a fragment that would also fit turned round is a warning (it could ligate either way)."""
        box, i = self.candidates, max(self.current, 0)
        box.clear()
        if self.method.currentIndex() != 2:
            return
        src = self.sources[i] if i < len(self.sources) else None
        pair = (self.site_a.currentText(), self.site_b.currentText())
        hint = "Choose a source first." if src is None else "Too long to cut here: select a stretch first." if src.doc.length > DIGEST_MAX else ""
        pieces = [] if hint else [p for p in digest_pieces(src.doc, pair) if (p.left.enzyme, p.right.enzyme) == pair]
        if not pieces:
            box.addItem(hint or f"No fragment of this source runs from {pair[0]} to {pair[1]}.")
            box.item(0).setFlags(Qt.NoItemFlags)
            return
        (before, after), n, rows = self._neighbour_ends(i), src.doc.length, []
        for p in pieces:
            problems, either = piece_verdict(p, before, after)
            level = "bad" if problems else "warn" if either else "ok"
            size = (p.kept[1] - p.kept[0]) % n or n
            text = (f"{MARKS[level][0]} {p.kept[0] + 1:,}–{p.kept[1] or n:,} · {size:,} bp · {end_words(p.left)} / {end_words(p.right)}"
                    + {"bad": "\nends do not fit its neighbours", "warn": "\nwarning: fits both ways, so it can be inserted in either direction",
                       "ok": ""}[level])
            tip = "; ".join(problems) or ("both ends fit one way only" if before and after else "not checked against the neighbours: fill them first")
            rows.append((("ok", "warn", "bad").index(level), p.kept[0], level, text, tip, p))
        for _, _, level, text, tip, p in sorted(rows, key=lambda r: r[:2]):
            item = QListWidgetItem(text)
            item.setData(Qt.UserRole, p)
            item.setToolTip(tip)
            item.setForeground(QColor(LEVEL_COLORS[level]))
            box.addItem(item)

    def _use_candidate(self, item):
        p = item.data(Qt.UserRole)
        if p is not None and 0 <= self.current < len(self.sources) and self.sources[self.current] is not None:
            self._use(self.current, p.start, p.end, vector=False)

    # -- analysis
    def params(self):
        return dict(method=self.method.currentIndex(), circular=self.is_circular(), enzyme=self.enzyme.currentText(),
                    min_ov=self.min_ov.value(), min_tm=self.ov_tm.value(), tm=self.anneal_tm.value(),
                    max_ov=R.MAX_HOMOLOGY if self.recombining() else MAX_EXISTING)

    def analyse(self):
        """Check the junctions of the fragments as they are now and show everything that follows from it."""
        if self.kld_mode():
            return
        self.design, self.error = None, ""
        empty = [i + 1 for i, f in enumerate(self.slots) if f is None]
        hints = ["" for _ in self.slots]
        for i, s in enumerate(self.sources):
            if s and self.slots[i] is None:
                hints[i] = f"{s.label}: select a stretch below"
        cards, fchecks = [], {}
        if not empty:
            try:
                self.design = analyse(self.slots, **self.params())
            except ValueError as e:
                self.error = str(e)
            if self.design is not None:
                cards, fchecks = junction_cards(self.design), self.design.fchecks
        ready = self._product_ready()
        self.strip.refresh(self.slots, self.is_circular() and not self.recombining(), cards, self.current if self.current >= 0 else 0, hints, fchecks)
        self._refresh_tile(ready)
        self._status(empty)
        self._refresh_primers()
        self._refresh_candidates()
        if self.product_shown:   # something changed under the preview: redraw it, or go back to the fragment if it can no longer be made
            self._show_product() if ready else self._show_source(self.current)
        self.buttons_update()

    def _refresh_tile(self, ready):
        """The product tile: each fragment's share of it, in its own colour, and the verdict of each junction."""
        d = self.design
        parts = [(len(d.seqs[i]) - a - b, FRAG_COLORS[i % len(FRAG_COLORS)]) for i, a, b in d.pieces] if ready else []
        self.product_tile.refresh(self.is_circular(), parts, d.jlevels if ready else [],
                                  f"{len(d.product()):,} bp {'circular' if d.circular else 'linear'}" if ready else None)

    def _status(self, empty):
        d = self.design
        made = "edited target" if self.recombining() else "product"   # recombineering edits one molecule, it does not build a product
        notes = ""
        if self.error:
            text, color = self.error, "bad"
        elif empty:
            text, color = ((f"The {' and the '.join(self.strip.box_name(i - 1) for i in empty)} "
                            f"{'is' if len(empty) == 1 else 'are'} still empty: click the gray box to choose a source.")
                           if self.strip.titles else
                           (f"{plural(len(empty), 'fragment')} still empty ({', '.join(map(str, empty))}): "
                            "choose a source for each gray box."), None)
        else:
            missing = sum(j.kind == "none" for j in d.joints)
            product = d.product()
            if d.ok:
                text, color = (f"Every junction checks out: {len(product):,} bp {'circular' if d.circular else 'linear'} {made}"
                               + (f", {len(d.rows)} oligos" if d.rows else "") + f". {self.buttons['perform'].text()} is ready."), "ok"
            else:
                bad = [c for c, level, _ in d.checks if level == "bad"]
                text, color = (f"{plural(missing, 'junction')} {'does' if missing == 1 else 'do'} not fit" if missing else "A check failed") + \
                    (": press \"Design Primers\" to give the ends what the method needs, or change the fragments."
                     if missing and (self.method.currentIndex() in (0, 1) or self.recombining()) else
                     ": change the fragments or the enzymes." if missing and self.method.currentIndex() == 2 else f" ({', '.join(bad[:3])})."), "bad"
            # What is not about one junction or one fragment (the circle, leftover sites...); the rest is on the cards and boxes.
            notes = "<br>".join(button_style.status_html(f"{n}: {t}", lv) for n, lv, t in d.global_checks if lv in ("warn", "bad"))
        button_style.set_status(self.status, text, color)
        self.notes.setText(notes)
        self.notes.setVisible(bool(notes))

    def buttons_update(self):
        filled = [f for f in self.slots if f]
        m = self.method.currentIndex()
        button_style.set_ready(self.buttons["homology"], (m in (0, 1) or self.recombining()) and len(filled) == len(self.slots),
                               "Every fragment needs a source first" if len(filled) != len(self.slots) else
                               "This method designs nothing: the fragments carry their own ends")
        button_style.set_ready(self.buttons["perform"], self.design and self.design.ok, "Every junction must fit first")
        button_style.set_ready(self.buttons["save"], filled, "Choose a source for at least one fragment first")
        button_style.set_ready(self.buttons["primers"], self.design and self.design.rows, "Design primers first: this design has none")
        button_style.set_ready(self.report_button, self.design, "Choose a source for the fragments first")
        src = self.sources[self.current] if 0 <= self.current < len(self.sources) else None
        button_style.set_ready(self.use, src is not None and not self.product_shown,
                               "Click a fragment to use a stretch of it: the product is shown" if self.product_shown else
                               "Choose a source for this fragment first")

    # -- actions
    def add_homology(self):
        if None in self.slots or self.method.currentIndex() == 2:
            return
        if self.recombining():
            return self._design_recombineering()
        p = self.params()
        try:
            n = auto_primers(self.slots, p["method"], p["circular"], p["enzyme"], self.min_ov.value(), self.max_ov.value(), p["min_tm"], p["tm"])
        except UserError as e:   # (a vector with the wrong number of sites, a fragment too short...: the sentence says which;
                                 #  anything else is a bug of ours and goes to the reporter instead of reading as the user's)
            self.chosen.setText(str(e))
            return
        self.analyse()
        self._show_source(self.current)   # it selects the fragment again, which would rewrite the line below
        self.chosen.setText(f"New primers designed for {plural(n, 'fragment')} (any primers chosen before were replaced). They are drawn in teal on "
                            "each fragment's sequence as temporary primers: hover one for its details; Save Primers to Database keeps them.")

    def _region(self):
        """(target Document, start, end) of the region the cassette replaces: the target slot holds what is kept, from the region's
        end round to its start."""
        f = self.slots[self.strip.target]
        return (f.src, *region_of(f.start, f.end, f.src.length))

    def _design_recombineering(self):
        genome, a, b = self._region()
        cassette = self.slots[0]
        try:   # the `recombineering` command's own call: the same primers, names and warnings
            rows = R.design_primers(genome, cassette.core, a, b, self.homology[0].value(), self.homology[1].value(),
                                    tm=self.anneal_tm.value()).rows
        except UserError as e:
            self.chosen.setText(str(e))
            return
        if rows:
            cassette.fwd, cassette.rev = [(name, seq, n) for name, seq, n, _ in rows]
            cassette.rebuild()
        self.analyse()
        self._show_source(self.current)   # it selects the region again, which would rewrite the line below
        self.chosen.setText(" ".join(["Primers designed for the cassette: the target's homologies are their 5′ tails, drawn in teal on "
                                      "the cassette's sequence."] + R.region_warnings(genome, a, b)))

    def _edited(self, preview):
        """The genome with the cassette in place of the region, on the genome itself so its origin and features stay where they were
        (the first base is still the genome's first base). `preview`: the cassette is also drawn as a feature. The cassette's primers are on it either way."""
        genome, a, b = self._region()
        cassette = self.slots[0]
        doc = R.apply(genome, a, b, cassette.core_seq, [(f.kind, f.location, f.qualifiers) for f in cassette.core.copy_features(0, cassette.core.length)])
        if cassette.core.length:
            if preview:
                doc.set_feature(None, "misc_feature", f"{a + 1}..{a + cassette.core.length}",
                                [("label", "cassette"), ("ApEinfo_fwdcolor", FRAG_COLORS[0])])
            R.attach_primers(doc, [cassette.fwd, cassette.rev])   # (as the command puts them on the genome it writes)
        return doc

    def perform(self):
        d = self.design
        if d and d.ok and self.recombining():
            if d.rows:   # the primers designed for the cassette are kept: in the database, and on the new genome
                self.save_primers()
            self.win.open_product(self._edited(False))
        elif d and d.ok:
            self.win.open_product(simulate(self.slots, d))

    def show_report(self):
        if self.design:
            dialog = ReportDialog(self, self.design)
            self.dialogs.append(dialog)
            dialog.show()

    def _show_junction(self, j):
        if self.design and j < len(self.design.joints):
            dialog = JunctionDialog(self, self.slots, self.design, j, self.strip.box_name)
            self.dialogs.append(dialog)
            dialog.show()

    def save_fragments(self):
        rec = self.recombining()
        folder = QFileDialog.getExistingDirectory(self, "Save the Cassette in" if rec else "Save the Fragments in")
        if not folder:
            return
        d, saved = self.design, 0
        todo = [(i, f, Path(folder) / f"{runner.safe_name(f.name)}{'_backbone' if f.vector else ''}.gb")
                for i, f in enumerate(self.slots) if f is not None and not (f.vector and not d) and not self._target_box(i)]
        there = [path.name for _, _, path in todo if path.exists()]
        if there and QMessageBox.question(   # asked once, for all of them; No by default (the files would be lost)
                self, "Save Fragments", f"{plural(len(there), 'file')} already {'exists' if len(there) == 1 else 'exist'} in {folder}:"
                f"\n\n{', '.join(there[:8])}{' …' if len(there) > 8 else ''}\n\nReplace {'it' if len(there) == 1 else 'them'}?",
                QMessageBox.Yes | QMessageBox.No, QMessageBox.No) != QMessageBox.Yes:
            return 0
        for i, f, path in todo:
            doc = piece_doc(self.slots, d, i) if f.vector else f.doc
            try:
                run_busy(self, f"Saving {path.name}…", lambda: doc.save_genbank(path))
            except OSError as e:   # a read-only folder, a full disk: said, and the files written so far are counted
                QMessageBox.critical(self, "Save Fragments", f"{path}\n\n{e}")
                break
            saved += 1
        button_style.set_status(self.status, f"Cassette written to {folder} (with its primer tails)." if rec else
                                f"{plural(saved, 'fragment')} written to {folder} (PCR products with their tails; "
                                "a vector as its backbone).")
        return saved

    def save_primers(self):
        d = self.design
        if not d:
            return
        report = add_primers(getattr(self.win, "editor", None), [(name, seq, kind) for name, seq, _, kind in d.rows], "Saved")   # one undo step
        button_style.set_status(self.status, f"Database: {report['added']} added, {report['exists']} already there, "
                                f"{len(report['conflict'])} skipped (name taken by another sequence)"
                                + (f", {len(report['invalid'])} refused (not a valid primer: a name or bases the database cannot take)"
                                   if report["invalid"] else ""))
        self._refresh_primers()   # the ones now in the database are regular primers


class RecombineeringPanel(AssemblyPanel):
    """Tools > Recombineering: the assembly panel with its one method, for a genome and a cassette."""
    METHODS = AssemblyPanel.METHODS[:3] + ["Recombineering"]
    KLD = False
    WIP = [None, "golden_gate", None, "recombineering"]

    def __init__(self, win):
        super().__init__(win)
        self.method.setCurrentIndex(3)
