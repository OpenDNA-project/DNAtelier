"""The Multiple alignment tab of Local Align: several sequences compared at once (clones against their reference, homologues of a gene, a part across
constructs). One row per sequence under its name, the columns coloured by how conserved they are, a consensus row, and beside each
name the percentage identity of that sequence to the reference (or to the consensus).

Which sequences: the records of the open file (a multi-record GenBank / FASTA file, read as in add_record.py), files you pick, or
the open sequence plus the bases selected in it. They are aligned by the built-in aligner of msa.py (anchored on the first sequence,
moved and inverted blocks found at any distance; a strip under a row marks every block not in place, and a synteny plot above
the grid draws each sequence's blocks in the colour of the stretch of the first sequence they match); MAFFT and Clustal Omega are the Multiple alignment pipeline of the Terminal tab, whose result `open` shows here (set_alignment).

A click on a column puts the open sequence's cursor at that column's position and shows, for every sequence, the position it has
there; dragging selects the columns' bases in the open sequence. Selecting in the other views marks the columns in this one.
"""

from collections import Counter

from PySide6.QtCore import QPointF, QRect, QRectF, QSize, Qt, Signal
from PySide6.QtGui import QColor, QPainter, QPen
from PySide6.QtWidgets import (
    QAbstractScrollArea, QComboBox, QFileDialog, QLabel, QMessageBox, QPushButton, QSplitter, QVBoxLayout, QWidget,
)

import button_style
import msa
from add_record import document_records, files_records, open_name
from editor import mono_font
from uikit import plural, run_busy
from user_error import UserError

SOURCES = ["Records of this file", "Files…", "Open sequence + selection"]
AUTO_LIMIT = 30_000   # bp in all: a file of records this small is aligned when the view opens, a bigger one waits for Align
NAME_MAX = 220        # px: widest name column
IDENTITY_W = 84       # px: the identity column ("100.0% ref")
CONSERVED = ((1.0, QColor(46, 160, 67, 190)), (0.75, QColor(150, 190, 60, 170)), (0.5, QColor(235, 170, 60, 150)))
# The strip under a row's bases for its blocks that are not in place (and the legend's squares).
BLOCK_COLORS = {"moved": QColor(240, 110, 0), "inverted": QColor(215, 0, 40), "duplicate": QColor(20, 90, 230), "unmatched": QColor(80, 80, 80)}
STRIP = 5             # px: height of that strip
PLOT_ROW = 38         # px: one sequence in the synteny plot
PLOT_LEGEND = 24      # px: the legend line under it


def shade(conservation):
    """The background of a residue in a column of that conservation (None: not conserved enough to colour)."""
    return next((c for limit, c in CONSERVED if conservation >= limit), None)


class MsaCanvas(QAbstractScrollArea):
    """Draws the alignment: a frozen left part (names, identities), a ruler on top, the rows, then the consensus row."""
    clicked = Signal(int)          # a column was clicked
    dragged = Signal(int, int)     # columns first..last were selected by dragging

    def __init__(self):
        super().__init__()
        self.alignment, self.marked, self.anchor = None, None, None   # marked: (first, last) columns highlighted
        self.consensus, self.cons = "", []
        self.setFont(mono_font(max(9, round(self.font().pointSizeF()))))
        self.viewport().setMouseTracking(False)

    def set_alignment(self, alignment):
        self.alignment, self.marked = alignment, None
        if alignment is not None:
            self.consensus, self.cons = alignment.consensus(), alignment.conservation()
        self._layout()
        self.viewport().update()

    # geometry: one extra row on top (the ruler) and one at the bottom (the consensus)
    def _metrics(self):
        fm = self.fontMetrics()
        return fm.horizontalAdvance("A"), fm.height() + 4

    def _left(self):
        fm = self.fontMetrics()
        names = max((fm.horizontalAdvance(n) for n in self.alignment.names), default=0) if self.alignment else 0
        return min(NAME_MAX, names + 12) + IDENTITY_W

    def _layout(self):
        cw, rh = self._metrics()
        a = self.alignment
        if a is None:
            return
        view = self.viewport()
        self.horizontalScrollBar().setRange(0, max(0, a.width * cw - (view.width() - self._left())))
        self.horizontalScrollBar().setPageStep(max(1, view.width() - self._left()))
        self.horizontalScrollBar().setSingleStep(cw * 5)
        self.verticalScrollBar().setRange(0, max(0, (len(a.rows) + 2) * rh - view.height()))
        self.verticalScrollBar().setPageStep(view.height())
        self.verticalScrollBar().setSingleStep(rh)

    def resizeEvent(self, event):
        super().resizeEvent(event)
        self._layout()

    def column_at(self, x):
        cw, _ = self._metrics()
        return max(0, min(self.alignment.width - 1, (x - self._left() + self.horizontalScrollBar().value()) // cw))

    def ensure_visible(self, col):
        cw, _ = self._metrics()
        bar, room = self.horizontalScrollBar(), self.viewport().width() - self._left()
        if not bar.value() <= col * cw <= bar.value() + room - cw:
            bar.setValue(col * cw - room // 2)

    def mark(self, first, last):
        self.marked = None if first is None else (min(first, last), max(first, last))
        self.viewport().update()

    def mousePressEvent(self, event):
        if self.alignment is None or event.button() != Qt.LeftButton or event.position().x() < self._left():
            return
        self.anchor = self.column_at(int(event.position().x()))
        self.mark(self.anchor, self.anchor)
        self.clicked.emit(self.anchor)

    def mouseMoveEvent(self, event):
        if self.anchor is not None and event.buttons() & Qt.LeftButton:
            col = self.column_at(int(event.position().x()))
            self.mark(self.anchor, col)
            self.dragged.emit(min(self.anchor, col), max(self.anchor, col))

    def mouseReleaseEvent(self, event):
        self.anchor = None

    def paintEvent(self, event):
        a = self.alignment
        p = QPainter(self.viewport())
        p.setFont(self.font())
        pal = self.palette()
        p.fillRect(self.viewport().rect(), pal.base())
        if a is None:
            return
        cw, rh = self._metrics()
        left, h, y0 = self._left(), self.horizontalScrollBar().value(), -self.verticalScrollBar().value()
        first, last = h // cw, min(a.width, (h + self.viewport().width() - left) // cw + 1)
        text, ascent = pal.text().color(), self.fontMetrics().ascent() + 2
        identities = a.identities()
        for r in range(len(a.rows) + 2):   # row 0 is the ruler, the last one the consensus
            y = y0 + r * rh
            if y + rh < 0 or y > self.viewport().height():
                continue
            seq = self.consensus if r == len(a.rows) + 1 else (a.rows[r - 1] if 1 <= r <= len(a.rows) else None)
            for c in range(first, last):
                x = left + c * cw - h
                if r == 0:
                    if (c + 1) % 10 == 0:
                        p.setPen(text)
                        p.drawText(x - 3 * cw, y, 4 * cw, rh, Qt.AlignRight | Qt.AlignVCenter, str(c + 1))
                    continue
                color = shade(self.cons[c]) if seq[c] != msa.GAP else None
                if color is not None:
                    p.fillRect(x, y, cw, rh, color)
                p.setPen(text if seq[c] != msa.GAP else QColor(150, 150, 150))
                p.drawText(x, y + ascent, seq[c])
                block = a.block(r - 1, c) if 1 <= r <= len(a.rows) else None
                if block is not None and block.kind in BLOCK_COLORS:
                    p.fillRect(x, y + rh - STRIP, cw, STRIP, BLOCK_COLORS[block.kind])
            if self.marked and r:   # the clicked / selected columns: a frame down every row
                x0, x1 = left + self.marked[0] * cw - h, left + (self.marked[1] + 1) * cw - h
                p.setPen(pal.highlight().color())
                p.drawRect(QRect(x0, y, x1 - x0, rh))
        # the frozen part is drawn last, over the letters that scroll under it
        p.fillRect(0, 0, left, self.viewport().height(), pal.base())
        for r in range(1, len(a.rows) + 2):
            y = y0 + r * rh
            if r == len(a.rows) + 1:
                label, pct = "Consensus", ""
            else:
                label, pct = a.names[r - 1], f"{identities[r - 1]:.1f}%" + ("" if a.reference != r - 1 else " ref")
            p.setPen(text)
            p.drawText(QRect(4, y, left - IDENTITY_W - 8, rh), Qt.AlignLeft | Qt.AlignVCenter,
                       self.fontMetrics().elidedText(label, Qt.ElideRight, left - IDENTITY_W - 8))
            p.drawText(QRect(left - IDENTITY_W, y, IDENTITY_W - 4, rh), Qt.AlignRight | Qt.AlignVCenter, pct)
        p.drawText(QRect(4, 0, left - 8, rh), Qt.AlignLeft | Qt.AlignVCenter,
                   "identity to " + ("consensus" if a.reference is None else "reference"))


def segment_color(i):
    """The colour of segment `i` of the anchor in the synteny plot: hues a golden angle apart, so neighbours differ."""
    return QColor.fromHsv(int(i * 137.5) % 360, 170, 225)


class SyntenyPlot(QWidget):
    """Each sequence as a bar on one scale, its blocks drawn in the colour of the anchor stretch they match (above the bar, below it
    when inverted; unmatched: white). Hovering a block outlines it and draws lines that follow its stretch of the anchor row by row
    from the anchor down to it (hovering a stretch of the anchor: down every row), as in Mauve's view: lines lean to a moved block and
    cross at an inverted one.
    A click on a block reports (row, block)."""
    clicked = Signal(int, int)

    def __init__(self):
        super().__init__()
        # hits: (QRectF, row, block (-1: a stretch of the anchor), anchor start, anchor end) drawn on the last paint;
        # hover: (row, block, anchor start) of the piece under the mouse, or None
        self.alignment, self.hits, self.hover = None, [], None
        self.setMouseTracking(True)

    def set_alignment(self, alignment):
        self.alignment = alignment if alignment is not None and alignment.anchor is not None else None
        self.setVisible(self.alignment is not None)
        self.setMinimumHeight(0 if self.alignment is None else PLOT_ROW + PLOT_LEGEND)
        self.updateGeometry()
        self.update()

    def sizeHint(self):
        rows = len(self.alignment.rows) if self.alignment else 1
        return QSize(600, rows * PLOT_ROW + PLOT_LEGEND + 4)

    def _hit(self, pos):
        return next((h for h in reversed(self.hits) if h[0].contains(pos)), None)

    def mousePressEvent(self, event):
        hit = self._hit(event.position())
        if hit is not None and hit[2] >= 0:
            self.clicked.emit(hit[1], hit[2])

    def mouseMoveEvent(self, event):
        hit = self._hit(event.position())
        hover = None if hit is None or hit[3] is None else hit[1:4]
        if hover != self.hover:
            self.hover = hover
            self.update()

    def leaveEvent(self, event):
        if self.hover:
            self.hover = None
            self.update()

    def paintEvent(self, event):
        a, p, pal = self.alignment, QPainter(self), self.palette()
        p.fillRect(self.rect(), pal.base())
        self.hits = []
        if a is None:
            return
        p.setRenderHint(QPainter.Antialiasing)
        fm, text = self.fontMetrics(), pal.text().color()
        left = min(NAME_MAX, max(fm.horizontalAdvance(n) for n in a.names) + 12)
        lengths = [a.length(r) for r in range(len(a.rows))]
        n, cuts = lengths[a.anchor], a.cuts()
        scale = (self.width() - left - 10) / max(max(lengths), 1)
        order = [a.anchor] + [r for r in range(len(a.rows)) if r != a.anchor]   # the anchor on top
        bar = {r: k * PLOT_ROW + PLOT_ROW // 2 + 4 for k, r in enumerate(order)}
        x = lambda q: left + q * scale
        H = 11   # px: block height
        # every matched piece of every row: (q0, q1, r0, r1, strand, segment, block); the anchor's are its segments
        drawn = {a.anchor: [(c0, c1, c0, c1, 1, i, -1) for i, (c0, c1) in enumerate(zip(cuts, cuts[1:]))]}
        for r in order[1:]:
            drawn[r] = [(*pc[:4], b.strand, pc[4], i) for i, b in enumerate(a.blocks[r]) if b.rstart >= 0
                        for pc in msa.pieces(b, lengths[r], n, cuts)]
        # the hovered block's stretch of the anchor followed row by row, from the anchor down to its row (a hovered stretch of the
        # anchor: down to the last row): two lines per piece, at the stretch's ends; they cross where a piece is inverted
        hover = self.hover or (None, None, None)
        if hover[0] == a.anchor:
            stretches, last = [(r0, r1) for _, r, i, r0, r1 in self.hits if r == a.anchor and r0 == hover[2]], order[-1]
        else:
            stretches, last = [(pc[2], pc[3]) for pc in drawn.get(hover[0], []) if pc[6] == hover[1]], hover[0]
        at = lambda pc, t: pc[0] + (t - pc[2]) * (pc[1] - pc[0]) / (pc[3] - pc[2]) if pc[4] > 0 else pc[1] - (t - pc[2]) * (pc[1] - pc[0]) / (pc[3] - pc[2])
        above = a.anchor
        for r in (order[1:order.index(last) + 1] if stretches else []):
            if not drawn[r]:
                continue
            for lo in drawn[r]:
                if r == last and hover[0] != a.anchor and lo[6] != hover[1]:
                    continue   # in the hovered row, only the hovered block
                for up, (h0, h1) in ((up, h) for up in drawn[above] for h in stretches):
                    t0, t1 = max(lo[2], up[2], h0), min(lo[3], up[3], h1)
                    if t1 - t0 < max(10, n // 200):   # a base or two where pieces meet by chance (the tolerance of Alignment.cuts)
                        continue
                    p.setPen(QPen(segment_color(lo[5]).darker(150), 1.5))
                    y_up, y_lo = bar[above] + (1 if up[4] > 0 else H + 1), bar[r] - (H if lo[4] > 0 else 0)
                    for t in (t0, t1):
                        p.drawLine(QPointF(x(at(up, t)), y_up), QPointF(x(at(lo, t)), y_lo))
            above = r
        for r in order:
            y = bar[r]
            p.setPen(text)
            p.drawText(QRectF(4, y - PLOT_ROW / 2, left - 8, PLOT_ROW), Qt.AlignLeft | Qt.AlignVCenter, fm.elidedText(a.names[r], Qt.ElideRight, left - 8))
            if r != a.anchor and not a.blocks[r]:
                p.drawText(QRectF(x(0) + 4, y - PLOT_ROW / 2, 400, PLOT_ROW), Qt.AlignLeft | Qt.AlignVCenter, "no match in the first sequence")
                continue
            p.fillRect(QRectF(x(0), y - 1, lengths[r] * scale, 2), QColor(120, 120, 120))
            for q0, q1, r0, r1, strand, seg, i in drawn[r]:
                rect = QRectF(x(q0), y - H if strand > 0 else y + 1, max(1.0, (q1 - q0) * scale), H)
                p.fillRect(rect, segment_color(seg))
                if i >= 0 and a.blocks[r][i].kind != "in place":   # its kind's colour as an outline, like the strip under the grid's row
                    p.setPen(QPen(BLOCK_COLORS[a.blocks[r][i].kind], 2))
                    p.setBrush(Qt.NoBrush)
                    p.drawRect(rect)
                if (r, i) == hover[:2] or (r == a.anchor and r0 == hover[2]):   # the hovered block
                    p.setPen(QPen(text, 2.5))
                    p.setBrush(Qt.NoBrush)
                    p.drawRect(rect.adjusted(-2, -2, 2, 2))
                self.hits.append((rect, r, i, r0, r1))
            for i, b in enumerate(a.blocks[r]):
                if b.rstart < 0:   # unmatched: a white box, outlined
                    for q0, q1 in ([(b.start, b.end)] if b.end > b.start else [(b.start, lengths[r]), (0, b.end)]):
                        rect = QRectF(x(q0), y - H, max(1.0, (q1 - q0) * scale), H)
                        p.setPen(QPen(BLOCK_COLORS["unmatched"], 1.5))
                        p.setBrush(QColor(255, 255, 255))
                        p.drawRect(rect)
                        self.hits.append((rect, r, i, None, None))
        y, px = len(order) * PLOT_ROW + 4, 4.0   # the legend
        p.setPen(text)
        for kind in ("moved", "inverted", "duplicate", "unmatched"):
            p.fillRect(QRectF(px, y + 8, 12, 8), BLOCK_COLORS[kind])
            p.drawText(QRectF(px + 16, y, 200, PLOT_LEGEND), Qt.AlignLeft | Qt.AlignVCenter, kind)
            px += 26 + fm.horizontalAdvance(kind)
        p.drawText(QRectF(px, y, self.width() - px, PLOT_LEGEND), Qt.AlignLeft | Qt.AlignVCenter,
                   "(outline here, strip under the row in the grid) · colour = the stretch of the first sequence it matches · inverted: under its bar · "
                   "hover a block to follow its stretch down to it, click it to see it in the alignment")


class MsaView(QWidget):
    def __init__(self, editor, auto=True):
        super().__init__()
        self.editor, self.alignment, self.sources, self.own = editor, None, [], False
        self.source = QComboBox()
        self.source.addItems(SOURCES)
        self.source.setToolTip("Which sequences to align")
        self.reference = QComboBox()
        self.reference.setToolTip("Identity is measured against this sequence, or against the consensus")
        self.reference.activated.connect(self._reference_changed)
        self.status = QLabel()
        self.canvas = MsaCanvas()
        self.canvas.clicked.connect(self._column_clicked)
        self.canvas.dragged.connect(self._columns_dragged)
        self.plot = SyntenyPlot()
        self.plot.clicked.connect(self._block_clicked)
        self.plot.hide()
        self.legend = QLabel("Underline: " + "  ".join(f'<span style="color:{c.name()}">\u25A0</span> {k}' for k, c in BLOCK_COLORS.items())
                             + " (a block not in place; hover or click one in the plot above)")
        self.legend.hide()
        align = QPushButton("Align", clicked=self.align_now,
                            toolTip="Built-in aligner, anchored on the first sequence: a strip marks moved (orange), inverted (red), duplicate (blue) "
                                    "and unmatched (grey) blocks. For MAFFT or Clustal Omega: Tools > Terminal in a pane's picker, then Multiple alignment")
        top = button_style.run_row(QLabel("Sequences"), self.source, QLabel("Identity to"), self.reference, run=align)
        box = QVBoxLayout(self)
        box.addLayout(top)
        split = QSplitter(Qt.Vertical)
        split.addWidget(self.plot)
        split.addWidget(self.canvas)
        split.setStretchFactor(1, 1)
        box.addWidget(split, 1)
        box.addWidget(self.legend)
        box.addWidget(self.status)
        editor.selection_changed.connect(self._selection_changed)
        self._say("Choose the sequences and press Align.")
        if auto:
            self.auto()

    # ---- gathering the sequences ---------------------------------------------------------------------------------------------------
    def gather(self):
        """[(name, bases, circular)] of the sequences chosen in "Sequences", or None when the choice was cancelled."""
        ed, kind = self.editor, self.source.currentText()
        if kind == SOURCES[2]:
            out = [(open_name(ed), ed.doc.sequence(), ed.doc.circular)]
            if ed.end > ed.start:
                out.append((f"selection {ed.start + 1}-{ed.end}", ed.selected_sequence(), False))
            return out
        if kind == SOURCES[1]:
            paths, _ = QFileDialog.getOpenFileNames(self, "Sequence Files to Align", "", "Sequences (*.gb *.gbk *.gbff *.ape *.embl *.fa *.fasta *.fna *.dna);;All files (*)")
            return None if not paths else files_records(paths, topology=True)
        return document_records(ed, topology=True)   # the open record as on screen, edits not saved yet included

    def auto(self):
        """Align the records of a small multi-record file at once, so the view opens showing something (not over an alignment shown)."""
        if self.alignment is not None:
            return
        try:
            if len(self.editor.fasta_records) < 2:
                return
            seqs = self.gather()
        except (OSError, ValueError):
            return
        if seqs and len(seqs) > 1 and sum(len(s) for _, s, _ in seqs) <= AUTO_LIMIT:
            self._align(seqs)

    # ---- aligning ------------------------------------------------------------------------------------------------------------------
    def align_now(self):
        try:
            seqs = self.gather()
        except (OSError, ValueError) as e:
            QMessageBox.warning(self, "Multiple Alignment", str(e))
            return
        if seqs is None:
            return
        self._align(seqs)

    def _align(self, seqs):
        names, bases, circular = msa.unique_names([n for n, _, _ in seqs]), [s for _, s, _ in seqs], [c for _, _, c in seqs]
        try:
            msa.enough(seqs)
        except UserError as e:
            self._say(str(e))
            return
        try:
            alignment = run_busy(self, "Aligning…", lambda: msa.align(names, bases, circular=circular))
        except ValueError as e:
            QMessageBox.warning(self, "Multiple Alignment", str(e))
            return
        self.sources = seqs
        self.set_alignment(alignment)

    def set_alignment(self, alignment):
        self.alignment = alignment
        self.reference.clear()
        self.reference.addItems(["Consensus"] + alignment.names)
        self.reference.setCurrentIndex(1 if alignment.reference is not None else 0)
        self.canvas.set_alignment(alignment)
        self.plot.set_alignment(alignment)
        self.legend.setVisible(any(b.kind != "in place" for row in alignment.blocks for b in row))
        self._summary()

    def _reference_changed(self, index):
        if self.alignment is not None:
            self.alignment.reference = None if index == 0 else index - 1
            self.canvas.viewport().update()

    def _summary(self):
        a = self.alignment
        identical = sum(c == 1.0 for c in self.canvas.cons)
        rearranged = Counter(b.kind for row in a.blocks for b in row if b.kind != "in place")
        blocks = "; ".join(f"{plural(k, kind + ' block')}" for kind, k in rearranged.items())
        self._say(f"{len(a.rows)} sequences, {a.width:,} columns, {identical:,} identical ({100 * identical / a.width:.1f} %). "
                  + (f"{blocks} (strip under the row). " if blocks else "") + " ".join(a.notes)
                  + (" " if a.notes else "") + "Click a column to go to it in every sequence.")

    def _say(self, text):
        button_style.set_status(self.status, text)

    # ---- column <-> position ---------------------------------------------------------------------------------------------------------
    def open_row(self):
        """The row that is the open sequence (its record, or the whole sequence in "Open sequence + selection"), or None."""
        if self.alignment is None:
            return None
        name = open_name(self.editor)
        return self.alignment.names.index(name) if name in self.alignment.names else None

    def _column_clicked(self, col):
        a, row = self.alignment, self.open_row()
        places = "  ".join(f"{n}: {a.position(i, col) + 1:,}" + ("" if a.rows[i][col] != msa.GAP else "(gap)")
                           + (f" [{msa.describe(b)}]" if (b := a.block(i, col)) is not None and b.kind != "in place" else "")
                           for i, n in enumerate(a.names))
        self._say(f"Column {col + 1:,} ({a.consensus()[col]}, {100 * self.canvas.cons[col]:.0f} % conserved) · position in  {places}")
        if row is not None:
            self.own = True
            try:
                self.editor.set_cursor(a.position(row, col))
            finally:
                self.own = False

    def _block_clicked(self, row, index):
        """A block of the synteny plot: its columns marked and shown, its text in the status line."""
        a = self.alignment
        cols = [c for c, b in enumerate(a.block_of[row]) if b == index]
        if cols:
            self.canvas.mark(cols[0], cols[-1])
            self.canvas.ensure_visible(cols[0])
        self._say(f"{a.names[row]}: {msa.describe(a.blocks[row][index])}")

    def _columns_dragged(self, first, last):
        a, row = self.alignment, self.open_row()
        if row is not None:
            self.own = True
            try:
                # the bases under the columns (an inverted block runs backwards: its last column holds the lowest one); only gaps: a caret
                ps = [p for p in a.positions[row][first:last + 1] if p >= 0] if a.positions is not None else []
                ends = (min(ps), max(ps) + 1) if ps else [a.position(row, c) for c in (first, last + 1)]
                self.editor.select(min(ends), max(ends))
            finally:
                self.own = False

    def _selection_changed(self):
        """Mark the columns of the bases selected in the open sequence (not when this view made the selection)."""
        row, ed = self.open_row(), self.editor
        if self.own or row is None:
            return
        a = self.alignment
        if ed.end > ed.start and ed.end <= len(a.rows[row].replace(msa.GAP, "")):
            first, last = a.column_of(row, ed.start), a.column_of(row, ed.end - 1)
        else:
            first = last = a.column_of(row, ed.start) if ed.start < len(a.rows[row].replace(msa.GAP, "")) else None
        self.canvas.mark(first, last)
        if first is not None:
            self.canvas.ensure_visible(first)
