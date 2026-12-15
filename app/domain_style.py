"""TEMPORARY display trial: three ways to draw a written domain so it does not look like a regular feature, chosen by the environment
variable DNATELIER_DOMAIN_STYLE = B | C | D (unset: the normal drawing). Read only by the drawing code (sequence_view, protein_tracks); no
setting, no documentation: the owner picks one and the rest of this file goes.

B: a dashed outline (1.5 px, dash 5 / 3) in the source colour, no fill, the label inside.
C: diagonal hatch (45 degrees, 2 px stripes every 6 px, the source colour at about 55 %) with a 1 px solid outline; the label on a small opaque pill.
D: a full-radius pill tinted with the source colour, a 1 px outline, a tick per codon along its bottom edge when codons are 4 px or wider,
   and the amino acid range in the label.
"""
import os

from PySide6.QtCore import QPointF, QRectF, Qt
from PySide6.QtGui import QColor, QFontMetricsF, QPainter, QPen

from domains import DOMAIN_KEY, parse_qualifier


def style():
    """"B", "C" or "D" when the trial is on, else "" (read at each drawing: the variable may be set after the start)."""
    value = os.environ.get("DNATELIER_DOMAIN_STYLE", "").strip().upper()
    return value if value in ("B", "C", "D") else ""


def range_of(f):
    """(first, last) amino acid a domain feature says, or None."""
    said = parse_qualifier(next((v for k, v in f.qualifiers if k == DOMAIN_KEY), None))
    return (said["start"], said["end"]) if said else None


def _mix(color, base, share):
    """`color` over `base` at `share` (0..1), opaque."""
    return QColor(*(round(c * share + b * (1 - share)) for c, b in zip(color.getRgb()[:3], base.getRgb()[:3])))


def paint(p, r, color, text, base, label, trial, font, codon=0.0, aa=None):
    """One bar (the piece of a domain in one row) in rectangle `r`: `color` the source's, `text` and `base` the view's text and background
    colours (so the label reads on a light and on a dark theme), `label` its name, `codon` the width of one codon in px (for D's ticks),
    `aa` (first, last) the amino acids (D shows them in the label)."""
    p.save()
    p.setRenderHint(QPainter.Antialiasing, True)
    p.setFont(font)
    fm = QFontMetricsF(font)
    inside = r.adjusted(2, 0, -2, 0)
    if trial == "B":
        pen = QPen(color, 1.5)
        pen.setDashPattern([5 / 1.5, 3 / 1.5])   # (in units of the pen's width: 5 px dash, 3 px gap)
        p.setPen(pen)
        p.setBrush(Qt.NoBrush)
        p.drawRoundedRect(r.adjusted(0.75, 0.75, -0.75, -0.75), 2, 2)
        p.setPen(text)
        if inside.width() > 12:
            p.drawText(inside, Qt.AlignCenter, fm.elidedText(label, Qt.ElideRight, inside.width()))
    elif trial == "C":
        p.setPen(Qt.NoPen)
        p.setBrush(Qt.NoBrush)
        p.save()
        p.setClipRect(r)
        stripes = QColor(color)
        stripes.setAlphaF(0.55)
        p.setPen(QPen(stripes, 2))
        x = r.left() - r.height()
        while x < r.right():
            p.drawLine(QPointF(x, r.bottom()), QPointF(x + r.height(), r.top()))   # 45 degrees
            x += 6
        p.restore()
        p.setPen(QPen(color, 1))
        p.setBrush(Qt.NoBrush)
        p.drawRect(r.adjusted(0.5, 0.5, -0.5, -0.5))
        if inside.width() > 12:
            shown = fm.elidedText(label, Qt.ElideRight, inside.width() - 8)
            pill = QRectF(0, 0, fm.horizontalAdvance(shown) + 8, r.height() - 4)
            pill.moveCenter(r.center())
            fill = QColor(base)
            fill.setAlpha(235)
            p.setPen(Qt.NoPen)
            p.setBrush(fill)
            p.drawRoundedRect(pill, pill.height() / 2, pill.height() / 2)
            p.setPen(text)
            p.drawText(pill, Qt.AlignCenter, shown)
    else:   # D
        radius = r.height() / 2
        p.setPen(QPen(color, 1))
        p.setBrush(_mix(color, base, 0.22))
        p.drawRoundedRect(r.adjusted(0.5, 0.5, -0.5, -0.5), radius, radius)
        if codon >= 4:
            p.setPen(QPen(color, 1))
            x = r.left() + radius
            while x < r.right() - radius:
                p.drawLine(QPointF(x, r.bottom() - 4), QPointF(x, r.bottom() - 1.5))
                x += codon
        p.setPen(text)
        if inside.width() > 12:
            words = f"{label} · aa {aa[0]}-{aa[1]}" if aa else label
            p.drawText(inside.adjusted(radius / 2, 0, -radius / 2, -2), Qt.AlignCenter, fm.elidedText(words, Qt.ElideRight, inside.width() - radius))
    p.restore()
