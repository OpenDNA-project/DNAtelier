"""How a domain bar is drawn, in the sequence view and in the Protein view's Domains track: a dashed outline in the colour of its source,
no fill (so it is told from a regular feature, whose bars are filled), the name inside in the view's own text colour (readable on a light
and on a dark theme)."""
from PySide6.QtCore import Qt
from PySide6.QtGui import QFontMetricsF, QPainter, QPen


def paint(p, r, color, text, label, font):
    """One bar (the piece of a domain in one row) in rectangle `r`: `color` the source's, `text` the view's text colour, `label` its name."""
    p.save()
    p.setRenderHint(QPainter.Antialiasing, True)
    p.setFont(font)
    pen = QPen(color, 1.5)
    pen.setDashPattern([5 / 1.5, 3 / 1.5])   # (in units of the pen's width: 5 px dash, 3 px gap)
    p.setPen(pen)
    p.setBrush(Qt.NoBrush)
    p.drawRoundedRect(r.adjusted(0.75, 0.75, -0.75, -0.75), 2, 2)
    inside = r.adjusted(2, 0, -2, 0)
    if inside.width() > 12:
        p.setPen(text)
        p.drawText(inside, Qt.AlignCenter, QFontMetricsF(font).elidedText(label, Qt.ElideRight, inside.width()))
    p.restore()
