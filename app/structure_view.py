"""The 3D view of the Protein panel: the structure of the protein shown, drawn here (no browser), with the selection highlighted and a
click on a residue of the protein selecting its codons.

What is drawn, and in which colour, is decided by structure_scene.scene (a pure function of the model and the view's state); this
canvas only turns, projects and paints it, far parts first and fogged, with QPainter, so it needs no OpenGL (it runs in the offscreen
tests and on any graphics driver).
shortcut: QPainter redraws everything on each frame; past ~10 000 residues (sooner with every atom) turning gets slow, move to
QOpenGLWidget if that matters.

The toolbar along the bottom edge: Style ▾, Colouring ▾ | Side chains, Labels, By element | Measure ▾ | Fit, Background ▾ | Save image ▾.
Two selections are highlighted together: the protein's (the file's selection, its codons) and the 3D-only one of the Protein panel
(residues of partner chains, ligands), which never leaves the panel.

Mouse: drag to turn, right or middle drag to move, wheel to zoom, double-click to fit, click a residue to select it (Shift: up to
it; a partner chain's residue or a ligand: the 3D-only selection, Shift adds), click empty space to clear the 3D-only selection, hover
for a name. Keys: arrows turn, + and - zoom, Home or F fits, Esc clears the 3D-only selection, S side chains, L labels, E by element,
M measure.
"""
import math
from html import escape

from PySide6.QtCore import QEvent, QPointF, QSize, Qt, Signal
from PySide6.QtGui import QActionGroup, QColor, QIcon, QLinearGradient, QPainter, QPainterPath, QPalette, QPen, QPixmap, QPolygonF, QRadialGradient
from PySide6.QtWidgets import (
    QApplication, QColorDialog, QFileDialog, QGridLayout, QHBoxLayout, QLabel, QListWidget, QListWidgetItem, QMenu, QSizePolicy, QToolButton,
    QToolTip, QVBoxLayout, QWidget,
)

import icons
import storage
import structure
import tool_settings
from structure_scene import CHAIN_COLOURS, COLOURINGS, STYLES, TIPS, State, scene

TOOL = "3D view"
tool_settings.register(TOOL, [
    tool_settings.Param("style", "3D view: style", "Cartoon", choices=STYLES,
                        tip="How a structure opens in the 3D view of the Protein panel. Also the view's Style button: each follows the other."),
    tool_settings.Param("colouring", "3D view: colouring", "Confidence", choices=COLOURINGS,
                        tip="What the colours of the 3D view mean when a structure opens (Confidence is Rainbow for an experimental "
                            "structure). Also the view's Colouring button."),
    tool_settings.Param("single", "3D view: single colour", "#7EA6E0", tip="The colour of the Single colour colouring (#rrggbb)."),
    tool_settings.Param("by_element", "3D view: atoms by element", True,
                        tip="Nitrogen, oxygen and sulphur atoms in their element's colour; carbons keep the colouring."),
    tool_settings.Param("radius", "Binding site radius", 5.0, 1.0, 15.0, 0.5, " Å",
                        tip="Select the residues around a ligand takes those with an atom this close to one of its atoms."),
    tool_settings.Param("atom_limit", "3D view: atoms before a warning", 30000, 1000, 2000000, 1000,
                        tip="Sticks, Ball-and-stick and Spacefill still draw past this many atoms, with a line in the status bar "
                            "saying turning will be slow."),
])
tool_settings.PAGE_OF[TOOL] = "Protein"
PICK_RADIUS = 10                            # px
FOG_STEPS = 48                              # shades of the fog from back to front
BACKGROUNDS = {"theme": "Follow the theme", "white": "White", "black": "Black"}


def _matmul(a, b):
    return [[sum(a[i][k] * b[k][j] for k in range(3)) for j in range(3)] for i in range(3)]


def _orthonormal(m):
    """The rotation `m` with the rounding drift of many small turns taken out (Gram-Schmidt on its rows)."""
    x = m[0]
    n = math.sqrt(sum(c * c for c in x))
    x = [c / n for c in x]
    y = m[1]
    d = sum(a * b for a, b in zip(x, y))
    y = [b - d * a for a, b in zip(x, y)]
    n = math.sqrt(sum(c * c for c in y))
    y = [c / n for c in y]
    return [x, y, [x[1] * y[2] - x[2] * y[1], x[2] * y[0] - x[0] * y[2], x[0] * y[1] - x[1] * y[0]]]


def remembered(key, default):
    """A switch of the 3D view as the interface last left it (window.ini)."""
    value = storage.window_state(TOOL).value(key, default)
    return value if isinstance(default, str) else str(value).lower() in ("true", "1")


class StructureCanvas(QWidget):
    picked = Signal(int, bool)        # index in the protein, Shift held
    extra_picked = Signal(object, bool)   # a residue (index in residues) of a partner chain, or a ligand's key; Shift held
    cleared = Signal()                # Esc or a click on empty space: the 3D-only selection is cleared
    warned = Signal(str)              # the scene's warning ("" when none)
    measured = Signal()

    def __init__(self):
        super().__init__()
        self.setMinimumHeight(160)
        self.setMouseTracking(True)
        self.setFocusPolicy(Qt.StrongFocus)
        self.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Expanding)
        self.model, self.residues, self.to_model, self.to_protein, self.chains = None, [], {}, {}, []
        self.plddt, self.partners = False, []
        self.lit, self.extra, self.hidden = set(), set(), set()   # the protein's highlight (indices in residues), the 3D-only selection, chains and ligands hidden
        self.style, self.colouring = tool_settings.value(TOOL, "style"), tool_settings.value(TOOL, "colouring")
        self.side_chains, self.labels, self.water = remembered("side_chains", False), remembered("labels", False), remembered("water", False)
        self.background = remembered("background", "theme")
        self.measuring, self.measures, self.pending = False, [], None   # Measure: its pairs [(a, b)] and the first atom of the next one
        self.shortcuts = {}               # Qt key -> what it does (the toolbar's switches: see StructureView)
        self._scene, self._warning = None, ""
        self.centre, self.radius = (0.0, 0.0, 0.0), 1.0
        self.reset_view()

    # ---- the model ----------------------------------------------------------------------------------------------------------------
    def set_structure(self, found, protein):
        """Show `found` (a structure.Structure) for the amino acids `protein`."""
        self.model = structure.read_model(found.pdb)
        self.residues = self.model.residues
        self.plddt = found.plddt
        self.chains = list(dict.fromkeys(r.chain for r in self.residues))
        self.to_model = structure.residue_map(protein, self.residues)
        self.to_protein = {k: i for i, ks in self.to_model.items() for k in ks}
        self.partners = structure.partner_chains(self.model, self.to_model)
        self.hidden, self.lit, self.extra, self.measures, self.pending = set(), set(), set(), [], None
        cas = [r.ca for r in self.residues] or [a[2] for m in self.model.ligands for a in m.atoms] or [(0.0, 0.0, 0.0)]
        self.middle = tuple(sum(p[n] for p in cas) / len(cas) for n in range(3))
        # fit the folded part: a floppy tail (a signal peptide in a prediction, a tenth of the chain) would leave it tiny, so the
        # radius is that of 85 % of the backbone, plus a little
        far = sorted(math.dist(p, self.middle) for p in cas)
        self.radius = (1.15 * far[int(0.85 * (len(far) - 1))] if far else 1.0) or 1.0
        self.reset_view()
        self.changed()

    def state(self):
        return State(style=self.style, colouring=self.colouring, plddt=self.plddt, single=tool_settings.value(TOOL, "single"),
                     highlight=frozenset(self.lit | {k for k in self.extra if isinstance(k, int)}),
                     ligands_lit=frozenset(k for k in self.extra if isinstance(k, str)), side_chains=self.side_chains,
                     by_element=tool_settings.value(TOOL, "by_element"), labels=self.labels, water=self.water,
                     hidden=frozenset(self.hidden), partners=frozenset(self.partners), atom_limit=tool_settings.value(TOOL, "atom_limit"))

    def scene(self):
        """The scene drawn (worked out again after a change: see changed)."""
        if self._scene is None and self.model is not None:
            self._scene = scene(self.model, self.state())
            if self._scene.warning != self._warning:
                self._warning = self._scene.warning
                self.warned.emit(self._warning)
        return self._scene

    def changed(self):
        """The state changed: work the scene out again and draw it."""
        self._scene = None
        self.update()

    def set_highlight(self, indices, exact=None):
        """Highlight the residues of the protein at `indices` (on every copy of it), or the residues of the model `exact` (indices in
        `residues`: a binding site, on the one copy the ligand touches)."""
        wanted = set(exact) if exact is not None else {k for i in indices for k in self.to_model.get(i, ())}
        if len(wanted) == len(self.to_protein):   # the whole protein (its CDS is selected): nothing to point out
            wanted = set()
        if wanted != self.lit:
            self.lit = wanted
            self.changed()

    def set_extra(self, extra):
        """The 3D-only selection: indices in `residues` (partner chains) and ligand keys."""
        if set(extra) != self.extra:
            self.extra = set(extra)
            self.changed()

    def set_shown(self, key, shown):
        """Show or hide the chain or ligand `key`."""
        (self.hidden.discard if shown else self.hidden.add)(key)
        self.changed()

    def set_option(self, name, value):
        """Set `name` (style, colouring, side_chains, labels, water, background) and draw again; the switches are remembered."""
        setattr(self, name, value)
        if name in ("side_chains", "labels", "water", "background"):
            storage.window_state(TOOL).setValue(name, value)
        self.changed()

    def effective_colouring(self):
        return "Rainbow" if self.colouring == "Confidence" and not self.plddt else self.colouring

    # ---- the view -----------------------------------------------------------------------------------------------------------------
    def reset_view(self):
        self.rotation, self.zoom, self.pan = [[1, 0, 0], [0, 1, 0], [0, 0, 1]], 1.0, QPointF(0, 0)
        self.centre = getattr(self, "middle", (0.0, 0.0, 0.0))
        self.update()

    def centre_on(self, key):
        """Turn about the ligand `key` from now on, with it in the middle of the view."""
        m = next((m for m in self.model.ligands if m.key == key), None) if self.model else None
        if m:
            self.centre = m.centre
            self.pan = QPointF(0, 0)
            self.update()

    def turn(self, ax, ay):
        """Turn about the screen's horizontal axis by `ax` and its vertical axis by `ay` (radians)."""
        ca, sa, cb, sb = math.cos(ax), math.sin(ax), math.cos(ay), math.sin(ay)
        rx = [[1, 0, 0], [0, ca, -sa], [0, sa, ca]]
        ry = [[cb, 0, sb], [0, 1, 0], [-sb, 0, cb]]
        self.rotation = _orthonormal(_matmul(ry, _matmul(rx, self.rotation)))
        self.update()

    def scale(self):
        return 0.45 * min(self.width(), self.height()) / self.radius * self.zoom if self.model else 1.0

    def project(self, p, s=None):
        """Screen x, y and depth (larger is nearer) of the model point `p`."""
        (a, b, c), (d, e, f), (g, h, i) = self.rotation
        s = self.scale() if s is None else s
        x, y, z = (p[0] - self.centre[0], p[1] - self.centre[1], p[2] - self.centre[2])
        return (self.width() / 2 + self.pan.x() + s * (a * x + b * y + c * z),
                self.height() / 2 + self.pan.y() - s * (d * x + e * y + f * z), g * x + h * y + i * z)

    def _targets(self):
        """[(xyz, what)] of what a click can hit: the residues (their alpha carbon, and their atoms when drawn: what = index) and
        the ligands' atoms (what = key)."""
        sc, out = self.scene(), []
        out += [(r.ca, k) for k, r in enumerate(self.residues) if r.chain not in self.hidden]
        out += [(xyz, k) for k, _, _, xyz, _ in sc.atoms]
        out += [(a[2], m.key) for m in self.model.ligands if m.key not in self.hidden for a in m.atoms]
        if self.water:
            out += [(m.atoms[0][2], m.key) for m in self.model.water if m.key not in self.hidden]
        return out

    def target_at(self, pos):
        """(xyz, what) under `pos`, the nearest to the viewer, or None."""
        best = None
        for xyz, what in self._targets() if self.model else ():
            x, y, z = self.project(xyz)
            if (x - pos.x()) ** 2 + (y - pos.y()) ** 2 <= PICK_RADIUS ** 2 and (best is None or z > best[0]):
                best = (z, xyz, what)
        return best and best[1:]

    def background_colour(self):
        return {"white": QColor("white"), "black": QColor("black")}.get(self.background) or self.palette().color(QPalette.Base)

    def paintEvent(self, event):
        p = QPainter(self)
        self.paint(p)
        p.end()

    def paint(self, p):
        background = self.background_colour()
        p.fillRect(self.rect(), background)
        sc = self.scene()
        if sc is None:
            p.setPen(self.palette().color(QPalette.PlaceholderText))
            p.drawText(self.rect(), Qt.AlignCenter, "No structure")
            return
        p.setRenderHint(QPainter.Antialiasing)
        s, far = self.scale(), self.radius
        bg = (background.redF(), background.greenF(), background.blueF())
        fogged = {}
        (_, _, _), (_, _, _), (g, h, i) = self.rotation

        def fog(hex_colour, depth, light=1.0):
            """The colour mixed with the background as it gets further, times `light` (a ribbon seen edge-on is darker). Cached in
            steps fine enough not to be seen: coarse steps made a ribbon jump from one shade to the next while the view turned."""
            step = max(0, min(FOG_STEPS, int((depth + far) / (2 * far) * FOG_STEPS)))
            key = (hex_colour, step, round(light * 50))
            if key not in fogged:
                c = QColor(hex_colour)
                f = 0.35 + 0.65 * step / FOG_STEPS   # the farthest parts are 65 % background
                rgb = [min(1.0, a * key[2] / 50) for a in (c.redF(), c.greenF(), c.blueF())]
                c.setRgbF(*(f * a + (1 - f) * b for a, b in zip(rgb, bg)))
                fogged[key] = (c, c.lighter(150), c.darker(160))
            return fogged[key]

        items = []   # (depth, n, piece, projected points): drawn far to near
        for n, piece in enumerate(sc.pieces):
            kind = piece[0]
            if kind == "ribbon":
                seen = [self.project(q, s) for q in piece[1]]
            elif kind == "ball":
                seen = [self.project(piece[1], s)]
            else:
                seen = [self.project(piece[1], s), self.project(piece[2], s)]
            items.append((sum(q[2] for q in seen) / len(seen) + (0.01 if kind == "ball" else 0), n, piece, seen))
        items.sort(key=lambda item: (item[0], item[1]))
        for depth, _, piece, seen in items:
            kind, colour = piece[0], piece[-2]
            if kind == "tube":
                w = piece[3] * s
                (x1, y1, _), (x2, y2, _) = seen
                mid, light, dark = fog(colour, depth)
                # shaded across the tube, lit from the top left: dark edge, light band, colour, dark edge
                length = math.hypot(x2 - x1, y2 - y1) or 1.0
                nx, ny = (y1 - y2) / length * w / 2, (x2 - x1) / length * w / 2
                if nx + ny > 0:
                    nx, ny = -nx, -ny
                shade = QLinearGradient(x1 + nx, y1 + ny, x1 - nx, y1 - ny)
                shade.setColorAt(0, mid)
                shade.setColorAt(0.3, light)
                shade.setColorAt(0.65, mid)
                shade.setColorAt(1, dark)
                p.setPen(QPen(shade, max(w, 1.0), Qt.SolidLine, Qt.RoundCap))
                p.drawLine(QPointF(x1, y1), QPointF(x2, y2))
            elif kind == "ribbon":
                nz = abs(g * piece[2][0] + h * piece[2][1] + i * piece[2][2])   # facing the viewer: bright; edge-on: dark
                c = fog(colour, depth, 0.55 + 0.5 * nz)[0]
                p.setPen(QPen(c, 1.5, Qt.SolidLine, Qt.RoundCap, Qt.RoundJoin))   # (overlaps the next piece: no seam shows between them)
                p.setBrush(c)
                p.drawPolygon(QPolygonF([QPointF(q[0], q[1]) for q in seen]))
            elif kind == "line":
                p.setPen(QPen(fog(colour, depth)[0], 1.5, Qt.SolidLine, Qt.RoundCap))
                p.drawLine(QPointF(*seen[0][:2]), QPointF(*seen[1][:2]))
            elif kind == "stick":
                p.setPen(QPen(fog(colour, depth)[0], max(piece[3] * s, 1.0), Qt.SolidLine, Qt.RoundCap))
                p.drawLine(QPointF(*seen[0][:2]), QPointF(*seen[1][:2]))
            else:
                r = max(piece[2] * s, 1.0)
                mid, light, dark = fog(colour, depth)
                x, y = seen[0][:2]
                shade = QRadialGradient(x - r / 3, y - r / 3, r * 1.3)
                shade.setColorAt(0, light)
                shade.setColorAt(0.45, mid)
                shade.setColorAt(1, dark)
                p.setPen(Qt.NoPen)
                p.setBrush(shade)
                p.drawEllipse(QPointF(x, y), r, r)
        ink = QColor("white") if background.lightness() < 128 else QColor("black")
        for xyz, text in sc.labels:
            self._text(p, self.project(xyz, s), text, ink, background)
        dash = QPen(QColor("#E8B000"), 1.5, Qt.DashLine)
        for a, b in self.measures:
            pa, pb = self.project(a, s), self.project(b, s)
            p.setPen(dash)
            p.drawLine(QPointF(*pa[:2]), QPointF(*pb[:2]))
            self._text(p, ((pa[0] + pb[0]) / 2, (pa[1] + pb[1]) / 2), f"{math.dist(a, b):.2f} Å", ink, background)
        if self.pending:
            x, y, _ = self.project(self.pending, s)
            p.setPen(QPen(QColor("#E8B000"), 2))
            p.setBrush(Qt.NoBrush)
            p.drawEllipse(QPointF(x, y), 6, 6)

    def _text(self, p, at, text, ink, halo):
        """`text` beside the point `at`, with a halo of the background round its letters so it reads over anything."""
        path = QPainterPath()
        path.addText(at[0] + 5, at[1] - 5, self.font(), text)
        p.setPen(QPen(halo, 3))
        p.setBrush(Qt.NoBrush)
        p.drawPath(path)
        p.setPen(Qt.NoPen)
        p.setBrush(ink)
        p.drawPath(path)

    def image(self):
        """The view as a picture twice its size on screen (sharp when printed)."""
        pix = QPixmap(self.size() * 2)
        pix.setDevicePixelRatio(2)
        p = QPainter(pix)
        self.paint(p)
        p.end()
        return pix

    def clear_measures(self):
        self.measures, self.pending = [], None
        self.update()

    # ---- mouse and keys -----------------------------------------------------------------------------------------------------------
    def mousePressEvent(self, event):
        self.press = self.last = event.position()
        self.moved = False

    def mouseMoveEvent(self, event):
        pos = event.position()
        if event.buttons() == Qt.NoButton:
            hit = self.target_at(pos)
            if hit is None:
                QToolTip.hideText()
            else:
                QToolTip.showText(event.globalPosition().toPoint(), self.describe(hit[1]), self)
            return
        d = pos - self.last
        self.last = pos
        if (pos - self.press).manhattanLength() > 3:
            self.moved = True
        if event.buttons() & Qt.LeftButton:
            self.turn(d.y() * 0.01, d.x() * 0.01)
        else:
            self.pan += d
            self.update()

    def describe(self, what):
        """What the tooltip says about a residue (an index) or a molecule (a key)."""
        if isinstance(what, str):
            m = next((m for m in self.model.ligands + self.model.water if m.key == what), None)
            return what + (f" · {m.full.capitalize()}" if m and m.full else "")
        r, i = self.residues[what], self.to_protein.get(what)
        name = self.model.names.get(r.chain)
        return (f"{r.aa}{r.number} · chain {r.chain}" + (f" ({name.capitalize()})" if name and r.chain in self.partners else "")
                + (f" · pLDDT {r.b:.0f}" if self.plddt else "")
                + (f" · aa {i + 1} of the protein" if i is not None else " · partner chain" if r.chain in self.partners else " · not part of this protein"))

    def mouseReleaseEvent(self, event):
        if event.button() != Qt.LeftButton or self.moved or self.model is None:
            return
        hit = self.target_at(event.position())
        shift = bool(event.modifiers() & Qt.ShiftModifier)
        if self.measuring:
            if hit is not None:
                if self.pending is None:
                    self.pending = hit[0]
                else:
                    self.measures.append((self.pending, hit[0]))
                    self.pending = None
                    self.measured.emit()
                self.update()
        elif hit is None:
            self.cleared.emit()
        elif hit[1] in self.to_protein:
            self.picked.emit(self.to_protein[hit[1]], shift)
        elif not (isinstance(hit[1], str) and hit[1].split()[0] in structure.WATER):
            self.extra_picked.emit(hit[1], shift)

    def mouseDoubleClickEvent(self, event):
        self.reset_view()

    def wheelEvent(self, event):
        self.zoom = max(0.2, min(20.0, self.zoom * 1.0015 ** event.angleDelta().y()))
        self.update()

    def keyPressEvent(self, event):
        key, step = event.key(), 0.12
        turns = {Qt.Key_Up: (-step, 0), Qt.Key_Down: (step, 0), Qt.Key_Left: (0, -step), Qt.Key_Right: (0, step)}
        if key in turns:
            self.turn(*turns[key])
        elif key in (Qt.Key_Plus, Qt.Key_Equal, Qt.Key_Minus):
            self.zoom = max(0.2, min(20.0, self.zoom * (1.2 if key != Qt.Key_Minus else 1 / 1.2)))
            self.update()
        elif key in (Qt.Key_Home, Qt.Key_F):
            self.reset_view()
        elif key == Qt.Key_Escape:
            self.pending = None
            self.cleared.emit()
        elif key in self.shortcuts and not event.modifiers() & (Qt.ControlModifier | Qt.AltModifier):
            self.shortcuts[key]()
        else:
            super().keyPressEvent(event)


class StructureView(QWidget):
    """The canvas under what the database says about the structure (its name, then its fields two by two: source, entry with a link to
    its page, method, resolution, organism...), its chains to show or hide beside it, and the toolbar under it."""
    picked = Signal(int, bool)
    extra_picked = Signal(object, bool)
    cleared = Signal()
    closed = Signal()

    def __init__(self, closable=True):
        super().__init__()
        self.canvas = StructureCanvas()
        self.canvas.picked.connect(self.picked)
        self.canvas.extra_picked.connect(self.extra_picked)
        self.canvas.cleared.connect(self.cleared)
        self.canvas.warned.connect(self._warn)
        self.title = QLabel(wordWrap=True, textInteractionFlags=Qt.TextSelectableByMouse)
        self.title.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Preferred)
        font = self.title.font()
        font.setBold(True)
        self.title.setFont(font)
        close = QToolButton(text="✕", toolTip="Hide the 3D view", autoRaise=True, clicked=self._close)
        close.setVisible(closable)
        top = QHBoxLayout()
        top.setContentsMargins(0, 0, 0, 0)
        top.addWidget(self.title, 1)
        top.addWidget(close, 0, Qt.AlignTop)
        self.fields = QGridLayout()
        self.fields.setContentsMargins(0, 0, 0, 4)
        self.fields.setHorizontalSpacing(8)
        self.fields.setVerticalSpacing(1)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addLayout(top)
        layout.addLayout(self.fields)
        # the chains of the model, a click on a row shows or hides one (the ligands are in the Complex section of the Protein panel)
        self.parts = QListWidget(toolTip="Click to show or hide", selectionMode=QListWidget.NoSelection)
        self.parts.setSizePolicy(QSizePolicy.Preferred, QSizePolicy.Expanding)
        self.parts.setMaximumWidth(150)
        self.parts.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)   # long names are cut short (whole in the tooltip)
        self.parts.itemClicked.connect(self._toggle)
        middle = QHBoxLayout()
        middle.setContentsMargins(0, 0, 0, 0)
        middle.addWidget(self.canvas, 1)
        middle.addWidget(self.parts)
        layout.addLayout(middle, 1)
        layout.addLayout(self._toolbar())
        self.protein = None   # the amino acids shown
        self.shown_fields = {}   # field -> text, as shown
        tool_settings.notifier.changed.connect(self._setting_changed)

    # ---- the toolbar ----------------------------------------------------------------------------------------------------------------
    def _button(self, icon="", tip="", checkable=False, menu=None, text=""):
        b = QToolButton(toolTip=tip, checkable=checkable, autoRaise=True, text=text)
        b.setProperty("icon_name", icon)
        if menu is not None:
            b.setMenu(menu)
            b.setPopupMode(QToolButton.InstantPopup if text else QToolButton.MenuButtonPopup)
        if text:
            b.setToolButtonStyle(Qt.ToolButtonTextOnly)
        self.bar_buttons.append(b)
        return b

    def _choices(self, names, chosen, tip):
        """A menu of `names` (one checked) and its group."""
        menu, group = QMenu(self), QActionGroup(self)
        menu.setToolTipsVisible(True)
        for name in names:
            a = menu.addAction(name, lambda n=name: chosen(n))
            a.setData(name)
            a.setCheckable(True)
            a.setToolTip(tip.get(name, ""))
            group.addAction(a)
        return menu

    def _toolbar(self):
        self.bar_buttons = []
        c = self.canvas
        self.style_button = self._button(tip="How the chains are drawn (Settings > Protein: the style a structure opens with)",
                                         menu=self._choices(STYLES, self._style_chosen, {}), text=c.style)
        self.colour_menu = self._choices(COLOURINGS[:-1], self._colouring_chosen, TIPS)
        self.colour_menu.addSeparator()
        single = self.colour_menu.addAction("Single Colour…", self._pick_single)
        single.setToolTip(TIPS["Single colour"])
        single.setData("Single colour")
        single.setCheckable(True)
        self.colour_button = self._button(tip="What the colours mean", menu=self.colour_menu, text=c.colouring)
        self.side_button = self._button("side-chains", "Side chains: the atoms of the highlighted residues (S)", True)
        self.labels_button = self._button("labels", "Labels: name the highlighted residues and ligands (L)", True)
        self.element_button = self._button("element", "Atoms by element: N, O and S in their element's colour, carbons in the colouring (E)", True)
        self.side_button.toggled.connect(lambda on: self.canvas.set_option("side_chains", on))
        self.labels_button.toggled.connect(lambda on: self.canvas.set_option("labels", on))
        self.element_button.toggled.connect(self._element_chosen)
        measure_menu = QMenu(self)
        measure_menu.addAction("Clear Measurements", self.canvas.clear_measures)
        self.measure_button = self._button("measure", "Measure: click two atoms for the distance between them; a third click starts "
                                           "another pair (M)", True, measure_menu)
        self.measure_button.toggled.connect(self._measure)
        fit = self._button("fit", "Fit the whole structure in the view (F, Home, or a double-click)")
        fit.clicked.connect(self.canvas.reset_view)
        self.background_menu = QMenu(self)
        group = QActionGroup(self)
        for key, label in BACKGROUNDS.items():
            a = self.background_menu.addAction(label, lambda k=key: self._background(k))
            a.setCheckable(True)
            a.setChecked(key == c.background)
            a.setData(key)
            group.addAction(a)
        background = self._button("background", "Background: the theme's, white or black", menu=self.background_menu)
        background.setPopupMode(QToolButton.InstantPopup)
        image_menu = QMenu(self)
        image_menu.addAction("Save as PNG…", self.save_image_as)
        image_menu.addAction("Copy", self.copy_image)
        image = self._button("image", "Save the view as a PNG image twice its size, or copy it", menu=image_menu)
        image.setPopupMode(QToolButton.InstantPopup)
        c.shortcuts = {Qt.Key_S: self.side_button.toggle, Qt.Key_L: self.labels_button.toggle, Qt.Key_E: self.element_button.toggle,
                       Qt.Key_M: self.measure_button.toggle}
        row = QHBoxLayout()
        row.setContentsMargins(0, 2, 0, 0)
        row.setSpacing(2)
        groups = [[self.style_button, self.colour_button], [self.side_button, self.labels_button, self.element_button],
                  [self.measure_button], [fit, background], [image]]
        for n, group_ in enumerate(groups):
            if n:
                row.addSpacing(10)
            for b in group_:
                row.addWidget(b)
        row.addStretch(1)
        self._sync_bar()
        self._icons()
        return row

    def _icons(self):
        for b in self.bar_buttons:
            if b.property("icon_name"):
                b.setIcon(icons.toolbar_icon(b.property("icon_name"), self.palette()))
                b.setIconSize(QSize(18, 18))

    def changeEvent(self, event):
        super().changeEvent(event)
        if event.type() == QEvent.PaletteChange and getattr(self, "bar_buttons", None):   # a theme switch: the icons follow
            self._icons()

    def _sync_bar(self):
        """The buttons as the canvas and the settings are."""
        c = self.canvas
        self.style_button.setText(c.style)
        self.colour_button.setText(c.effective_colouring())
        for a in self.style_button.menu().actions():
            a.setChecked(a.text() == c.style)
        for a in self.colour_menu.actions():
            a.setChecked(a.data() == c.effective_colouring())
            if a.data() == "Confidence":
                a.setEnabled(c.plddt)
        self.colour_button.setToolTip("What the colours mean: " + TIPS.get(c.effective_colouring(), ""))
        for button, on in ((self.side_button, c.side_chains), (self.labels_button, c.labels),
                           (self.element_button, tool_settings.value(TOOL, "by_element"))):
            button.blockSignals(True)
            button.setChecked(on)
            button.blockSignals(False)

    def _remember(self, key, value):
        """A choice of the toolbar is the default from now on (Settings > Protein follows)."""
        if tool_settings.value(TOOL, key) != value:
            tool_settings.set_value(TOOL, key, value)
            tool_settings.notifier.changed.emit(TOOL)

    def _style_chosen(self, name):
        self.canvas.set_option("style", name)
        self._remember("style", name)
        self._sync_bar()

    def _colouring_chosen(self, name):
        self.canvas.set_option("colouring", name)
        self._remember("colouring", name)
        self._sync_bar()

    def _pick_single(self):
        colour = QColorDialog.getColor(QColor(tool_settings.value(TOOL, "single")), self, "Single colour")
        if colour.isValid():
            tool_settings.set_value(TOOL, "single", colour.name())
            tool_settings.notifier.changed.emit(TOOL)
            self._colouring_chosen("Single colour")

    def _element_chosen(self, on):
        self._remember("by_element", on)
        self.canvas.changed()

    def _measure(self, on):
        self.canvas.measuring = on
        self.canvas.pending = None
        self.canvas.setCursor(Qt.CrossCursor if on else Qt.ArrowCursor)
        self.canvas.update()

    def _background(self, key):
        self.canvas.set_option("background", key)

    def _setting_changed(self, tool):
        if tool == TOOL:   # the Settings page (or another 3D view) changed a default: this view follows
            self.canvas.style, self.canvas.colouring = tool_settings.value(TOOL, "style"), tool_settings.value(TOOL, "colouring")
            self.canvas.changed()
            self._sync_bar()

    def _warn(self, text):
        bar = getattr(self.window(), "statusBar", None)
        if text and callable(bar):
            bar().showMessage(text, 10000)

    def save_image(self, path):
        """Write the view as a PNG twice its size; True when written."""
        return self.canvas.image().save(path, "PNG")

    def save_image_as(self):
        path, _ = QFileDialog.getSaveFileName(self, "Save the 3D View as an Image", f"{self.title.text() or 'structure'}.png", "PNG image (*.png)")
        if path:
            self.save_image(path if path.lower().endswith(".png") else path + ".png")

    def copy_image(self):
        QApplication.clipboard().setPixmap(self.canvas.image())

    # ---- the structure ------------------------------------------------------------------------------------------------------------
    def set_structure(self, found, protein):
        self.protein = protein
        self.canvas.set_structure(found, protein)
        self.canvas.style, self.canvas.colouring = tool_settings.value(TOOL, "style"), tool_settings.value(TOOL, "colouring")
        self._sync_bar()
        info = dict(found.info)
        link = info.pop("Link", "")
        self.title.setText(info.pop("Protein", "") or (found.detail if not info else found.source))
        if not info:   # a structure cached before the fields existed: its one line says it all
            info = {"Source": found.source}
        mapped = len(self.canvas.to_model)
        if protein:   # (a file opened to look at has no protein to cover)
            info["In the model"] = f"{mapped:,} of {len(protein):,} aa" + (f" ({mapped / len(protein):.0%})" if mapped < len(protein) else "")
        self.shown_fields = info
        while self.fields.count():
            self.fields.takeAt(0).widget().deleteLater()
        muted = self.palette().color(QPalette.PlaceholderText).name()
        for n, (key, value) in enumerate(info.items()):
            name = QLabel(f"<span style='color:{muted}'>{escape(key)}</span>")
            text = escape(value)
            if key == "Entry" and link.startswith("https://"):
                text = f"<a href='{escape(link)}'>{text}</a>"   # opens the database's page in the browser
            shown = QLabel(text, openExternalLinks=True, toolTip=value,   # one line (the whole text in the tooltip if it is cut)
                           textInteractionFlags=Qt.TextBrowserInteraction | Qt.TextSelectableByMouse)
            shown.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Preferred)
            row, column = divmod(n, 2)
            self.fields.addWidget(name, row, column * 2, Qt.AlignRight | Qt.AlignTop)
            self.fields.addWidget(shown, row, column * 2 + 1, Qt.AlignLeft | Qt.AlignTop)   # (top: in line with its name)
        self.fields.setColumnStretch(1, 1)
        self.fields.setColumnStretch(3, 1)
        self.parts.clear()
        residues = self.canvas.residues
        for n, c in enumerate(self.canvas.chains):
            swatch = QPixmap(10, 10)
            swatch.fill(QColor(CHAIN_COLOURS[n % len(CHAIN_COLOURS)]))   # the colours of the "Chain" colouring
            count = sum(r.chain == c for r in residues)
            unit = "aa" if next(r for r in residues if r.chain == c).kind == "protein" else "nt"
            item = QListWidgetItem(QIcon(swatch), f"Chain {c} · {count:,} {unit}", self.parts)
            item.setToolTip(f"Chain {c}: click to show or hide")
            item.setData(Qt.UserRole, c)
            item.setFlags(Qt.ItemIsEnabled)   # not user-checkable: the click anywhere on the row toggles it (_toggle), once
            item.setCheckState(Qt.Checked)
        self.parts.setVisible(self.parts.count() > 1)   # one chain alone: nothing to choose

    def _toggle(self, item):
        shown = item.checkState() != Qt.Checked
        item.setCheckState(Qt.Checked if shown else Qt.Unchecked)
        self.canvas.set_shown(item.data(Qt.UserRole), shown)

    def set_highlight(self, indices, exact=None):
        self.canvas.set_highlight(indices, exact)

    def set_extra(self, extra):
        self.canvas.set_extra(extra)

    def _close(self):
        self.hide()
        self.closed.emit()
