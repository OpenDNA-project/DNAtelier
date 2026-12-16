"""What the 3D view of the Protein panel draws, decided without a window: `scene(model, state)` takes a structure.Model and the view's
State (style, colouring, highlight, switches) and gives the parts to draw, each with its colour, in the model's coordinates. The canvas
(structure_view.py) only turns, projects and paints them, so every display rule here is tested below the window.

Styles: Cartoon (flat ribbons on helices, arrow-headed flat strands, a thin tube elsewhere: the secondary structure of
structure.secondary, the ribbons turned by the backbone's C=O), Tube (thick in helices, medium in strands), Lines (the backbone as a thin
line), Sticks, Ball-and-stick, Spacefill (every atom). Ligands are always ball-and-stick, an ion one sphere. The highlight is a recolour:
what is highlighted keeps its colouring, the rest turns GREY; no width changes.
"""
import colorsys
import math
import re
from dataclasses import dataclass, field

import structure

STYLES = ["Cartoon", "Tube", "Lines", "Sticks", "Ball-and-stick", "Spacefill"]
ATOM_STYLES = {"Sticks", "Ball-and-stick", "Spacefill"}
COLOURINGS = ["Confidence", "Rainbow", "Chain", "Secondary structure", "B-factor", "Property", "Hydrophobicity", "Size", "Charge",
              "Single colour"]
GREY = "#D4D6D9"                            # what is not highlighted
STEPS = 4                                   # spline points per residue
WIDTH = {"H": 1.7, "E": 1.3, "-": 0.55}     # Tube: its width (Å) in helices, strands and the rest
NUCLEIC_WIDTH = 0.9                         # Å: the tube through the phosphorus of DNA and RNA
COIL, HELIX, STRAND, ARROW = 0.5, 1.3, 1.0, 1.6   # Cartoon: the coil's width, the half-widths of helix and strand ribbons, of an arrow's base
SS_COLOURS = {"H": "#D6457A", "E": "#E8B62C", "-": "#9AA0A6"}
CHAIN_COLOURS = ["#4E79A7", "#F28E2B", "#59A14F", "#B07AA1", "#76B7B2", "#EDC948", "#FF9DA7", "#9C755F"]
ELEMENT_COLOURS = {"N": "#3050F8", "O": "#E03030", "S": "#D8B020", "P": "#FF8000", "FE": "#C06030", "SE": "#D8A020"}
LIGAND_CARBON, ION, WATER = "#5FAE57", "#9C9CC8", "#E03030"
VDW = {"H": 1.1, "C": 1.7, "N": 1.55, "O": 1.52, "S": 1.8, "P": 1.8, "SE": 1.9}   # Å (Bondi); others 1.7
# Colours by the kind of amino acid: the tracks under the letters of the Protein panel use them too (protein_tracks.py).
KYTE_DOOLITTLE = {"I": 4.5, "V": 4.2, "L": 3.8, "F": 2.8, "C": 2.5, "M": 1.9, "A": 1.8, "G": -0.4, "T": -0.7, "S": -0.8, "W": -0.9,
                  "Y": -1.3, "P": -1.6, "H": -3.2, "E": -3.5, "Q": -3.5, "D": -3.5, "N": -3.5, "K": -3.9, "R": -4.5}
VOLUME = {"G": 60.1, "A": 88.6, "S": 89.0, "C": 108.5, "D": 111.1, "P": 112.7, "N": 114.1, "T": 116.1, "E": 138.4, "V": 140.0,
          "Q": 143.8, "H": 153.2, "M": 162.9, "I": 166.7, "L": 166.7, "K": 168.6, "R": 173.4, "F": 189.9, "Y": 193.6, "W": 227.8}   # Å³, Zamyatnin 1972
PROPERTY = {**dict.fromkeys("ILVAM", "#FFAFAF"), **dict.fromkeys("FWY", "#FFC800"), **dict.fromkeys("KRH", "#7B7BFF"),
            **dict.fromkeys("DE", "#FF5050"), **dict.fromkeys("STNQ", "#50E050"), **dict.fromkeys("PG", "#FF70FF"), "C": "#FFFF00"}   # Zappo
CHARGE = {"K": "#6C8EF5", "R": "#6C8EF5", "H": "#B4C7F9", "D": "#F07070", "E": "#F07070"}
AA_SCHEMES = {   # name -> what the colours mean (the tooltips)
    "Property": "Zappo colours: aliphatic (ILVAM) salmon, aromatic (FWY) orange, positive (KRH) blue, negative (DE) red, "
                "polar (STNQ) green, P and G pink, C yellow.",
    "Hydrophobicity": "Kyte-Doolittle scale: hydrophobic red (I, V, L), hydrophilic blue (R, K, D, E), in between white.",
    "Size": "Volume of the side chain (Zamyatnin): small pale (G, A, S), large brown (W, Y, F).",
    "Charge": "At pH 7: positive blue (K, R; H pale), negative red (D, E), the others uncoloured.",
}
TIPS = {"Confidence": "pLDDT of the prediction, as AlphaFold DB colours it (rainbow for an experimental structure).",
        "Rainbow": "Blue at the first residue to red at the last.", "Chain": "One colour per chain.",
        "Secondary structure": "Helices pink, strands yellow, the rest grey.",
        "B-factor": "Blue where the atoms hold still, red where they move (or are poorly resolved): lowest to highest of this structure.",
        "Single colour": "One colour for everything, picked in the menu.", **AA_SCHEMES}
LABEL_MOST = 30   # past this many residue labels, only the first and last of each run


@dataclass
class State:
    style: str = "Cartoon"
    colouring: str = "Rainbow"
    plddt: bool = False                   # the B-factors are pLDDT (Confidence colours by them)
    single: str = "#7EA6E0"               # Single colour
    highlight: frozenset = frozenset()    # indices in model.residues: both selections (the protein's and the 3D-only one)
    ligands_lit: frozenset = frozenset()  # keys of the ligands highlighted
    side_chains: bool = False
    by_element: bool = True
    labels: bool = False
    water: bool = False
    hidden: frozenset = frozenset()       # chains and ligand keys not drawn
    partners: frozenset = frozenset()     # the partner chains: their labels name the chain
    atom_limit: int = 30000


@dataclass
class Scene:
    trace: dict = field(default_factory=dict)    # index in model.residues -> its colour (each residue drawn)
    pieces: list = field(default_factory=list)   # what to paint, each ending with (colour, owner): owner a residue index or a molecule key
    #   ("tube", a, b, width, ...), ("ribbon", (four corners), normal, ...), ("line", a, b, ...), ("stick", a, b, width, ...), ("ball", xyz, radius, ...)
    atoms: list = field(default_factory=list)    # [(residue index, name, element, xyz, colour)] of the residues' atoms drawn
    labels: list = field(default_factory=list)   # [(xyz, text)]
    warning: str = ""


def _hex(rgb):
    return "#%02x%02x%02x" % tuple(round(c * 255) for c in rgb)


def _mix(a, b, t):
    a, b = (tuple(int(c[i:i + 2], 16) / 255 for i in (1, 3, 5)) for c in (a, b))
    return _hex(x + (y - x) * t for x, y in zip(a, b))


def aa_colour(scheme, aa):
    """The colour (#rrggbb) of the amino acid `aa` in `scheme` (a key of AA_SCHEMES), or None (no colour: X, a stop, an uncharged one)."""
    if scheme == "Property":
        return PROPERTY.get(aa)
    if scheme == "Charge":
        return CHARGE.get(aa)
    if scheme == "Hydrophobicity" and aa in KYTE_DOOLITTLE:
        t = (KYTE_DOOLITTLE[aa] + 4.5) / 9
        return _mix("#5B9BE0", "#FFFFFF", t * 2) if t < 0.5 else _mix("#FFFFFF", "#E8544E", t * 2 - 1)
    if scheme == "Size" and aa in VOLUME:
        return _mix("#FFF6D5", "#A0581C", (VOLUME[aa] - 60.1) / (227.8 - 60.1))
    return None


def _colours(model, state):
    """[colour] of each residue in the state's colouring (before the highlight)."""
    res, n = model.residues, len(model.residues)
    mode = "Rainbow" if state.colouring == "Confidence" and not state.plddt else state.colouring
    if mode == "Confidence":
        return [next((c for lo, c, _ in structure.PLDDT_BANDS if r.b >= lo), structure.PLDDT_BANDS[-1][1]) for r in res]
    if mode == "Chain":
        chains = list(dict.fromkeys(r.chain for r in res))
        return [CHAIN_COLOURS[chains.index(r.chain) % len(CHAIN_COLOURS)] for r in res]
    if mode == "Secondary structure":
        return [SS_COLOURS[r.ss] for r in res]
    if mode == "B-factor":
        lo, hi = min((r.b for r in res), default=0), max((r.b for r in res), default=0)
        t = [(r.b - lo) / (hi - lo) if hi > lo else 0.5 for r in res]
        return [_mix("#2C7BB6", "#FFFFFF", x * 2) if x < 0.5 else _mix("#FFFFFF", "#D7191C", x * 2 - 1) for x in t]
    if mode in AA_SCHEMES:
        return [(aa_colour(mode, r.aa) if r.kind == "protein" else None) or "#C8C8C8" for r in res]
    if mode == "Single colour":
        return [state.single if re.fullmatch("#[0-9A-Fa-f]{6}", state.single or "") else State.single] * n
    return [_hex(colorsys.hsv_to_rgb(0.7 * (1 - k / max(n - 1, 1)), 0.7, 0.92)) for k in range(n)]   # blue (N) to red (C)


# ---- the backbone's path ------------------------------------------------------------------------------------------------------
def _spline(points):
    """Catmull-Rom points through `points` (STEPS per gap) and, for each, its place u along them (1.5: half way from the second to the third)."""
    if len(points) == 1:
        return list(points), [0.0]
    out, u = [], []
    for i in range(len(points) - 1):
        p0, p1, p2 = points[max(i - 1, 0)], points[i], points[i + 1]
        p3 = points[min(i + 2, len(points) - 1)]
        for s in range(STEPS):
            t = s / STEPS
            t2, t3 = t * t, t * t * t
            out.append(tuple(0.5 * (2 * b + (c - a) * t + (2 * a - 5 * b + 4 * c - d) * t2 + (3 * b - a - 3 * c + d) * t3)
                             for a, b, c, d in zip(p0, p1, p2, p3)))
            u.append(i + t)
    out.append(points[-1])
    u.append(len(points) - 1.0)
    return out, u


def _sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def _unit(v):
    n = math.sqrt(sum(c * c for c in v))
    return tuple(c / n for c in v) if n > 1e-9 else None


def _cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def _flat(v, t):
    """`v` with its part along the unit vector `t` taken out, made unit (None if nothing is left)."""
    d = sum(a * b for a, b in zip(v, t))
    return _unit(tuple(a - d * b for a, b in zip(v, t)))


def paths(model):
    """[(points, u, run, sides)] of each run of bonded residues (structure.segments): the spline through their alpha carbons
    (phosphorus), each point's place u along the run, the residue indices, and at each point the unit vector across a ribbon (from
    the C=O of the residues, which a ribbon lies along). Computed once per model."""
    if getattr(model, "_paths", None) is None:
        out = []
        for run in structure.segments(model.residues):
            cas = [model.residues[k].ca for k in run]
            pts, u = _spline(cas)
            sides, last = [], None
            for n, k in enumerate(run):   # one per residue
                tangent = _unit(_sub(cas[min(n + 1, len(run) - 1)], cas[max(n - 1, 0)])) or (1.0, 0.0, 0.0)
                o = next((xyz for name, _, xyz in model.residues[k].atoms if name == "O"), None)
                side = o and _flat(_sub(o, cas[n]), tangent)
                if side is None and 0 < n < len(run) - 1:   # no oxygen (an alpha-carbon model): towards the bend
                    side = _flat(_sub(_sub(cas[n - 1], cas[n]), _sub(cas[n], cas[n + 1])), tangent)
                side = side or last or _flat((0.0, 0.0, 1.0), tangent) or (0.0, 1.0, 0.0)
                if last and sum(a * b for a, b in zip(side, last)) < 0:   # a strand's C=O alternate sides: keep the ribbon from twisting
                    side = tuple(-c for c in side)
                sides.append(last := side)
            across = []
            for j, p in enumerate(pts):
                i = min(int(u[j]), len(run) - 1)
                t, nxt = u[j] - i, sides[min(i + 1, len(run) - 1)]
                tangent = _unit(_sub(pts[min(j + 1, len(pts) - 1)], pts[max(j - 1, 0)])) or (1.0, 0.0, 0.0)
                across.append(_flat(tuple(a + (b - a) * t for a, b in zip(sides[i], nxt)), tangent) or sides[i])
            out.append((pts, u, run, across))
        model._paths = out
    return model._paths


def _stretches(model, run):
    """{ss: [(first, last)]} of the helices and strands of `run`, as places along it."""
    out, n = {"H": [], "E": []}, 0
    while n < len(run):
        ss, end = model.residues[run[n]].ss, n
        while end + 1 < len(run) and model.residues[run[end + 1]].ss == ss:
            end += 1
        if ss in out:
            out[ss].append((n, end))
        n = end + 1
    return out


def _cartoon(model, pts, u, run, across, colour, pieces):
    """Ribbons over the helices and strands of one run (a strand ends in an arrow), a thin tube elsewhere."""
    stretches = _stretches(model, run) if model.residues[run[0]].kind == "protein" else {"H": [], "E": []}

    def half(x):
        """The half-width of the ribbon at place `x`, or None off a ribbon."""
        for a, b in stretches["H"]:
            if a - 0.5 <= x <= b + 0.5:
                return HELIX
        for a, b in stretches["E"]:
            if b - 1 <= x <= b and b > a:
                return ARROW * (b - x)
            if a - 0.5 <= x <= b:
                return STRAND
        return None
    for j in range(len(pts) - 1):
        k = run[min(int(u[j] + 0.5), len(run) - 1)]   # the residue nearest the link's start
        ha, hb = half(u[j]), half(u[j + 1])
        if ha is not None and hb is not None:
            a, b, sa, sb = pts[j], pts[j + 1], across[j], across[j + 1]
            quad = (tuple(p + s * ha for p, s in zip(a, sa)), tuple(p + s * hb for p, s in zip(b, sb)),
                    tuple(p - s * hb for p, s in zip(b, sb)), tuple(p - s * ha for p, s in zip(a, sa)))
            normal = _unit(_cross(_sub(b, a), sa)) or (0.0, 0.0, 1.0)
            pieces.append(("ribbon", quad, normal, colour[k], k))
        else:
            width = COIL if model.residues[k].kind == "protein" else NUCLEIC_WIDTH
            pieces.append(("tube", pts[j], pts[j + 1], width, colour[k], k))


def _bonds(model, k):
    """[(i, j)] of the bonded atoms of residue `k`, with (i, None, xyz) for its bond to the next residue (C-N, O3'-P). Once per model."""
    cache = model.__dict__.setdefault("_bonds", {})
    if k not in cache:
        r = model.residues[k]
        found = structure.bonds_of(r.atoms)
        nxt = model.residues[k + 1] if k + 1 < len(model.residues) else None
        if nxt is not None and nxt.chain == r.chain:
            for a, b in (("C", "N"), ("O3'", "P")):
                i = next((n for n, at in enumerate(r.atoms) if at[0] == a), None)
                xyz = next((at[2] for at in nxt.atoms if at[0] == b), None)
                if i is not None and xyz and math.dist(r.atoms[i][2], xyz) <= structure.BOND:
                    found.append((i, None, xyz))
        cache[k] = found
    return cache[k]


def _atom_colour(element, base, state):
    return ELEMENT_COLOURS.get(element, base) if state.by_element and element not in ("C", "H") else base


def _ball_and_stick(atoms, colours, bonds, stick, ball, owner, pieces):
    """Sticks between bonded atoms (each half in its atom's colour) and a ball on each atom."""
    for i, j, *far in bonds:
        a, b = atoms[i][2], far[0] if j is None else atoms[j][2]
        mid = tuple((x + y) / 2 for x, y in zip(a, b))
        pieces.append(("stick", a, mid, stick, colours[i], owner))
        if j is not None:
            pieces.append(("stick", mid, b, stick, colours[j], owner))
    for (_, element, xyz), c in zip(atoms, colours):
        pieces.append(("ball", xyz, ball if ball else VDW.get(element, 1.7), c, owner))


def scene(model, state):
    """The Scene of `model` (a structure.Model) as `state` (a State) asks."""
    out = Scene()
    lit = bool(state.highlight or state.ligands_lit)
    base = _colours(model, state)
    colour = {k: base[k] if not lit or k in state.highlight else GREY
              for k, r in enumerate(model.residues) if r.chain not in state.hidden}
    out.trace = colour
    atoms_style = state.style in ATOM_STYLES
    if not atoms_style:
        for pts, u, run, across in paths(model):
            if model.residues[run[0]].chain in state.hidden:
                continue
            if state.style == "Cartoon":
                _cartoon(model, pts, u, run, across, colour, out.pieces)
                continue
            for j in range(len(pts) - 1):
                k = run[min(int(u[j] + 0.5), len(run) - 1)]
                if state.style == "Lines":
                    out.pieces.append(("line", pts[j], pts[j + 1], colour[k], k))
                else:
                    r = model.residues[k]
                    out.pieces.append(("tube", pts[j], pts[j + 1], WIDTH[r.ss] if r.kind == "protein" else NUCLEIC_WIDTH, colour[k], k))
    with_atoms = colour if atoms_style else (state.highlight & colour.keys() if state.side_chains else ())
    stick, ball = {"Sticks": (0.3, 0.15), "Ball-and-stick": (0.2, 0.4), "Spacefill": (None, None)}.get(state.style, (0.25, 0.25))
    for k in sorted(with_atoms):
        atoms = model.residues[k].atoms
        colours = [_atom_colour(el, colour[k], state) if colour[k] != GREY else GREY for _, el, _ in atoms]
        out.atoms += [(k, name, el, xyz, c) for (name, el, xyz), c in zip(atoms, colours)]
        _ball_and_stick(atoms, colours, _bonds(model, k) if stick else [], stick, ball, k, out.pieces)
    if atoms_style and len(out.atoms) > state.atom_limit:
        out.warning = (f"{len(out.atoms):,} atoms drawn, past the limit of {state.atom_limit:,} (Settings > Protein): "
                       "turning will be slow. Cartoon, Tube or Lines turn faster.")
    for m in model.ligands + (model.water if state.water else []):
        if m.key in state.hidden:
            continue
        grey = lit and m.key not in state.ligands_lit
        if m.name in structure.WATER:
            colours = [WATER]
        elif len(m.atoms) == 1:
            colours = [ELEMENT_COLOURS.get(m.atoms[0][1], ION)]
        else:
            colours = [_atom_colour(el, LIGAND_CARBON, state) if el != "C" else LIGAND_CARBON for _, el, _ in m.atoms]
        colours = [GREY] * len(colours) if grey else colours
        if m.name in structure.WATER:
            out.pieces.append(("ball", m.atoms[0][2], 0.35, colours[0], m.key))
        elif len(m.atoms) == 1:
            out.pieces.append(("ball", m.atoms[0][2], 1.0, colours[0], m.key))
        else:
            _ball_and_stick(m.atoms, colours, m.bonds, 0.2, 0.4, m.key, out.pieces)
    if state.labels:
        out.labels = _labels(model, state, colour)
    return out


def _labels(model, state, shown):
    """[(xyz, text)]: "K42" on each highlighted residue ("B:K42" in a partner chain), the key of each highlighted ligand; past
    LABEL_MOST residues, only the first and last residue of each run."""
    picked = sorted(k for k in state.highlight if k in shown)
    if len(picked) > LABEL_MOST:
        res = model.residues
        follows = lambda a, b: b == a + 1 and res[a].chain == res[b].chain
        picked = [k for n, k in enumerate(picked)
                  if not (n and follows(picked[n - 1], k)) or not (n + 1 < len(picked) and follows(k, picked[n + 1]))]
    out = []
    for k in picked:
        r = model.residues[k]
        out.append((r.ca, (f"{r.chain}:" if r.chain in state.partners else "") + f"{r.aa}{r.number}"))
    for m in model.ligands:
        if m.key in state.ligands_lit and m.key not in state.hidden:
            out.append((tuple(sum(a[2][n] for a in m.atoms) / len(m.atoms) for n in range(3)), m.key))
    return out
