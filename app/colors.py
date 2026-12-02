"""The colours the user can change: the standard colour of each annotation type (Tools → Settings → General → Colors, and the
Defaults tab of the colour picker, color_dialog.py), and the picker's own memory (its last tab, the recent custom colours).

The defaults are declared here and nowhere else; settings.ini holds only what the user changed, so "reset" forgets the saved value
and the default is never lost."""
from PySide6.QtGui import QColor

import tool_settings
from tool_settings import Param

TOOL = "Colors"
RECENT = 10   # custom colours the picker remembers

# Standard colour of each annotation type: drawn when a feature has no colour of its own, given to new features, and applied by
# Feature → Recolor Annotations by Type.
KIND_DEFAULTS = {
    # coding
    "CDS": "#e8a33d", "gene": "#9ccc65", "mRNA": "#c5e1a5", "exon": "#aed581", "intron": "#e0e0e0",
    "sig_peptide": "#ffcc80", "mat_peptide": "#ffb74d", "transit_peptide": "#ffe0b2", "5'UTR": "#dcedc8",
    "3'UTR": "#dcedc8",
    # expression control
    "promoter": "#4fc3f7", "-35_signal": "#81d4fa", "-10_signal": "#29b6f6", "RBS": "#4db6ac",
    "regulatory": "#4dd0e1", "enhancer": "#80deea", "protein_bind": "#26a69a", "terminator": "#e57373",
    "polyA_signal": "#ff8a65",
    # replication and structure
    "rep_origin": "#ffd54f", "oriT": "#fff176", "LTR": "#a1887f", "repeat_region": "#bcaaa4",
    "stem_loop": "#d7ccc8", "mobile_element": "#ba68c8", "misc_recomb": "#ce93d8", "misc_binding": "#80cbc4",
    "centromere": "#b39ddb", "telomere": "#b39ddb",
    # RNA
    "tRNA": "#f06292", "rRNA": "#f06292", "ncRNA": "#f48fb1", "misc_RNA": "#f48fb1",
    # others
    "primer_bind": "#9575cd", "misc_feature": "#90a4ae",
}
DEFAULT_COLOR = "#90a4ae"   # a type that has no standard colour


def _key(kind):
    return f"kind_{kind}"


tool_settings.register(TOOL, [Param(_key(k), k, c, shown=False) for k, c in KIND_DEFAULTS.items()] + [
    Param("recent", "Recent colours", "", shown=False),   # "#rrggbb,#rrggbb,...", the newest first
    Param("tab", "Last tab of the colour picker", 0, 0, 2, shown=False),
])


def kind(name):
    """The colour ("#rrggbb") of annotation type `name`: the user's if they changed it, else the standard one."""
    default = KIND_DEFAULTS.get(name)
    if default is None:
        return DEFAULT_COLOR
    saved = tool_settings.value(TOOL, _key(name))
    return saved if QColor(saved).isValid() else default   # (a hand-edited settings.ini)


def set_kind(name, color):
    """Save `color` as the colour of type `name`; the standard colour is saved as nothing."""
    if color == KIND_DEFAULTS[name]:
        tool_settings.unset(TOOL, _key(name))
    else:
        tool_settings.set_value(TOOL, _key(name), color)


def recent():
    return [c for c in str(tool_settings.value(TOOL, "recent")).split(",") if QColor(c).isValid()][:RECENT]


def set_recent(colors):
    tool_settings.set_value(TOOL, "recent", ",".join(colors[:RECENT]))


def remember(color):
    """Put `color` first among the recent custom colours (once)."""
    set_recent([color] + [c for c in recent() if c != color])


def _swatches():
    """A fixed, curated grid for the picker's Swatches tab: 10 hues in 4 steps from light to deep, then 10 greys."""
    hues = (355, 20, 42, 55, 100, 160, 190, 215, 265, 315)
    out = [QColor.fromHslF(h / 360, 0.7, light).name() for light in (0.8, 0.65, 0.5, 0.35) for h in hues]
    return out + [QColor.fromHslF(0, 0, i / 9).name() for i in range(10)]


SWATCHES = _swatches()
