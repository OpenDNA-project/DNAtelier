"""How the records of a multi-record file (a genome's chromosomes and contigs) are listed: which are "placed", in what order, under what
filter. The Map's list, the Go to sequence popup and `DNAtelier-cli inspect` all call `arranged`, so they cannot disagree."""
import re

import tool_settings
from tool_settings import Param

TOOL = "Sequence list"
SORTS = {"file": "File order", "natural": "Natural (chr2 before chr10)", "size": "Size, largest first"}
DEFAULT_PATTERN = r"^(chr)?(\d+|X|Y|M|MT)$"
tool_settings.register(TOOL, [
    Param("placed_pattern", "Placed chromosome name pattern", DEFAULT_PATTERN,
          tip="A regular expression: the records whose name matches are listed first; the others (unplaced, alt, decoy contigs) are grouped below."),
    Param("collapse_above", "Collapse the other sequences above", 30, 2, 10000, suffix=" records",
          tip="With more records than this, the sequences that are not placed chromosomes start collapsed under one line (never hidden)."),
    Param("sort", "Order of the list", "file", choices=SORTS,
          tip="The order of the Map's list of sequences. It never changes the file. Also the Sort buttons above the list."),
])


def natural_key(name):
    """Sort key putting chr2 before chr10 (digits compare as numbers)."""
    return [(0, int(t), "") if t.isdigit() else (1, 0, t.lower()) for t in re.split(r"(\d+)", name) if t]


def is_placed(name, pattern=None):
    """True when `name` is a placed chromosome (matches the pattern of Settings, or `pattern`). A bad pattern places nothing."""
    try:
        return re.search(pattern if pattern is not None else tool_settings.value(TOOL, "placed_pattern"), name, re.I) is not None
    except re.error:
        return False


def arranged(records, sort=None, pattern=None, query="", other_open=False, collapse_above=None):
    """The lines of the list for `records` [(name, length)]: [("rec", name, length, placed)] and, when the other sequences are
    collapsed, one ("group", count, False) in their place; ("group", count, True) heads them when they are open. `query` keeps the
    records whose name has it (any case) and opens the group. Without a placed record in the file the list is flat."""
    sort = sort or tool_settings.value(TOOL, "sort")
    limit = collapse_above if collapse_above is not None else tool_settings.value(TOOL, "collapse_above")
    flags = [is_placed(n, pattern) for n, _ in records]
    grouped = any(flags) and not all(flags)

    def order(rows):
        if sort == "natural":
            return sorted(rows, key=lambda r: natural_key(r[0]))
        return sorted(rows, key=lambda r: -r[1]) if sort == "size" else list(rows)
    q = query.strip().lower()
    keep = [(n, l, p) for (n, l), p in zip(records, flags) if q in n.lower()]
    if not grouped:
        return [("rec", n, l, p) for n, l, p in order(keep)]
    placed = [r for r in keep if r[2]]
    other = [r for r in keep if not r[2]]
    lines = [("rec", n, l, p) for n, l, p in order(placed)]
    if other:
        opened = other_open or bool(q) or len(records) <= limit
        lines.append(("group", len(other), opened))
        if opened:
            lines += [("rec", n, l, p) for n, l, p in order(other)]
    return lines


def neighbour(records, current, step, **how):
    """Name of the record `step` (+1 / -1) after `current` in the order of `arranged` with every group open, wrapping round; None for one record."""
    names = [line[1] for line in arranged(records, other_open=True, **how) if line[0] == "rec"]
    if len(names) < 2 or current not in names:
        return None
    return names[(names.index(current) + step) % len(names)]
