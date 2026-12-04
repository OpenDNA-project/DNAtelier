"""Primer pair design around a selected target (our own scorer; no Primer3, GPL).

The forward primer starts (5') at most `window` bases before the target, the reverse primer
at most `window` bases after it, so the product always contains the whole target (with
window 0 it is exactly the target). A candidate's penalty (lower is better) is its distance from the
target Tm (1 per °C) plus the score of the checks the Primers panel shows for it (primer_panel.score,
every limit a setting): its own checks first, then where else it binds in the sequence, in order of
penalty until the best KEEP are settled. A pair adds the Tm difference and the score of its
heterodimer check (primer_panel.pair_check: the ΔG beyond the dimer ? limits, anywhere and at the 3' ends, and what a ✗ costs).
"""
import bisect
from types import SimpleNamespace

from dnatelier_core import tm

from editor import reverse_complement
from primer_panel import conditions, intrinsic_checks, limit, pair_check, score, specificity_checks

KEEP = 25  # best candidates per side that are paired
DEFAULT_TM, DEFAULT_MIN_LEN, DEFAULT_MAX_LEN, DEFAULT_WINDOW = 60.0, 18, 25, 0   # the Primers panel's starting values and the command line's defaults
LIMITS = {"tm": (45.0, 75.0), "min_len": (12, 35), "max_len": (12, 40), "window": (0, 2000)}   # what the panel's boxes accept; the command line warns beyond


def candidate(seq, tm_target, cond, tolerance):
    """Penalty and properties of one primer sequence (uppercase), or None if hopeless (its Tm more than `tolerance` °C from
    the target). `cond`: PCR conditions, read once per design run. The penalty is the Tm distance plus the score of the primer's
    own checks (`intrinsic_checks`); `settle` adds where else it binds."""
    t = tm(seq, **cond)
    if t is None or abs(t - tm_target) > tolerance:
        return None
    checks = intrinsic_checks(seq)
    gc = 100 * sum(c in "GC" for c in seq) / len(seq)
    return {"seq": seq, "tm": t, "gc": gc, "penalty": abs(t - tm_target) + score(checks), "notes": notes_of(checks)}


def notes_of(checks):
    return [f"{name} {text}" for name, level, text in checks if level in ("warn", "bad")]


def settle(doc, side):
    """The KEEP best of `side` once each one's specificity in `doc` is scored. That score only adds, so candidates are checked in
    order of penalty until no unchecked one can still enter the best KEEP: the same answer as checking them all."""
    side.sort(key=lambda c: c["penalty"])
    done = []
    for c in side:
        if len(done) >= KEEP and done[KEEP - 1]["penalty"] <= c["penalty"]:
            break
        checks = specificity_checks(doc, c["seq"])
        c["penalty"] += score(checks)
        c["notes"] += notes_of(checks)
        bisect.insort(done, c, key=lambda c: c["penalty"])
    return done[:KEEP]


class PairList(list):
    """The pairs `design` lists, best first; `more` is True when other pairs were found than the `count` listed."""
    more = False
    window = None


def design(editor, start, end, tm_target=60.0, min_len=18, max_len=25, window=0, count=5, tm_tolerance=5):
    """Best primer pairs whose product contains [start, end). Returns a list of dicts:
    fwd/rev candidates, their positions, product size, pair penalty. The forward primer starts (5') at most `window` bases before
    `start`, the reverse primer starts (5') at most `window` bases after `end`: with the default 0 the product is exactly the
    target, the primers sitting on its two ends. A primer whose Tm is more than `tm_tolerance` °C from `tm_target` is not
    considered (None: any Tm, ranked by its penalty)."""
    n = editor.length
    seq = editor.doc.sequence().upper()
    cond = conditions()
    fwds, revs = [], []
    off, total = 0, n
    tolerance = float("inf") if tm_tolerance is None else tm_tolerance
    asked = window
    if editor.doc.circular:
        # Three laps with the target in the middle one, so primers (and the target) may pass through the origin.
        # The two search windows must not meet on the other side of the circle.
        off, total, seq = n, 3 * n, seq * 3
        window = max(0, min(window, (n - (end - start)) // 2))
        start, end = start + off, end + off
    # Forward: bases [a, a + L), a in [start - window, start].
    for a in range(max(0, start - window), start + 1):
        for length in range(min_len, max_len + 1):
            if a + length > total:
                break
            c = candidate(seq[a:a + length], tm_target, cond, tolerance)
            if c:
                c.update(start=a % n, end=a % n + length, raw=a)   # as binding sites: end may pass n
                fwds.append(c)
    # Reverse: anneals [b - L, b), b in [end, end + window] (its 5' end at b).
    for b in range(end, min(total, end + window) + 1):
        for length in range(min_len, max_len + 1):
            if b - length < 0:
                break
            c = candidate(reverse_complement(seq[b - length:b]), tm_target, cond, tolerance)
            if c:
                c.update(start=(b - length) % n, end=(b - length) % n + length, raw=b)
                revs.append(c)
    fwds, revs = settle(editor.doc, fwds), settle(editor.doc, revs)
    pairs = []
    for f in fwds:
        for r in revs:
            if r["raw"] - f["raw"] < max(len(f["seq"]), len(r["seq"])):
                continue   # the product would be shorter than a primer
            cross = pair_check(f["seq"], r["seq"])   # (the check the PCR panel shows for the pair: ranked by what is shown)
            penalty = f["penalty"] + r["penalty"] + abs(f["tm"] - r["tm"]) + score([cross])
            notes = [f"F: {x}" for x in f["notes"]] + [f"R: {x}" for x in r["notes"]]
            if cross[1] in ("warn", "bad"):
                notes.append(f"cross-dimer {cross[2]}")
            pairs.append({"fwd": f, "rev": r, "size": r["raw"] - f["raw"], "penalty": penalty, "notes": notes})
    pairs.sort(key=lambda p: p["penalty"])
    out = PairList(pairs[:count])
    out.more = len(pairs) > count
    out.window = window if window < asked else None   # (the window that was used, when it had to be narrower than asked: the two sides would meet)
    return out


def cap_notes(pairs):
    """What a finished design does not show by itself, as sentences for the panel and the command line: that the list was cut
    (other pairs were found) and that the search window had to be narrowed. Never silent, either way."""
    notes = []
    if getattr(pairs, "more", False):
        notes.append(f"Only the best {len(pairs)} pairs are listed: other pairs were found.")
    if getattr(pairs, "window", None) is not None:
        notes.append(f"The search window was narrowed to {pairs.window} bases on each side: on this circular plasmid a wider one "
                     "would make the two sides meet.")
    return notes


def editor_like(doc):
    """What `design` and the primer checks read of an editor: its length and its document."""
    return SimpleNamespace(length=doc.length, doc=doc)


def design_region(doc, start, end, tm_target=DEFAULT_TM, min_len=DEFAULT_MIN_LEN, max_len=DEFAULT_MAX_LEN, window=DEFAULT_WINDOW):
    """`design` as the PCR panel calls it, for the region [start, end) of `doc`: the longest allowed length is never below the shortest, and
    on a fixed place (window 0) the best pair whatever its Tm, else only primers within the Tm window of Settings > Primer checks (5 °C) of the target."""
    return design(editor_like(doc), start, end, tm_target=tm_target, min_len=min_len, max_len=max(min_len, max_len),
                  window=window, tm_tolerance=None if window == 0 else limit("tm_window"))
