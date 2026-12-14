"""Codon tool for moving a gene into a new host: Tools > Recode CDS…

It rewrites the codons of a selected CDS (or of a selected stretch of whole codons) for a target genetic code and codon usage table so
that the protein stays exactly the same while the DNA suits the new host. The protein is read under the CDS's own (source) code, the codons
are chosen under the target code. The side panel shows the protein under both codes, and warns when the new code cuts the gene short (TGA
is Trp, not a stop, in Mycoplasma and in mitochondria). Codons that cannot be recoded (a /transl_except, an internal stop that is read
through) are kept as they are and reported.

The recoding is plain Python (`recode`, `compare`): no GUI is needed to use it. The dialog writes the result back with `apply_recode`
(`Editor.overwrite_bases`, one normal edit, then the CDS's /transl_table).
"""
import random
import re
from html import escape
from types import SimpleNamespace

from PySide6.QtCore import Qt, QTimer
from PySide6.QtWidgets import (
    QCheckBox, QComboBox, QDialogButtonBox, QFormLayout, QHBoxLayout, QLabel, QListWidget, QListWidgetItem, QPushButton,
    QSpinBox, QSplitter, QTextBrowser, QVBoxLayout, QWidget,
)

import button_style
import codon_usage
import genetic_code
import theme
import units
from editor import gc_percent as gc, mono_font, reverse_complement
from genetic_code import translate
from enzymes import COMMON, site_spans
from tools import ToolDialog
from uikit import Latest, no_auto_default, plural, run_cancellable
from user_error import UserError

RBS = "AGGAGG"          # the Shine-Dalgarno core: inside a CDS it makes the ribosome start (or stall) in the wrong place
MAX_RUN = 5             # no more than this many identical bases in a row
GC_WINDOW = 50          # the GC limits hold for every stretch of this many bases
CONTEXT = 12            # bases of the neighbours read too, so a site made across the CDS's edge is seen (longest site is 8)
MAX_PASSES = 30         # rounds of repair before the remaining problems are reported as unmet
MATCHED, HIGHEST = "Frequency matched", "Highest frequency"
PREVIEW_CAP = 30000     # a CDS longer than this (bases) gets no side panel (the preview runs in the background: a long one is slow, not refused)
DELAY_MS = 300          # the side panel waits this long after the last change before it is redrawn
BASES = set("ACGT")
DEFAULT_GC = (35, 65)   # the Recode window's "Keep GC between" boxes
LIMITS = {"gc": (0, 100), "window": (10, 1000), "max_run": (3, 20), "tries": (1, 50)}   # what its boxes accept (tries: the command line's seeds)


# ---- the CDS to work on ---------------------------------------------------------------------------------------------------
def cds_source(editor, allow_exceptions=False):
    """The coding sequence the selection stands for: SimpleNamespace(start, end, strand, seq, left, right, table, frame, label)
    with `seq` read 5'→3' on the coding strand, `left`/`right` the bases on either side of it (same orientation), or a sentence
    saying why there is none (a string). A selected CDS feature is read as annotated (its table, /codon_start); bare DNA selected
    is read from its first base on the top strand with the table chosen in Settings. `allow_exceptions`: a CDS with /transl_except is read
    too, its `exceptions` {codon number: letter} kept for `recode` to leave alone (else it is refused, as the command line does)."""
    doc = editor.doc
    f = editor.feature_by_index(editor.current_feature) if editor.current_feature is not None else None
    if f is not None and f.kind == "CDS":
        return feature_source(doc, f, allow_exceptions)
    if editor.end > editor.start and not editor.wraps:
        return stretch_source(doc, editor.start, editor.end, 1, "Selection", genetic_code.table_id(), 0)
    return "Select a CDS feature, or a stretch of DNA that is a whole number of codons."


def feature_source(doc, f, allow_exceptions=False):
    """`cds_source` for the CDS feature `f` of `doc`, read as annotated (its table, /codon_start). One that runs through the origin of a circular
    sequence is read as the stretch from its start round to its end (`end` above the length); any other join is refused."""
    from mutation import arc
    first, last = arc(f, doc.length, doc.circular)
    if len(f.spans) != 1 and (last <= doc.length or sum(e - s for s, e in f.spans) != last - first + 1):
        return "This CDS is made of several parts (a join): select one piece of DNA to work on instead."
    plan = genetic_code.cds_plan(doc, f)
    if (plan.exceptions and not allow_exceptions) or plan.why:
        return "This CDS has a /transl_except or an annotation DNAtelier cannot follow in full (see its tooltip)."
    return stretch_source(doc, first - 1, last, f.strand, f.label, plan.table, plan.frame, plan.exceptions, f.index)


def stretch_source(doc, start, end, strand, label, table, frame, exceptions=None, index=None):
    """The CDS source for the bases start..end (0-based; on a circular sequence `end` may pass the length: the stretch runs through the origin).
    `index`: the feature it is (None for bare DNA); `exceptions`: {codon number from 0: letter} of its /transl_except."""
    seq = units.bases(doc, start, end)
    left, right = units.bases(doc, start - CONTEXT, start), units.bases(doc, end, end + CONTEXT)
    if strand < 0:
        seq, left, right = reverse_complement(seq), reverse_complement(right), reverse_complement(left)
    left, seq = left + seq[:frame], seq[frame:]   # (/codon_start 2 or 3: the bases before the first codon are neighbours too)
    if len(seq) % 3 or not seq:
        return f"{label} is {len(seq):,} bases: not a whole number of codons."
    if not set(seq.upper()) <= BASES:
        return f"{label} holds bases other than A, C, G and T: fix them first."
    return SimpleNamespace(start=start + (frame if strand > 0 else 0), end=end - (0 if strand > 0 else frame), strand=strand,
                           seq=seq.upper(), left=left.upper(), right=right.upper(), table=table, frame=frame, label=label,
                           exceptions=dict(exceptions or {}), index=index)


# ---- recoding ---------------------------------------------------------------------------------------------------------------
class Stopped(Exception):
    """`recode` was told to stop (its `stop` function gave True)."""


def problems(text, lo, hi, avoid, max_run, rbs, gc_range, window):
    """What is wrong in the part [lo, hi) of `text` (the rest of `text` is only the neighbours, read so that a site across the edge
    is seen): [(what, start, end)] with positions in `text`. `avoid` are Enzyme tuples, `gc_range` (low, high) per cent or None."""
    out = []
    for e in avoid:
        out += [(f"{e.name} site", a, b) for a, b, _ in site_spans(text, False, e) if a < hi and b > lo]
    for m in re.finditer(r"A+|C+|G+|T+", text):
        if m.end() - m.start() > max_run and m.start() < hi and m.end() > lo:
            out.append((f"run of {m.end() - m.start()} {m.group()[0]}", m.start(), m.end()))
    if rbs:
        out += [("ribosome binding site", m.start(), m.start() + len(RBS)) for m in re.finditer(f"(?={RBS})", text)
                if m.start() < hi and m.start() + len(RBS) > lo]
    if gc_range:
        out += _gc_problems(text[lo:hi], gc_range, window, lo)
    return out


def _gc_problems(seq, gc_range, window, offset):
    """One problem per stretch of consecutive windows outside the limits."""
    low, high = gc_range
    n = len(seq)
    if n <= window:
        return [] if low <= gc(seq) <= high else [("GC content", offset, offset + n)]
    prefix = [0]
    for c in seq:
        prefix.append(prefix[-1] + (c in "GC"))
    out, run = [], None
    for i in range(n - window + 1):
        bad = not low <= 100 * (prefix[i + window] - prefix[i]) / window <= high
        if bad and run is None:
            run = i
        if run is not None and (not bad or i == n - window):
            out.append(("GC content", offset + run, offset + i + (window if bad else window - 1)))
            run = None
    return out


def _gc_side(stretch, gc_range):
    """' (70 % GC, above 65 %)' for a GC problem on `stretch`, '' for any other problem: which way the limit is broken."""
    if not gc_range or not stretch:
        return ""
    low, high = gc_range
    g = gc(stretch)
    if g > high:
        return f" ({g:.0f} % GC, above {high} %)"
    return f" ({g:.0f} % GC, below {low} %)" if g < low else ""


def _score(text, lo, hi, *rules):
    """How much is wrong: the number of problems, with a GC stretch counting by its length so a repair that shortens it scores better."""
    return sum((b - a) // 10 + 1 if what == "GC content" else 1 for what, a, b in problems(text, lo, hi, *rules))


def recode_rules(method=MATCHED, avoid=(), gc_range=DEFAULT_GC, window=None, max_run=None, rbs=True):
    """The rules `recode` takes, as the Recode window's boxes and the command line set them (`gc_range` None: no GC limits; `window`, `max_run`
    None: GC_WINDOW, MAX_RUN). Raises UserError for an unknown method or a lowest GC above the highest."""
    if method not in (MATCHED, HIGHEST):
        raise UserError(f"The method is {MATCHED!r} or {HIGHEST!r}.")
    if gc_range and gc_range[0] > gc_range[1]:
        raise UserError("The lowest GC is above the highest.")
    return dict(method=method, avoid=list(avoid), max_run=MAX_RUN if max_run is None else max_run, rbs=rbs, gc_range=gc_range,
                window=GC_WINDOW if window is None else window)


def recode_source(s, usage, target_table=None, **rules):
    """`recode` of the CDS `s` (from `cds_source` / `feature_source`) for the codon usage `usage` and the genetic code id `target_table` (None: the
    CDS's own); `rules` as `recode` takes them (and `seed`)."""
    return recode(s.seq, genetic_code.codon_map(s.table), usage, left=s.left, right=s.right, keep=s.exceptions,
                  target=genetic_code.codon_map(target_table or s.table), **rules)


def recode_tries(s, usage, tries=1, seed=1, target_table=None, **rules):
    """`recode_source` with the seeds `seed` .. `seed + tries - 1`: the result with the fewest rules not met (the first one on a tie; it stops at
    the first with none), with `.seed` = the seed that gave it. One try is what the window's first preview gives (its Draw Again: the next seed)."""
    best = None
    for k in range(tries):
        r = recode_source(s, usage, target_table, seed=seed + k, **rules)
        r.seed = seed + k
        if best is None or len(r.unmet) < len(best.unmet):
            best = r
        if not best.unmet:
            break
    return best


def recoded_bases(s, r):
    """The bases to write over `s.start`..`s.end` of the sequence for the result `r` of `recode_source` (the same length: the features stay put)."""
    return r.seq if s.strand > 0 else reverse_complement(r.seq)


def apply_recode(editor, s, r, table):
    """Write the result `r` over the CDS `s` and give the CDS feature the /transl_table `table`, as ONE undo step. Bare DNA
    (`s.index` None) only gets its bases. False when the bases were refused."""
    f = editor.by_index.get(s.index) if s.index is not None else None
    changes = []
    if f is not None and str(table) != dict(f.qualifiers).get("transl_table", str(s.table)):
        quals = [(k, str(table) if k == "transl_table" else v) for k, v in f.qualifiers]
        if not any(k == "transl_table" for k, _ in quals):
            quals.append(("transl_table", str(table)))
        changes = [(f.index, (f.kind, f.location, quals))]
    if r.changed:
        return editor.overwrite_bases(s.start, recoded_bases(s, r), changes)
    if changes:
        editor.edit_features(changes)
    return True


def code_for_table(table, current):
    """The genetic code (id) a codon usage table implies: its own, else `current` (a table you made has none: the code box keeps what it shows).
    The Recode window's code box follows a table chosen there; the command line's --usage the same way (with no --usage: the CDS's own code)."""
    code = getattr(table, "code", None)
    return current if code is None else code


def would_change(s, r, table):
    """Whether applying `r` to `s` with the genetic code `table` changes anything: a base, or the /transl_table of the CDS feature."""
    return bool(r.changed) or (s.index is not None and table != s.table)


def recode(seq, code, table, method=MATCHED, avoid=(), gc_range=None, window=GC_WINDOW, max_run=MAX_RUN, rbs=True,
           left="", right="", seed=0, target=None, keep=None, stop=None):
    """Rewrite the codons of `seq` (a whole number of codons, A/C/G/T) for the codon usage `table`, keeping the protein that `code`
    (a codon → letter dict) reads in it, with codons the genetic code `target` reads (default: `code`). Returns SimpleNamespace(seq,
    codons, changed, gc_before, gc_after, unmet, kept, a, b, differ, gained, lost, dna_a, dna_b): `unmet` is a list of sentences for
    the rules that could not be met (empty when all were); `kept` the codon numbers (from 1) left as they were because they cannot be
    recoded: `keep` ({codon index from 0: letter}, a /transl_except), an internal stop (read through) and a codon `code` removed; `a`/`b`
    the protein before (under `code`) and after (under `target`) with `differ`, `gained`, `lost` as `compare` gives them. `left` and
    `right` are the neighbouring bases, used only to see problems across the CDS's edges.

    method: MATCHED picks each codon at random in proportion to its frequency in `table` (no long run of the best codon, no
    depleted tRNA); HIGHEST always takes the most used synonym. A codon the table never uses is not chosen unless it is the
    only choice. The same `seed` gives the same result. The rules are then enforced by changing one codon at a time, always
    to a synonym, keeping a change only when it leaves fewer problems. `stop`: a function called between two trials (a long gene
    takes minutes); when it gives True, `Stopped` is raised and nothing is returned."""
    if len(seq) % 3 or not set(seq) <= BASES:
        raise UserError("A coding sequence is a whole number of codons made of A, C, G and T.")
    target, keep = target or code, keep or {}
    old = [seq[i:i + 3] for i in range(0, len(seq), 3)]
    source = [code.get(o, "X") for o in old]
    rng = random.Random(seed)
    freq = table.per_thousand
    synonyms = {}
    for c, aa in target.items():
        synonyms.setdefault(aa, []).append(c)
    # never changed: a /transl_except codon, an internal stop (read through), a codon the code removed (X)
    fixed = {i for i, aa in enumerate(source) if i in keep or aa == "X" or (aa == "*" and i != len(old) - 1)}

    def choices(i):
        aa = source[i]
        if i in fixed:
            return [old[i]]
        if aa not in synonyms:
            raise UserError(f"The new genetic code has no codon for {'a stop' if aa == '*' else aa} (codon {i + 1}): the protein cannot be kept.")
        used = sorted((c for c in synonyms[aa] if freq[c] > 0), key=lambda c: -freq[c])
        return used or ([old[i]] if target.get(old[i]) == aa else synonyms[aa][:1])
    options = [choices(i) for i in range(len(old))]
    new = [opts[0] if method == HIGHEST or len(opts) == 1 else rng.choices(opts, [freq[c] for c in opts])[0] for opts in options]
    rules = (avoid, max_run, rbs, gc_range, window)
    lo = len(left)
    full = lambda cods: left + "".join(cods) + right
    for _ in range(MAX_PASSES):
        bad = problems(full(new), lo, lo + len(seq), *rules)
        if not bad:
            break
        best, improved = _score(full(new), lo, lo + len(seq), *rules), False
        for _what, a, b in bad:
            first, last = max(0, (a - lo) // 3), min(len(new) - 1, (b - 1 - lo) // 3)
            for i in rng.sample(range(first, last + 1), last - first + 1):
                for alt in options[i]:
                    if alt == new[i]:
                        continue
                    if stop and stop():
                        raise Stopped("Recoding was cancelled.")
                    trial = new[:i] + [alt] + new[i + 1:]
                    score = _score(full(trial), lo, lo + len(seq), *rules)
                    if score < best:
                        new, best, improved = trial, score, True
                        break
        if not improved:
            break
    result = "".join(new)
    if any(target.get(new[i], "X") != source[i] for i in range(len(new)) if i not in fixed):   # the one thing that must never be wrong
        raise RuntimeError("Recoding changed the protein: nothing was written.")
    final = full(new)
    unmet = [f"{what}{_gc_side(final[a:b], gc_range)} at bases {a - lo + 1:,}–{b - lo:,}" for what, a, b in problems(final, lo, lo + len(seq), *rules)]
    a = "".join(keep.get(i, aa) for i, aa in enumerate(source))
    b = "".join(keep.get(i, target.get(c, "X")) for i, c in enumerate(new))
    return _compare(a, b, seq=result, codons=len(old), changed=sum(x != y for x, y in zip(old, new)), gc_before=gc(seq), gc_after=gc(result),
                    unmet=unmet, kept=[i + 1 for i in sorted(fixed)], dna_a=seq, dna_b=result)


# ---- the same CDS under two genetic codes -----------------------------------------------------------------------------------
def compare(seq, code_a, code_b):
    """The protein of `seq` under two codes: SimpleNamespace(a, b, differ [codon numbers from 1], gained [..], lost [..]).
    `gained`: codons that are an internal stop only under `code_b` (the gene would be cut short there), `lost`: internal stops of
    `code_a` that `code_b` reads as an amino acid (read-through). The last codon is not internal: a final stop is expected."""
    return _compare(translate(seq, code_a), translate(seq, code_b))


def _compare(a, b, **more):
    """`compare` of two proteins `a` and `b` of the same length (plus whatever `more` the caller adds to the answer)."""
    last = len(a) - 1
    differ = [i + 1 for i, (x, y) in enumerate(zip(a, b)) if x != y]
    return SimpleNamespace(a=a, b=b, differ=differ, gained=[i for i in differ if b[i - 1] == "*" and i - 1 != last],
                           lost=[i for i in differ if a[i - 1] == "*" and i - 1 != last], **more)


def comparison_html(res, name_a, name_b, per_line=None, block=None):
    """The proteins of `res` (from `compare` or `recode`) as rows of `per_line` letters in groups of `block`, numbered like the Protein view; a
    letter that differs is bold and coloured, a stop is drawn *. When `res` also carries the DNA before and after (`dna_a`, `dna_b`, as `recode`
    gives them) each codon is drawn as three bases with its amino acid under it, a base that changed coloured too, and the rows are: DNA before,
    DNA after, a marker row (▲ the protein differs, • only the DNA changed), the protein under `name_a`, under `name_b`. HTML for a monospace
    text browser."""
    mark = theme.hex("cut")
    dna = getattr(res, "dna_a", None) is not None
    per_line, block = per_line or (15 if dna else 50), block or (5 if dna else 10)
    names = ["DNA before", "DNA after", "", name_a, name_b] if dna else [name_a, name_b, ""]
    width = max(len(n) for n in names + ["      "])
    hot = lambda text: f'<b style="color:{mark}">{text}</b>'
    n, rows = len(res.a), []
    for start in range(0, n, per_line):
        end, cells = min(start + per_line, n), [[] for _ in names]
        for i in range(start, end):
            if dna:
                x, y = res.dna_a[3 * i:3 * i + 3], res.dna_b[3 * i:3 * i + 3]
                shown = ["".join(hot(p) if p != q else p for p, q in zip(u, v)) for u, v in ((x, y), (y, x))]
                shown.append(f" {hot('▲')} " if (i + 1) in res.differ else f" {hot('•')} " if x != y else "   ")
                shown += [f" {hot(escape(t[i])) if (i + 1) in res.differ else escape(t[i])} " for t in (res.a, res.b)]
            else:
                ch = [escape(res.a[i]), escape(res.b[i])]
                shown = [hot(c) if (i + 1) in res.differ else c for c in ch]
                shown.append(hot("▲") if (i + 1) in res.differ else " ")
            gap = (" " if dna else "") + (" " if (i + 1 - start) % block == 0 and i + 1 < end else "")
            for row, cell in zip(cells, shown):
                row.append(cell + gap)
        lines = []
        for k, (name, row) in enumerate(zip(names, cells)):
            number = (end * 3 if k == 0 else end if k == 3 else None) if dna else (end if k == 0 else None)
            lines.append(f"{escape(name):<{width}} " + "".join(row) + ("" if number is None else f"  {number}"))
        rows.append("\n".join(lines))
    return f'<pre style="margin:0">{(chr(10) * 2).join(rows)}</pre>'


# ---- what the window says about a result ----------------------------------------------------------------------------------------
def summary(s, r, table):
    """[(sentence, level)] the window shows for the result `r` of recoding `s` under the genetic code id `table`: what changed, then the warnings
    (level "warn" or "bad", None for plain text): a gene cut short by the new code, a read-through, the codons kept as they were, the rules unmet."""
    out = [(f"{plural(r.changed, 'codon')} of {r.codons:,} changed · GC {r.gc_before:.1f} % → {r.gc_after:.1f} % · "
            + ("the protein is identical." if not r.differ else f"{plural(len(r.differ), 'residue')} read differently under code {table}."), None)]
    if r.gained:
        out.append((f"Under code {table} the gene gains an internal stop at {plural(len(r.gained), 'codon')} "
                    f"({', '.join(map(str, r.gained[:8]))}): it would be cut short.", "bad"))
    if r.lost:
        out.append((f"Code {table} reads {plural(len(r.lost), 'internal stop')} of code {s.table} as an amino acid (read-through) "
                    f"({', '.join(map(str, r.lost[:8]))}).", "warn"))
    if r.kept:
        out.append((f"{plural(len(r.kept), 'codon')} kept as written (a /transl_except or a stop read through): "
                    f"{', '.join(map(str, r.kept[:8]))}{', …' if len(r.kept) > 8 else ''}.", "warn"))
    if r.unmet:
        shown = "; ".join(r.unmet[:6]) + (f"; and {len(r.unmet) - 6} more" if len(r.unmet) > 6 else "")
        out.append((f"Could not be met: {shown}.", "warn"))
    return out


# ---- the dialog -------------------------------------------------------------------------------------------------------------
class RecodeDialog(ToolDialog):
    """Tools > Recode CDS…: the form on the left, the CDS before and after side by side on the right, redrawn when anything changes."""

    def __init__(self, parent, editor):
        super().__init__(parent)
        self.editor = editor
        self.setWindowTitle("Recode CDS")
        self.src = cds_source(editor, allow_exceptions=True)
        self.result, self.attempt = None, 1
        self._job = Latest(self, "Recode")   # the recoding runs off the GUI thread; a newer change supersedes an older run
        self.layout_ = QVBoxLayout(self)
        self.head = QLabel(wordWrap=True)
        self.layout_.addWidget(self.head)
        self.tables = codon_usage.all_tables()
        if not self.usable or not self.tables:
            self.head.setText(self.src if not self.usable else "There is no codon usage table yet: import or make one in Tools > Settings "
                              "> Codon usage, then come back.")
            self._buttons(has_apply=False)
            return
        s = self.src
        self.head.setText(f"<b>{escape(s.label)}</b> · {len(s.seq):,} bp · {plural(len(s.seq) // 3, 'codon')} · strand {'−' if s.strand < 0 else '+'} · "
                          f"{genetic_code.name_of(s.table)}")
        self.resize(1250, 640)
        self.timer = QTimer(self, singleShot=True, interval=DELAY_MS)
        self.timer.timeout.connect(self.refresh)
        self.code = QComboBox()
        for id, label in genetic_code.listed():
            self.code.addItem(label, id)
        self.code.setToolTip("The genetic code the recoded gene will be read with. Choosing a codon usage table sets it to that table's code.")
        self.usage = QComboBox()
        self.usage.addItems(list(self.tables))
        active = codon_usage.active()
        if active:
            self.usage.setCurrentText(active.name)
        self.code.setCurrentIndex(max(self.code.findData(s.table), 0))   # the CDS's own code; it follows the table only when the table is changed
        self.method = QComboBox()
        self.method.addItems([MATCHED, HIGHEST])
        self.method.setToolTip("Frequency matched picks each codon in proportion to the table: no long run of the best codon and "
                               "no tRNA depletion. Highest frequency always takes the most used codon.")
        self.enzymes = QListWidget(maximumHeight=110)
        self.enzymes.setToolTip("Tick the restriction enzymes whose sites must not be in the recoded gene.")
        for e in COMMON:
            item = QListWidgetItem(f"{e.name}  {e.site}")
            item.setFlags(item.flags() | Qt.ItemIsUserCheckable)
            item.setCheckState(Qt.Unchecked)
            item.setData(Qt.UserRole, e)
            self.enzymes.addItem(item)
        self.gc_on = QCheckBox("Keep GC between", checked=True)
        self.gc_low = QSpinBox(minimum=LIMITS["gc"][0], maximum=LIMITS["gc"][1], value=DEFAULT_GC[0], suffix=" %")
        self.gc_high = QSpinBox(minimum=LIMITS["gc"][0], maximum=LIMITS["gc"][1], value=DEFAULT_GC[1], suffix=" %")
        self.window = QSpinBox(minimum=LIMITS["window"][0], maximum=LIMITS["window"][1], value=GC_WINDOW, suffix=" bases")
        gc_row = QHBoxLayout()
        for w in (self.gc_on, self.gc_low, QLabel("and"), self.gc_high, QLabel("in every"), self.window):
            gc_row.addWidget(w)
        gc_row.addStretch()
        self.run = QSpinBox(minimum=LIMITS["max_run"][0], maximum=LIMITS["max_run"][1], value=MAX_RUN, suffix=" identical bases")
        self.rbs = QCheckBox(f"No internal ribosome binding site ({RBS})", checked=True)
        self.again = button_style.primary(QPushButton("Draw Again", clicked=self.draw_again))
        self.again.setToolTip("Frequency matched draws each codon at random: draw another sample.")
        form = QFormLayout()
        form.addRow("Genetic code", self.code)
        form.addRow("Codon usage table", self.usage)
        form.addRow("Method", self.method)
        form.addRow("", self.again)
        form.addRow("Avoid sites", self.enzymes)
        form.addRow("", gc_row)
        form.addRow("No run of more than", self.run)
        form.addRow("", self.rbs)
        self.report = QLabel(wordWrap=True, textFormat=Qt.RichText)
        self.report.setAlignment(Qt.AlignTop)
        self.left_panel = left = QWidget()
        column = QVBoxLayout(left)
        column.setContentsMargins(0, 0, 0, 0)
        column.addLayout(form)
        column.addWidget(self.report)
        column.addStretch()
        self.view = QTextBrowser()
        self.view.setFont(mono_font(10))
        self.view.setLineWrapMode(QTextBrowser.NoWrap)
        self.split = split = QSplitter(Qt.Horizontal)
        split.addWidget(left)
        split.addWidget(self.view)
        split.setSizes([520, 700])
        self.layout_.addWidget(split, 1)
        self.fitted = False   # the first drawing sizes the window to its content (`_fit_width`)
        self.usage.currentIndexChanged.connect(self._follow_usage)   # (the code box follows the table, then everything below redraws)
        for w in (self.code, self.usage, self.method):
            w.currentIndexChanged.connect(self._changed)
        for w in (self.gc_low, self.gc_high, self.window, self.run):
            w.valueChanged.connect(self._changed)
        for w in (self.gc_on, self.rbs):
            w.toggled.connect(self._changed)
        self.enzymes.itemChanged.connect(self._changed)
        self._buttons(has_apply=True)
        no_auto_default(self)
        self._changed()

    @property
    def usable(self):
        return not isinstance(self.src, str)

    def _buttons(self, has_apply):
        box = QDialogButtonBox(QDialogButtonBox.Close)
        box.accepted.connect(self.apply)
        box.rejected.connect(self.reject)
        if has_apply:
            self.apply_button = box.addButton("Apply to Sequence", QDialogButtonBox.AcceptRole)
            self._can_apply(False, "Waiting for the preview")
            self.layout_.addLayout(button_style.action_bar(None, button_style.dialog(box)))
        else:   # Close alone: nothing to colour
            self.layout_.addWidget(box)

    def _can_apply(self, ok, why=""):
        button_style.set_ready(self.apply_button, ok, why)

    def _follow_usage(self, *_):
        """The genetic code box takes the code of the chosen table (see code_for_table); never at the start, where it shows the CDS's own."""
        i = self.code.findData(code_for_table(self.tables[self.usage.currentText()], self.code.currentData()))
        self.code.setCurrentIndex(max(i, 0))

    def _changed(self, *_):
        """Something was set: the old preview is void until the quiet moment after the last change."""
        self.result = None
        self._job.cancel()   # (an answer for the old boxes must not arrive while the new ones wait for the timer)
        self.again.setVisible(self.method.currentText() == MATCHED)
        self._can_apply(False, "Waiting for the preview")
        self.timer.start()

    def draw_again(self):
        self.attempt += 1   # frequency matched: a new random sample
        self._changed()

    def rules(self):
        """recode_rules for the boxes (UserError when they contradict each other)."""
        avoid = [self.enzymes.item(i).data(Qt.UserRole) for i in range(self.enzymes.count())
                 if self.enzymes.item(i).checkState() == Qt.Checked]
        return recode_rules(self.method.currentText(), avoid, (self.gc_low.value(), self.gc_high.value()) if self.gc_on.isChecked() else None,
                            self.window.value(), self.run.value(), self.rbs.isChecked())

    def _work(self):
        """A function giving (recoding, None) or (None, why not) for what the boxes say NOW (read here, on the GUI thread, so it may run in a
        thread), or None with the reason shown when the boxes contradict each other."""
        try:
            rules = self.rules()
        except UserError as e:
            button_style.set_status(self.report, str(e), "bad")
            return None
        src, usage, code, seed = self.src, self.tables[self.usage.currentText()], self.code.currentData(), self.attempt

        def work(stop=None):
            try:
                return recode_source(src, usage, code, seed=seed, stop=stop, **rules), None
            except Stopped:
                return None, None
            except UserError as e:   # (anything else is a bug of ours, recoding that changed the protein included: it is reported)
                return None, str(e)
        return work

    def _compute(self):
        """The recoding for what the boxes say, or None with the reason shown (Apply on a CDS too long for the preview: it takes minutes, so
        it runs off the GUI thread behind a progress dialog with Cancel, which also gives None)."""
        work = self._work()
        r, why = run_cancellable(self, "Recoding", lambda state: work(lambda: state["cancel"])) if work else (None, None)
        if why:
            button_style.set_status(self.report, why, "bad")
        return r

    def done(self, code):
        self._job.cancel()   # (a result arriving after the dialog closed is ignored)
        super().done(code)

    def refresh(self):
        """Redraw the side panel and the report for the boxes as they are now."""
        s = self.src
        if len(s.seq) > PREVIEW_CAP:   # too long to draw: Apply recodes it when pressed
            self.view.setHtml(f"<p>This CDS is {len(s.seq):,} bases: the side-by-side view is not drawn above {PREVIEW_CAP:,}. "
                              "Apply to Sequence recodes it with the settings on the left.</p>")
            self.report.setText("")
            self._can_apply(True)
            return
        work = self._work()
        if work is None:
            self.view.setHtml("")
            return
        button_style.set_status(self.report, "Working…", "info")
        self._can_apply(False, "Working…")
        self._job.run(work, self._take)

    def _take(self, answer):
        """The recoding for the boxes as they are (a change since would have cancelled this answer)."""
        r, why = answer
        s, table = self.src, self.code.currentData()
        if r is None:
            button_style.set_status(self.report, why, "bad")
            self.view.setHtml("")
            return
        self.result = r
        self.view.setHtml(comparison_html(r, f"Protein, code {s.table}", f"Protein, code {table}"))
        if not self.fitted:
            self._fit_width()
        self.report.setText("<br>".join(button_style.status_html(t, lv) if lv else escape(t) for t, lv in summary(s, r, table)))
        ok = would_change(s, r, table)
        self._can_apply(ok, "" if ok else "Nothing would change")

    def _fit_width(self):
        """Once, at the first drawing: the window as wide as the form plus the side panel's text, so that panel needs no horizontal
        scrollbar (never wider than the screen)."""
        self.fitted = True
        v, doc = self.view, self.view.document()
        panel = int(doc.idealWidth() + 2 * doc.documentMargin()) + 2 * v.frameWidth() + v.verticalScrollBar().sizeHint().width() + 4
        left = max(self.left_panel.sizeHint().width(), 380)
        margins = self.width() - self.split.width()
        screen = self.screen().availableGeometry().width() if self.screen() else 1920
        self.resize(min(left + panel + self.split.handleWidth() + margins, screen), self.height())
        self.split.setSizes([left, panel])

    def apply(self):
        """Write the recoded bases and the CDS's /transl_table: one edit, so one Undo restores both."""
        r = self.result
        if r is None:   # a CDS too long for the preview
            r = self._compute()
        if r is not None and apply_recode(self.editor, self.src, r, self.code.currentData()):
            self.accept()
