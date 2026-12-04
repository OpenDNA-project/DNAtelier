"""Spacer Finder (Cas9 / Cas12a guides): good places to cut, on the open sequence and checked against a background genome.

Engine (no GUI): `candidates` lists every guide (protospacer + PAM) of a nuclease in a stretch of sequence, `score_guide`
rates it with a few transparent rules, `scan` counts the other places a guide matches (in the open sequence and in the
genome) and `verdict` turns the counts into one mark. `Cas9Dialog` is the tool: a table of guides, a button that checks
their specificity, and a button that adds one as a feature (the first AUTO_CHECK are checked by themselves, in the background). The background genome is the
one chosen in the window's "Background genome:" box, shared with the Primers tool: both read the same setting, so they always agree on it.

Not a trained model: the score is a plain checklist (GC content, no TTTT, no long runs), not Doench's Rule Set 2.
"""
import re
import threading
from collections import namedtuple

from PySide6.QtCore import QObject, Qt, Signal
from PySide6.QtGui import QColor
from PySide6.QtWidgets import (
    QAbstractItemView, QComboBox, QHBoxLayout, QLabel, QMenu, QProgressBar, QPushButton, QSizePolicy, QSpinBox,
    QVBoxLayout, QWidget,
)

import dnatelier_core as core

import button_style
import units
from cut_sites import CAS9_KEY, NUCLEASES, cas9_mark_tip, cas9_qualifier, cut_places
from editor import gc_percent, reverse_complement, site_location
from primer_panel import MARKS, genome, genome_label_text
from reference import as_reference
from tools import ToolDialog
from data_table import DataTable
from uikit import fit_columns, no_auto_default, plural, run_busy
from user_error import UserError

# Nuclease and NUCLEASES (and cut_places) live in cut_sites.py (the view and the tooltips need them without this tool)
IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "N": "[ACGT]", "R": "[AG]", "Y": "[CT]", "S": "[CG]", "W": "[AT]",
         "K": "[GT]", "M": "[AC]", "B": "[CGT]", "D": "[AGT]", "H": "[ACT]", "V": "[ACG]"}
MAX_CANDIDATES = 300           # rows shown: the best by score
MAX_REGION = 2_000_000         # bp: longer stretches must be narrowed with a selection first
SEED = 12                      # bases next to the PAM where a mismatch matters most
DEFAULT_MAX_MM, MAX_MM_LIMITS = 3, (1, 4)   # "Count sites up to N mismatches"
CHECKING = "Wait for the specificity check that is running"
WHERE_GENOME = "the Background genome box above the views"
AUTO_CHECK = 100               # the first guides of the list are checked against the reference without being asked
CHUNK = 10                     # guides scanned per step of that check: a result lands in the table (and a cancel is seen) at each

# One guide: where it sits, how it reads, where the nuclease cuts it (the top-strand base the cut falls before; `bottom`: the same
# for the bottom strand, which differs from `cut` for Cas12a) and its score.
Guide = namedtuple("Guide", "start end strand guide pam cut gc score notes bottom", defaults=(None,))


def score_guide(guide):
    """(score 0-100, notes) from a checklist of common design advice: GC content 40-70 %, no TTTT (it stops transcription
    from the U6 promoter that usually drives a guide) and no run of five identical bases. 100 = nothing to say against it.
    This is a rule of thumb, not a measured activity."""
    score, notes = 100, []
    gc = gc_percent(guide)
    if gc < 25 or gc > 80:
        score -= 40
        notes.append(f"GC {gc:.0f} % is extreme")
    elif gc < 40 or gc > 70:
        score -= 15
        notes.append(f"GC {gc:.0f} % is outside 40-70 %")
    if "TTTT" in guide.upper():
        score -= 40
        notes.append("TTTT ends transcription from a U6 promoter")
    if re.search(r"(.)\1{4,}", guide.upper()):
        score -= 15
        notes.append("run of 5 or more identical bases")
    return max(score, 0), notes


def pam_regex(pam):
    return "".join(IUPAC[c] for c in pam)


def candidates(seq, circular, nuclease, offset=0, wrap=False):
    """Every guide of `nuclease` in `seq` (a stretch starting at `offset` on the full sequence), on both strands, best
    first (score, then position). `wrap`: `seq` is a whole circular sequence, so sites across its origin count too."""
    seq = seq.upper()
    n, L, P = len(seq), nuclease.length, len(nuclease.pam)
    span = L + P
    text = seq + seq[:span - 1] if wrap and n >= span else seq
    out = []
    pam, guide_re = f"({pam_regex(nuclease.pam)})", f"([ACGT]{{{L}}})"
    pattern = f"(?={pam + guide_re if nuclease.pam_first else guide_re + pam})"
    for strand in (1, -1):
        s = text if strand > 0 else reverse_complement(text)
        for m in re.finditer(pattern, s):
            i = m.start()
            if wrap and i >= n:
                continue   # the same site starts again at the other end of the copy
            guide, pam_found = (m.group(2), m.group(1)) if nuclease.pam_first else (m.group(1), m.group(2))
            # A site that starts at `i` on the reverse complement starts at len(s) - i - span on the top strand.
            start = i if strand > 0 else len(s) - i - span
            if not wrap and start < 0:
                continue
            top, bottom = cut_places(nuclease, start, strand)
            score, notes = score_guide(guide)
            out.append(Guide(start + offset, start + span + offset, strand, guide, pam_found, top + offset,
                             round(gc_percent(guide)), score, notes, bottom + offset))
    out.sort(key=lambda g: (-g.score, g.start))
    return out


def ambiguity_note(seq):
    """"" or the words saying the sequence holds bases that are not A, C, G or T: no guide is listed over them (a site needs real bases)."""
    k = len(seq) - sum(map(seq.count, "ACGTacgt"))
    return f"{plural(k, 'base')} {'is' if k == 1 else 'are'} N or an ambiguity code: no guide is listed over them." if k else ""


def stretch(doc, selection=None):
    """(offset, sequence, whole circular sequence?, error text) the guides are looked for in: the `selection` (start, end; 0-based, end
    exclusive) when it holds bases, else the whole sequence (refused above MAX_REGION bp)."""
    if selection and selection[1] > selection[0]:
        a = selection[0]
        b = min(selection[1], a + doc.length if doc.circular else doc.length)   # (a selection may run through the origin)
        return a, units.bases(doc, a, b), False, ""
    if doc.length > MAX_REGION:
        return 0, "", False, f"This sequence is {doc.length:,} bp: select a region first (up to {MAX_REGION:,} bp)."
    return 0, doc.sequence(0, None), doc.circular, ""


def find_guides(doc, nuclease, selection=None, top=MAX_CANDIDATES):
    """(every guide found, best score first; the `top` best, the ones listed and checked; the bases looked in; error text) in the
    stretch `selection` picks (see stretch)."""
    offset, seq, wrap, error = stretch(doc, selection)
    found = candidates(seq, doc.circular, nuclease, offset, wrap) if seq else []
    return found, found[:top], seq, error


def ranked(guides, specs):
    """(guides, specs) in the order of a checked list: no other site first, then a warning, then a bad one; within each, best score
    then position."""
    order = sorted(range(len(guides)), key=lambda i: (["ok", "warn", "bad"].index(verdict(specs[i], guides[i])[0]), -guides[i].score, guides[i].start))
    return [guides[i] for i in order], [specs[i] for i in order]


def guide_row(nuclease, g, spec, n):
    """The facts of a guide on a sequence of n bases, as the table of the window and `guides` on the command line show them (1-based, the end
    that of the last base, also over the origin): rank-independent; `spec` is its Specificity (None: not checked yet)."""
    mark, text = verdict(spec, g)
    return {"start": g.start % n + 1, "end": (g.end - 1) % n + 1, "strand": g.strand, "guide": g.guide, "pam": g.pam, "gc": g.gc, "score": g.score,
            "cut": cut_text(nuclease, g, n), "other_sites_here": None if spec is None else spec.here, "other_sites_genome": None if spec is None else spec.genome,
            "distal_sites_here": None if spec is None else spec.distal_here, "distal_sites_genome": None if spec is None else spec.distal_genome,
            "places_next_to_n": None if spec is None else spec.skipped,
            "mark": mark, "verdict": text}


def seed_mismatches(mask, length, pam_first=False):
    """How many of the mismatches in `mask` (bit i = guide base i, 0 = the guide's 5' end) are in the SEED, the bases next to the PAM: the
    last ones of the guide, or the first when the PAM comes first (Cas12a)."""
    return bin(mask & ((1 << SEED) - 1) if pam_first else mask >> max(length - SEED, 0)).count("1")


# here, genome: counts of other sites by mismatch count (genome: or None); skipped: places hidden by an N in the DNA; distal_here, distal_genome:
# the same counts of the sites whose mismatches are ALL away from the PAM (none in the seed), which are cut almost as well as the guide's own
Specificity = namedtuple("Specificity", "here genome genome_name skipped distal_here distal_genome", defaults=(None, None))


def _counts(hits, length, max_mm, own=None, distal=None, inside=None):
    """[sites with 0 mismatches, 1, ..., max_mm] from find_guide_sites hits, leaving out the guide's own site `own` and the sites within
    `inside` (start, end: the open sequence's copy in a genome, already counted as "here"). With `distal` (True when the PAM comes first)
    only the sites with mismatches and none of them in the seed."""
    counts = [0] * (max_mm + 1)
    for start, end, strand, mm, mask in hits:
        if own is not None and (start, strand) == own and mm == 0:
            continue
        if inside is not None and inside[0] <= start and end <= inside[1]:
            continue
        if distal is not None and (mm == 0 or seed_mismatches(mask, length, distal)):
            continue
        counts[mm] += 1
    return counts


FLANK, MIN_FLANK = 50, 20   # bases read on each side of a site to tell whether two sites are the same place; fewer in all: not told


def _flanks(n, circular, start, end, strand):
    """(bases before, bases after) the site start..end, along `strand`, that a sequence of `n` bases has, up to FLANK each."""
    if circular:
        return (max(0, min(FLANK, (n - (end - start)) // 2)),) * 2
    before, after = min(FLANK, start), min(FLANK, n - end)
    return (before, after) if strand > 0 else (after, before)


def _around(text, circular, start, end, strand, before, after):
    """The site start..end with `before` bases before it and `after` after it, read along `strand`, in upper case; None when the
    sequence ends first."""
    lo, hi, n = start - (before if strand > 0 else after), end + (after if strand > 0 else before), len(text)
    if circular and 0 < hi - lo <= n:
        out = "".join(text[i % n] for i in range(lo, hi))
    elif lo < 0 or hi > n:
        return None
    else:
        out = text[lo:hi]
    return out.upper() if strand > 0 else reverse_complement(out).upper()


def _same_place(own, other, flank):
    """Is a perfect site of the genome (`other`: the site and its flanks) the guide's own site (`own`)? Yes when their `flank` bases
    around it agree but for one in ten: the genome's copy of the open sequence, even edited elsewhere or cut at another place. The
    caller takes one such site per guide: the next one is a second copy of the place, which the guide cuts too."""
    return own is not None and other is not None and flank >= MIN_FLANK and sum(x != y for x, y in zip(own, other)) <= flank // 10


def _search(text, circular, seqs, nuclease, max_mm):
    """core.find_guide_sites -> (sites per guide, places hidden by an N per guide); a guide the core refuses (length) is a UserError."""
    try:
        return core.find_guide_sites(text, circular, seqs, nuclease.pam, max_mm, nuclease.pam_first)
    except ValueError as e:
        raise UserError(f"{nuclease.name}: {e}") from e


class Cancelled(Exception):
    """A scan stopped because `cancel()` said so."""


def scan(text, circular, name, guides, nuclease, max_mm=3, ref=None, cancel=None):
    """Specificity of each of `guides` (Guide tuples found in the sequence `text`, circular or not, called `name`): the other
    sites it matches there and in the background genome `ref` (a Document, or None), as counts by number of mismatches.
    A site that is the guide itself is left out. If `ref` is that same sequence it is not scanned twice. `cancel()` -> True
    stops the scan (between two sequences of the reference) by raising Cancelled."""
    n, seqs = len(text), [g.guide for g in guides]
    here, skipped = _search(text, circular, seqs, nuclease, max_mm)
    ref = as_reference(ref)
    same = ref is not None and ref.single and ref.name == name and ref.length == n
    # Every sequence of the reference (all chromosomes of a multi-record FASTA), one at a time, counts add up.
    far, far_distal = None, None
    if ref is not None and not same:
        far = [[0] * (max_mm + 1) for _ in guides]
        far_distal = [[0] * (max_mm + 1) for _ in guides]
        needles = (text.upper(), reverse_complement(text).upper())
        owns = []   # per guide: its own site with its flanks, to know it again in the genome
        known = [False] * len(guides)   # ... once: a second place like it (a locus the genome holds twice) is another site
        for g in guides:
            s = g.start % n if n else 0
            e = s + g.end - g.start
            before, after = _flanks(n, circular, s, e, g.strand)
            owns.append((_around(text, circular, s, e, g.strand, before, after), before, after))
        for rname, rtext, rcircular in ref.sequences():
            if cancel is not None and cancel():
                raise Cancelled()
            if not ref.single and (rname, len(rtext)) == (name, n):
                continue   # the open sequence is one of the genome's: not compared with itself
            sites, more = _search(rtext, rcircular, seqs, nuclease, max_mm)
            # the open sequence inside a longer record (either strand): its copy holds the guide's own site and the near ones counted "here"
            # shortcut: in a copy that is edited or cut at another place only the own site is known again (by its flanks); its near sites count twice
            ru = rtext.upper()
            at = max(ru.find(needle) for needle in needles)
            inside = (at, at + n) if at >= 0 and n else None
            for k, (total, hits) in enumerate(zip(far, sites)):
                own, before, after = owns[k]
                known[k] = known[k] or inside is not None   # (the copy found whole holds the own site)
                for i, h in enumerate(hits):
                    if not (known[k] or h[3]) and _same_place(own, _around(rtext, rcircular, h[0], h[1], h[2], before, after), before + after):
                        known[k], hits = True, hits[:i] + hits[i + 1:]
                        break
                total[:] = [a + b for a, b in zip(total, _counts(hits, nuclease.length, max_mm, inside=inside))]
                far_distal[k][:] = [a + b for a, b in zip(far_distal[k], _counts(hits, nuclease.length, max_mm, distal=nuclease.pam_first, inside=inside))]
                skipped[k] += more[k]
    out = []
    for g, h, f, fd, k in zip(guides, here, far or [None] * len(guides), far_distal or [None] * len(guides), skipped):
        own = (g.start % n, g.strand) if n else None
        out.append(Specificity(_counts(h, nuclease.length, max_mm, own), f, ref.name if far is not None else None, k,
                               _counts(h, nuclease.length, max_mm, own, nuclease.pam_first), fd))
    return out


def verdict(spec, g):
    """(level, text): ok / warn / bad from the counts. Another perfect site is bad, a near one (up to 2 mismatches) a
    warning, and a poor checklist score a warning."""
    reasons, level = [], "ok"

    def worse(new):
        nonlocal level
        level = new if ["ok", "warn", "bad"].index(new) > ["ok", "warn", "bad"].index(level) else level

    if spec is None:
        return "info", "specificity not checked"
    def near(counts, distal, where):
        """The sites with 1 or 2 mismatches. One mismatch away from the PAM is cut almost as well as the guide's own site (bad); a mismatch in the
        seed, the bases next to the PAM, makes a site cut much less (a warning, as for two mismatches anywhere)."""
        far1, far2 = sum((distal or [])[1:2]), sum((distal or [])[2:3])
        if far1:
            worse("bad")
            reasons.append(f"{plural(far1, 'site')} {where} with 1 mismatch away from the PAM (cut almost as well as this one)")
        rest = sum(counts[1:3]) - far1
        if rest:
            worse("warn")
            reasons.append(f"{plural(rest, 'similar site')} {where} (up to 2 mismatches" + (f", {far2} with none next to the PAM" if far2 else "") + ")")

    if spec.here[0]:
        worse("bad")
        reasons.append(f"{plural(spec.here[0], 'other perfect site')} in this sequence")
    else:
        near(spec.here, spec.distal_here, "here")
    if spec.genome is not None:
        if spec.genome[0]:   # the guide's own site is never in these counts (scan leaves it out)
            worse("bad")
            reasons.append(f"{plural(spec.genome[0], 'perfect site')} in {spec.genome_name}")
        else:
            near(spec.genome, spec.distal_genome, f"in {spec.genome_name}")
    if spec.skipped:
        worse("warn")
        reasons.append(f"{plural(spec.skipped, 'place')} next to an N in the DNA could be another site (not counted)")
    if g.score < 70:
        worse("warn")
        reasons.extend(g.notes)
    return level, "; ".join(reasons) or "no other site up to 2 mismatches"


def cut_text(nuclease, g, n):
    """Where the nuclease cuts a guide, in words (bases numbered from 1; a cut is before the base named)."""
    if nuclease.pam_first:
        return (f"cuts the top strand before base {g.cut % n + 1:,} and the bottom strand before base {g.bottom % n + 1:,} "
                f"(a {abs(g.bottom - g.cut)} nt 5′ overhang, away from the PAM)")
    return f"cuts {nuclease.cut_from_pam} bp from the PAM, before base {g.cut % n + 1:,}"


# ---- the tool -------------------------------------------------------------------------------------------------------


class _Done(QObject):
    """Brings a background scan's results back to the GUI thread (the scan's version number comes first: a result of an older
    list is ignored)."""
    finished = Signal(int, object)        # the manual check: all the results, or the exception
    chunk = Signal(int, object, object)   # the automatic check: guide indices and their Specificity, as they come
    ended = Signal(int, object)           # the automatic check is over: "" (complete), "cancelled" or an error text


def counts_key(counts):
    """Sort key of a column of site counts: unchecked first, then by perfect sites, then by the near ones."""
    return (-1, 0) if counts is None else (counts[0], sum(counts[1:]))


class Cas9Dialog(ToolDialog):
    def __init__(self, parent, editor):
        super().__init__(parent)
        self.editor, self.guides, self.specs, self.version = editor, [], [], 0
        self.stop = {"event": threading.Event()}   # the automatic check's cancel flag (a dict: the closing hook below sees the current one)
        self.nuclease = QComboBox()
        self.nuclease.addItems(list(NUCLEASES))
        self.region = QComboBox()
        self.region.addItems(["Selection (else the whole sequence)", "Whole sequence"])
        self.max_mm = QSpinBox(minimum=MAX_MM_LIMITS[0], maximum=MAX_MM_LIMITS[1], value=DEFAULT_MAX_MM, suffix=" mismatches")
        self.max_mm.setToolTip("Other sites with up to this many mismatches are counted")
        self.max_mm.valueChanged.connect(lambda v: self.max_mm.setSuffix(" mismatch" if v == 1 else " mismatches"))   # not "1 mismatches"
        find = QPushButton("Find Guides", clicked=self.reload)
        top = button_style.run_row(QLabel("Nuclease"), self.nuclease, QLabel("Look in"), self.region, QLabel("Count sites up to"),
                                   self.max_mm, run=find)
        self.genome_label = QLabel(wordWrap=True)   # (a long genome name wraps instead of widening the window)
        self.genome_label.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Preferred)
        self.table = DataTable(["Position", "Strand", "PAM and guide 5′→3′", "Cuts after base", "GC", "Score", "Here", "Genome", "Verdict"],
                               filtered=["Strand", "Here", "Genome", "Verdict"], cell_menu=False)   # (its own right-click menu adds the filter's)
        self.table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        fit_columns(self.table, stretch=8, fill=True)
        self.table.horizontalHeaderItem(5).setToolTip(   # how the score is made: the rules of score_guide
            "A rule-of-thumb checklist, not a measured activity. Starts at 100; minus 40 if GC is under 25 % or over 80 %, "
            "or minus 15 if it is outside 40-70 %; minus 40 for TTTT (stops transcription from a U6 promoter); "
            "minus 15 for a run of 5 identical bases. 70 or more passes the verdict.")
        self.table.currentCellChanged.connect(lambda row, *_: self._select(self._index(row)))
        self.table.setContextMenuPolicy(Qt.CustomContextMenu)
        self.table.customContextMenuRequested.connect(self._menu)
        self.check = QPushButton("Check Specificity", clicked=self.start_check,
                                 toolTip="Count the other places each guide matches, here and in the background genome")
        self.add_button = add = QPushButton("Add Selected as Feature", clicked=lambda: self.add())
        self.table.itemSelectionChanged.connect(self._can_add)
        # progress and cancel of the automatic check of the first AUTO_CHECK guides
        self.progress = QProgressBar(textVisible=True, format="%v of %m guides checked")
        self.cancel = QPushButton("Cancel Check", clicked=self.stop_auto, toolTip="Stop the automatic specificity check")
        busy = QHBoxLayout()
        busy.addWidget(self.progress, 1)
        busy.addWidget(self.cancel)
        busy.setContentsMargins(0, 0, 0, 0)
        self.busy = QWidget()
        self.busy.setLayout(busy)
        keep = self.busy.sizePolicy()
        keep.setRetainSizeWhenHidden(True)   # its room stays when it hides: the table above does not jump at each check
        self.busy.setSizePolicy(keep)
        self.busy.hide()
        # Wrapped, and two lines tall from the start: a long message neither widens the window nor pushes the table up when it appears.
        self.status = QLabel(wordWrap=True, alignment=Qt.AlignLeft | Qt.AlignTop)   # (set_status escapes the text)
        self.status.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Preferred)
        self.status.setMinimumHeight(2 * self.status.fontMetrics().lineSpacing() + 2)
        layout = QVBoxLayout(self)
        layout.addLayout(top)
        layout.addWidget(self.genome_label)
        layout.addWidget(self.table, 1)
        layout.addWidget(self.busy)
        layout.addLayout(button_style.action_bar(self.status, self.check, final=add))
        # the cut goes with the tool, and so does a check still running
        self.destroyed.connect(lambda _=None, ed=editor, stop=self.stop: (ed.set_cut_marks("cas9", []), stop["event"].set()))
        # (not `self.done`: that would hide QDialog.done(), which Escape and the window's close button go through)
        self.relay = _Done(self)
        self.relay.finished.connect(self._checked)
        self.relay.chunk.connect(self._auto_chunk)
        self.relay.ended.connect(self._auto_ended)
        no_auto_default(self)
        find.setDefault(True)   # Enter in a field finds the guides, never adds one as a feature
        self.nuclease.currentIndexChanged.connect(self.reload)
        self.region.currentIndexChanged.connect(self.reload)
        self.update_genome_label()
        self.reload()

    # -- the reference genome: the window's Background genome box (shared with the Primers tool; the window calls this when it changes)
    def update_genome_label(self):
        g = genome()
        self.genome_label.setText(f"Background genome: {genome_label_text(g)}, shared with the Primers tool" if g is not None
                                  else f"Background genome: none ({WHERE_GENOME}), so only this sequence is checked")
        header = self.table.horizontalHeaderItem(7)
        if g is None:
            header.setText("Genome (no reference)")
            header.setToolTip(f"No background genome is chosen ({WHERE_GENOME}): the first guides are not checked automatically, "
                              "and this column stays empty. “Check Specificity” still counts the other sites in this sequence.")
        else:
            header.setText("Genome")
            header.setToolTip(f"Other sites in {genome_label_text(g)} by number of mismatches (0/1/2/…). The first {AUTO_CHECK} "
                              "guides of the list are counted automatically; “Check Specificity” does the rest.")

    def refresh(self):
        self.reload()   # after edits, once typing pauses

    # -- finding guides
    def reload(self):
        self.version += 1
        self.stop_auto(quiet=True)
        self.busy.hide()
        self._checking(False)
        self.editor.set_cut_marks("cas9", [])
        nuc, ed = NUCLEASES[self.nuclease.currentText()], self.editor
        selection = (ed.start, ed.end) if self.region.currentIndex() == 0 else None   # (up to 2 Mb: in a thread, behind a busy dialog if it takes a while)
        found, self.guides, seq, error = run_busy(self, "Finding guides…", lambda: find_guides(ed.doc, nuc, selection))
        self.specs = [None] * len(self.guides)
        self._fill()
        base = error or f"{plural(len(found), 'guide')} in {len(seq):,} bp" + (f"; the best {MAX_CANDIDATES} are listed" if len(found) > MAX_CANDIDATES else "")
        if note := ambiguity_note(seq):
            base += f". {note}"
        button_style.set_status(self.status, base + ".", "warn" if error else None)
        if self.guides and not error:
            self._auto_check(base)

    def _cells(self, g, spec, nuc, n):
        """[(text, sort key)] of the nine cells of a guide's row."""
        row = guide_row(nuc, g, spec, n)
        level, text = row["mark"], row["verdict"]
        here = "–" if spec is None else "/".join(map(str, spec.here))
        far = "–" if spec is None or spec.genome is None else "/".join(map(str, spec.genome))
        pam_guide = f"{g.pam} {g.guide}" if nuc.pam_first else f"{g.guide} {g.pam}"
        return [(f"{row['start']:,}–{row['end']:,}", g.start % n), ("→" if g.strand > 0 else "←", g.strand), (pam_guide, pam_guide),
                (f"{g.cut % n:,}", g.cut % n), (f"{g.gc} %", g.gc), (str(g.score), g.score),
                (here, counts_key(None if spec is None else spec.here)),
                (far, counts_key(None if spec is None else spec.genome)),
                (f"{MARKS[level][0]} {text}", (["info", "ok", "warn", "bad"].index(level), text))]

    def _set_row(self, r, i):
        """Write guide `i` into table row `r` (sorting must be off while rows are written)."""
        nuc, n, g, spec = NUCLEASES[self.nuclease.currentText()], self.editor.length, self.guides[i], self.specs[i]
        level = verdict(spec, g)[0]
        for c, (v, key) in enumerate(self._cells(g, spec, nuc, n)):
            item = self.table.put(r, c, v, key=key, right=c in (0, 3, 4, 5), number=i,
                                  tip=f"Sites by number of mismatches: 0/1/2/…; {nuc.name} {cut_text(nuc, g, n)}" if c in (6, 7) else "; ".join(g.notes))
            if c == 8:
                item.setForeground(QColor(MARKS[level][1]))

    def _fill(self):
        with self.table.refilling(len(self.guides)):
            for r in range(len(self.guides)):
                self._set_row(r, r)
        self._can_add()

    def _can_add(self):
        button_style.set_ready(self.add_button, self.selected_guides(), "Select a guide in the table first")

    def _checking(self, on):
        """Grey Check Specificity while a specificity check runs."""
        button_style.set_ready(self.check, not on, CHECKING)

    def _index(self, row):
        """The guide (index into self.guides) shown in table row `row`, or None."""
        i = self.table.data_row(row)
        return i if 0 <= i < len(self.guides) else None

    def _row_of(self, i):
        return self.table.row_of(i)

    def _select(self, i):
        if i is not None:
            g = self.guides[i]
            self.editor.select(g.start, g.end)
            self.editor.reveal.emit(g.start)
            nuc = NUCLEASES[self.nuclease.currentText()]
            n = self.editor.length
            ed = self.editor
            tip = lambda g=g, nuc=nuc: cas9_mark_tip(nuc, g.start % n, g.strand, n, ed.doc.sequence, f"gRNA {g.guide[:8]}")
            self.editor.set_cut_marks("cas9", [(g.cut, g.bottom, nuc.name, tip)])   # Cas9: the same place on both strands

    # -- specificity of the first guides, by itself, in a background thread (a genome takes a moment)
    def _auto_check(self, base):
        """Count the other sites of the first AUTO_CHECK guides, CHUNK at a time, so the table fills as results come in and a
        cancel is seen within a chunk. Needs a background genome (WHERE_GENOME); without one, nothing is done (the Genome
        column's header says so)."""
        ref = genome()
        if ref is None:
            button_style.set_status(self.status, base + f". No background genome is chosen ({WHERE_GENOME}), so specificity is not checked "
                                "automatically: press “Check Specificity” to count the other sites in this sequence.")
            return
        nuc, mm, version = NUCLEASES[self.nuclease.currentText()], self.max_mm.value(), self.version
        indices = list(range(min(AUTO_CHECK, len(self.guides))))
        guides = [self.guides[i] for i in indices]
        doc = self.editor.doc
        text, circular, name = doc.sequence(0, None), doc.circular, doc.name   # copied here, on the GUI thread
        stop = self.stop["event"] = threading.Event()
        self.progress.setRange(0, len(indices))
        self.progress.setValue(0)
        self.busy.show()
        self._checking(True)
        self.auto_base = base
        button_style.set_status(self.status, f"{base}. Checking the first {plural(len(indices), 'guide')} against this sequence and {ref.name}…")

        def emit(signal, *args):
            try:
                signal.emit(*args)
            except RuntimeError:
                pass   # the dialog is gone

        def work():
            try:
                for k in range(0, len(guides), CHUNK):
                    if stop.is_set():
                        raise Cancelled()
                    emit(self.relay.chunk, version, indices[k:k + CHUNK], scan(text, circular, name, guides[k:k + CHUNK], nuc, mm, ref, stop.is_set))
                emit(self.relay.ended, version, "")
            except Cancelled:
                emit(self.relay.ended, version, "cancelled")
            except Exception as e:   # shown in the status line, never lost in a thread
                emit(self.relay.ended, version, str(e) or type(e).__name__)

        threading.Thread(target=work, daemon=True).start()

    def stop_auto(self, quiet=False):
        """Cancel the automatic check (the button, or a new list of guides)."""
        self.stop["event"].set()
        if not quiet:
            button_style.set_status(self.status, "Cancelling the specificity check…")

    def _auto_chunk(self, version, indices, results):
        if version != self.version:
            return
        sorting = self.table.isSortingEnabled()
        self.table.setSortingEnabled(False)   # (writing a cell of the sorted column would move the row under us)
        for i, spec in zip(indices, results):
            self.specs[i] = spec
            row = self._row_of(i)
            if row is not None:
                self._set_row(row, i)
        self.table.setSortingEnabled(sorting)
        self.progress.setValue(self.progress.value() + len(indices))

    def _auto_ended(self, version, how):
        if version != self.version:
            return
        self.busy.hide()
        self._checking(False)
        done = sum(s is not None for s in self.specs)
        total = len(self.guides)
        if how and how != "cancelled":
            button_style.set_status(self.status, f"{self.auto_base}. The specificity check failed: {how}", "bad")
        else:
            button_style.set_status(self.status, f"{self.auto_base}. {done} of {total} checked" + (" (cancelled)" if how else "")
                                + (f"; press “Check Specificity” to count the other {total - done}." if done < total else "."))

    # -- specificity of all of them, on request
    def start_check(self):
        if not self.guides:
            return
        self.stop_auto(quiet=True)
        self.version += 1   # what the cancelled automatic check still sends (a chunk, its end) is then ignored: it would overwrite this check's status
        nuc, mm, version = NUCLEASES[self.nuclease.currentText()], self.max_mm.value(), self.version
        guides, doc, ref = list(self.guides), self.editor.doc, genome()
        self.busy.hide()
        self._checking(True)
        button_style.set_status(self.status, f"Checking {plural(len(guides), 'guide')} against this sequence" + (f" and {ref.name}…" if ref is not None else "…"))
        # shortcut: copies the sequence on the GUI thread, scans on another; an edit meanwhile only makes the result stale.
        text, circular, name = doc.sequence(0, None), doc.circular, doc.name

        def work():
            try:
                result = scan(text, circular, name, guides, nuc, mm, ref)
            except Exception as e:   # shown in the status line, never lost in a thread
                result = e
            try:
                self.relay.finished.emit(version, result)
            except RuntimeError:
                pass   # the dialog is gone

        threading.Thread(target=work, daemon=True).start()

    def _checked(self, version, result):
        if version != self.version:
            return   # the sequence or the options changed meanwhile (the buttons are those of the check that runs now)
        self._checking(False)
        if isinstance(result, Exception):
            button_style.set_status(self.status, f"The specificity check failed: {str(result) or type(result).__name__}", "bad")
            return
        self.guides, self.specs = ranked(self.guides, result)
        self._fill()
        good = sum(verdict(s, g)[0] == "ok" for s, g in zip(self.specs, self.guides))
        button_style.set_status(self.status, f"{good} of {plural(len(self.guides), 'guide')} {'has' if good == 1 else 'have'} no other site up to 2 mismatches. "
                            "Sites are counted as 0/1/2/… mismatches; best guides first.")

    # -- using a guide
    def selected_guides(self):
        """Indices (into self.guides) of the selected rows, in table order; the current row if nothing is selected."""
        rows = sorted({ix.row() for ix in self.table.selectedIndexes()}) or [self.table.currentRow()]
        return [i for i in (self._index(r) for r in rows) if i is not None]

    def feature_for(self, g):
        """The misc_feature (kind, location, qualifiers) that saves guide `g`: the button and the right-click menu both use this."""
        nuc = NUCLEASES[self.nuclease.currentText()]
        n = self.editor.length
        location = site_location(g.start % n, g.start % n + (g.end - g.start), g.strand, n)
        return ("misc_feature", location, [
            ("label", f"gRNA {g.guide[:8]}"),
            ("note", f"{nuc.name} guide {g.guide}, PAM {g.pam}; {cut_text(nuc, g, n)}; checklist score {g.score}"),
            (CAS9_KEY, cas9_qualifier(nuc))])   # the last one lets this program redraw protospacer, PAM and cut (see cut_sites.py)

    def add(self, indices=None):
        """Save guides as features: `indices` (into self.guides), else the selected rows."""
        indices = self.selected_guides() if indices is None else indices
        if not indices:
            button_style.set_status(self.status, "Select a guide in the table first.", "warn")
            return
        self.editor.add_features([self.feature_for(self.guides[i]) for i in indices])
        button_style.set_status(self.status, f"Added guide {self.guides[indices[0]].guide} as a feature." if len(indices) == 1
                                else f"Added {len(indices)} guides as features.", "ok")

    def build_menu(self, pos):
        """The right-click menu of the table at viewport position `pos` (None over no row); the row under the pointer joins the
        selection if it was not in it, as in any list."""
        item = self.table.itemAt(pos)
        if item is None:
            return None
        if not item.isSelected():
            self.table.selectRow(item.row())
        chosen = self.selected_guides()
        menu = QMenu(self.table)
        menu.addAction("Add as Feature" if len(chosen) == 1 else f"Add Selected as Features ({len(chosen)})",
                       lambda chosen=chosen: self.add(chosen))
        self.table.copy_action(menu)
        self.table.value_filter.cell_actions(menu, pos)   # show only / hide the value of the cell, as in the other tables
        return menu

    def _menu(self, pos):
        menu = self.build_menu(pos)
        if menu is not None:
            menu.exec(self.table.viewport().mapToGlobal(pos))
