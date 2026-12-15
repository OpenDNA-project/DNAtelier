"""Plasmid Checkup: trace the transcription units of a construct and say, for each CDS, whether it
should be expressed.

The checkup runs in four phases (checkup_phases.py) on a temporary copy of the document, each reading what the one before left: 1 the
auto-annotation (the Features Database and pLannotate, annotation.py) proposes features to add or update, 2 motifs propose promoters,
terminators and RBS, 3 the units and verdicts, 4 the plasmid checks. This module holds the rules of phases 2 to 4 and the pieces that
run them (judge, plasmid_checks, run). What a verdict reads is the features of the copy: promoter / terminator / RBS features (or
`regulatory` ones with a matching /regulatory_class), and polyA_signal for eukaryotic promoters. Phase 2 searches motifs, in bacterial terms:
  * sigma-70 promoters: -35 TTGACA, 15-19 bp spacer, -10 TATAAT (consensus of Harley & Reynolds
    1987), the conserved T-A...T of the -10 box required, an extended -10 (TG) counting extra;
  * intrinsic (rho-independent) terminators: a GC-rich hairpin followed by a T tract
    (d'Aubenton Carafa et al. 1990, simplified: perfect stem, G-T pairs allowed, no bulge);
  * ribosome binding sites: the Shine-Dalgarno AGGAGG (Shine & Dalgarno 1974) 4-20 bp before
    the start codon.

A transcription unit starts at a promoter (its 3' end, about where transcription starts) and runs
on its strand to the end of the first terminator downstream (around the plasmid if none, to the
end of a linear sequence). A CDS is expressed when a unit covers it whole, it has an RBS in
the transcript (bacterial promoters), and it reads from a start codon to a stop with no stop in
between. Promoters known to need an inducer or a special polymerase (lac / tac / trc, araBAD,
tet, T7...) are named in the notes. This is a check of the design, not a model of expression
levels: real terminators leak, and predicted elements are only motifs.

Everything is worked out on "oriented" coordinates: positions along the strand read 5'->3', so
the minus strand is handled like the plus strand of the reverse complement (x = length - pos).
"""
import re
from types import SimpleNamespace

import codon_usage
from checkup_names import ANIMAL, BACTERIA, EUKARYOTES, PLANT, POL3, YEAST, promoter_host, selection, terminator_host
import genetic_code
import tool_settings
from editor import COLOR_KEYS, reverse_complement, site_location
import units
import theme

TOOL = "Plasmid Checkup"
tool_settings.register(TOOL, [
    tool_settings.Param("predict", "Predict promoters, terminators and RBS from motifs", True,
                        tip="Off: phase 2 (Find Elements) proposes nothing; only the features of the document, with those you accept in phase 1, are used."),
    tool_settings.Param("library", "Use library parts (Detect Features)", True,
                        tip="Off: phase 1 (Annotate) proposes nothing."),
    tool_settings.Param("use_plannotate", "Also search with pLannotate (when installed)", True,
                        tip="Phase 1 also lists pLannotate's features (promoters, terminators, RBS, polyA signals, origins, genes), each ticked or not "
                            "like a library part. Needs \"Use library parts\"."),
    tool_settings.Param("min_promoter", "Predicted promoter: minimum score", 10, 8, 13,
                        tip="Bases matching the -35 TTGACA and -10 TATAAT boxes (12 = both perfect), +1 for an "
                            "extended -10 (TG), -0.5 per base the spacer is away from 17."),
    tool_settings.Param("min_stem", "Predicted terminator: minimum stem score", 18, 12, 40,
                        tip="Hairpin stem: 3 per G-C pair, 2 per A-T, 1 per G-T."),
    tool_settings.Param("rbs_reach", "RBS within", 20, 5, 50, suffix=" bp of the start codon"),
    tool_settings.Param("max_predict", "Predict only in sequences up to", 300, 10, 10_000, step=50, suffix=" kb",
                        tip="Motifs alone find many false hits in a genome; annotated elements are always used."),
])

PROMOTER, TERMINATOR, RBS, POLYA, ORIGIN, TSS, IRES = "promoter", "terminator", "RBS", "polyA_signal", "rep_origin", "TSS", "IRES"
IRES_NAME = r"\bIRES\d*\b"   # (an internal ribosome entry site: pLannotate's IRES, IRES2, FMDV IRES; EMCV IRES)
# An annotated transcription start: a feature of type TSS, or one named so (a misc_feature "+1", "TSS", "transcription start").
TSS_NAME = r"^\+1$|\bTSS\b|transcription start"
# Phage promoters whose +1 is fixed by their sequence: the first base after these (the G of ...TATA|GGG).
PHAGE_PLUS1 = {"T7": "TAATACGACTCACTATA", "T3": "AATTAACCCTCACTAAA", "SP6": "ATTTAGGTGACACTATA"}
TSS_REACH = 50   # bp after a promoter's end where an annotated TSS still counts as its +1
REGULATORY_CLASS = {"promoter": PROMOTER, "terminator": TERMINATOR, "ribosome_binding_site": RBS,
                    "polyA_signal_sequence": POLYA}
STARTS = {"ATG", "GTG", "TTG"}
STOPS = {"TAA", "TAG", "TGA"}
BOX35, BOX10, SD = "TTGACA", "TATAAT", "AGGAGG"
SPACERS = range(15, 20)
TSS_AFTER_10 = 7                # transcription starts ~7 bp after the -10 box
STEMS, LOOPS, TAIL = range(5, 15), range(3, 10), 8
PAIR_SCORE = {("G", "C"): 3, ("C", "G"): 3, ("A", "T"): 2, ("T", "A"): 2, ("G", "T"): 1, ("T", "G"): 1}

# Verdicts, best first.
YES, LIKELY, UNLIKELY, NO = "Expressed", "Likely", "Unlikely", "Not expressed"
VERDICT_COLORS = theme.Live({YES: "status_ok", LIKELY: "status_likely", UNLIKELY: "status_warn", NO: "status_bad"})

# Promoters needing something: (pattern on the label, note, repressor/activator CDS that makes it inducible).
REGULATED = [
    (r"\blacIq?\b", "", None),   # the lacI / lacIq promoters drive lacI itself: constitutive, no note
    (r"\bT7\b|T7 ?promoter|pT7", "needs T7 RNA polymerase (a DE3 host such as BL21(DE3))", None),
    (r"\bT3\b|\bSP6\b", "needs its phage RNA polymerase", None),
    (r"\blac|\btac\b|\btrc\b|lacUV5|Ptac|Ptrc|\bT5\b", "IPTG-inducible", r"\blacI"),
    (r"araBAD|\bpBAD|\bPBAD|\bara\b", "arabinose-inducible, glucose-repressed", r"\baraC"),
    (r"PLtetO|\btet|\bPtet", "anhydrotetracycline-inducible", r"\btetR"),
    (r"\bTRE|\btight TRE", "doxycycline-regulated (Tet-On / Tet-Off)", r"rtTA|\btTA|Tet-?On|Tet-?Off"),   # (TRE as a word start: not the middle of `streptomycin`)
    (r"\brha|PrhaB", "rhamnose-inducible", r"\brha[RS]"),
    (r"lambda P[LR]|λ ?P[LR]|\bP[LR]\b", "repressed by lambda cI (heat-inducible with cI857)", r"\bcI"),
]
# What a promoter or terminator works in (bacteria, or animal, yeast or plant cells) is in checkup_names. Eukaryotic promoters do
# nothing in bacteria and their units end at a polyA signal or a terminator of their own cell; the Pol III ones (U6, H1, 7SK:
# guide RNAs, shRNAs) are not translated.
FAR = 3000   # bp: a CDS this far from its promoter, with no terminator in between, gets a note
UTR_MAX = 500   # bp before a start codon searched for an upstream ATG

# Replication origins, by label: (pattern, name, host, copies per cell, incompatibility group, note). Copy numbers are the
# usual textbook values in E. coli; the group says which origins cannot be kept together in one cell. The first
# pattern that matches wins: specific names first, the generic ColE1-type one (a bare "ori") last. Any other "... ori" is
# not recognised: "origin not recognised by name" is better than a wrong group.
# Each pattern is matched as a word (re.IGNORECASE): `CEN` must not match inside "recent", `p15A` inside "p15Alpha".
ORIGINS = [
    (r"\bpUC\b", "pUC", BACTERIA, "500-700", "ColE1", "high copy (a pMB1 origin with the rop gene removed and a point "
     "mutation; temperature-dependent)"),
    (r"\bp15A\b", "p15A", BACTERIA, "10-12", "p15A", "compatible with ColE1-type origins"),
    (r"oriR101|pSC101.?ts|repA101", "pSC101 ts", BACTERIA, "~5", "pSC101", "temperature-sensitive: lost at 37-42 °C"),
    (r"\bpSC101\b", "pSC101", BACTERIA, "~5", "pSC101", "low copy; needs repA (a ts variant stops replicating at 42 °C)"),
    (r"\bR6K", "R6K", BACTERIA, "15-20", "R6K", "replicates only in a pir+ host (pir / pir116 strains) unless pir is on the plasmid"),
    (r"RK2|\bIncP", "RK2 (IncP)", BACTERIA, "4-7", "IncP", "broad host range; needs trfA"),
    (r"RSF1010|IncQ", "RSF1010 (IncQ)", BACTERIA, "10-12", "IncQ", "broad host range; needs repA, repB, repC"),
    (r"pBBR1", "pBBR1", BACTERIA, "~30", "pBBR1", "broad host range; needs its rep gene"),
    (r"pRO1600", "pRO1600", BACTERIA, "?", "pRO1600", "broad host range (from Pseudomonas); needs its rep gene"),
    (r"pVS1", "pVS1", BACTERIA, "?", "pVS1", "Pseudomonas / Agrobacterium; needs its rep gene"),
    (r"pSa\b", "pSa (IncW)", BACTERIA, "?", "IncW", "needs repA"),
    (r"CloDF13|\bCDF\b", "CloDF13", BACTERIA, "20-40", "CloDF13", "pCDF Duet vectors; compatible with ColE1-type origins"),
    (r"\bColA\b", "ColA", BACTERIA, "20-40", "ColA", "pCOLA Duet vectors; compatible with ColE1-type origins"),
    (r"\bRSF ori|RSF1030", "RSF1030", BACTERIA, "~100", "RSF1030", "pRSF Duet vectors (not the broad host range RSF1010)"),
    (r"\bN15\b", "N15", BACTERIA, "?", "N15", "the origin of the linear prophage N15"),
    (r"\bF ori|\boriS\b|\bori2\b|\bBAC\b|\bF plasmid", "F (BAC)", BACTERIA, "1", "IncF", "single copy; needs repE"),
    (r"^\s*oriV\s*$", "oriV (F or RK2)", BACTERIA, "?", "", "the name does not say whether this is the F plasmid's or RK2's oriV"),
    (r"\bAMA1\b", "AMA1", "Fungi", "?", "", "autonomous replication in Aspergillus"),
    (r"\bf1\b|f1.?ori|M13", "f1 / M13", "Phage", "—", "", "phage origin: single-stranded DNA with a helper phage, "
     "not plasmid replication"),
    (r"SV40.?ori|SV40 origin|ori.?SV40", "SV40 ori", ANIMAL, "—", "", "replicates only in cells expressing SV40 large T "
     "(COS-7, HEK293T)"),
    (r"\bEBV\b|\boriP\b", "EBV oriP", ANIMAL, "—", "", "episomal in cells expressing EBNA1"),
    (r"\b2[\s-]?(µ|u|um|micron)\b|\b2mu\b", "2µ", "Yeast", "~40", "", "yeast high copy"),
    (r"\bARS[0-9]*\b|\bCEN[0-9]*\b", "ARS / CEN", "Yeast", "1-2", "", "yeast low copy"),
    (r"\boriC\b", "oriC", BACTERIA, "1 (chromosome)", "", "the chromosome's own origin"),
    (r"pMB1|ColE1|pBR322|^\s*ori\s*$|high.copy", "pMB1 / ColE1", BACTERIA, "15-20 (500+ without rop)", "ColE1", ""),
]


# ---- coordinates --------------------------------------------------------------------------------------------------
def to_oriented(start, end, strand, n):
    """[start, end) on the sequence (end may pass the origin) -> [a, b) along `strand` read 5'->3'."""
    if strand > 0:
        return start, end
    a = (n - end) % n if n else 0
    return a, a + (end - start)


def to_genomic(a, b, strand, n):
    s = a % n if strand > 0 else (n - b) % n
    return s, s + (b - a)


class Strand:
    """One strand read 5'->3' (the reverse complement for the minus strand), with slicing across the origin."""

    def __init__(self, seq, strand, circular):
        seq = seq.upper()
        self.seq = seq if strand > 0 else reverse_complement(seq)
        self.n, self.strand, self.circular = len(seq), strand, circular

    def slice(self, a, b):
        n = self.n
        if not self.circular:
            return self.seq[max(0, a):max(0, min(b, n))]
        if b - a >= n:
            return self.seq
        length = b - a
        a %= n
        b = a + length
        return self.seq[a:b] if b <= n else self.seq[a:] + self.seq[:b - n]

    def extended(self, pad):
        """(sequence padded with `pad` bases from the other end when circular, offset of position 0 in it)."""
        if not self.circular or self.n < 2 * pad:
            return self.seq, 0
        return self.seq[-pad:] + self.seq + self.seq[:pad], pad

    def distance(self, frm, to):
        """Bases from oriented `frm` to `to` going downstream; None if `to` is upstream on a linear sequence."""
        d = to - frm
        if self.circular:
            return d % self.n
        return d if d >= 0 else None


# ---- elements -----------------------------------------------------------------------------------------------------
def element(kind, start, end, strand, label, origin, detail="", feature=None, score=None, partial=False):
    """`origin`: where the element came from: "annotated" (the file's own), "library", "pLannotate" or "predicted" (see origin_of). `partial`: a
    fragment of a part (pLannotate's "(fragment)"): listed, but it starts and ends nothing."""
    return SimpleNamespace(kind=kind, start=start, end=end, strand=strand, label=label, origin=origin, detail=detail,
                           feature=feature, score=score, partial=partial)


def feature_kind(f):
    """PROMOTER / TERMINATOR / RBS / POLYA for a feature that is one, else None."""
    if f.kind in (PROMOTER, TERMINATOR, RBS, POLYA):
        return f.kind
    if f.kind == "regulatory":
        cls = next((v for k, v in f.qualifiers if k == "regulatory_class"), None)
        return REGULATORY_CLASS.get((cls or "").strip())
    return None


PLANNOTATE = "pLannotate"   # the `origin` of an element pLannotate found


def origin_of(f):
    """Where a feature came from, as the phases write it in its /note: "pLannotate" (detected by pLannotate), "library" (detected: ... to a library
    part), "predicted" (predicted: the motifs), else "annotated"."""
    for k, v in f.qualifiers:
        if k == "note":
            if v.startswith("detected by pLannotate"):
                return PLANNOTATE
            if v.startswith("detected:"):
                return "library"
            if v.startswith("predicted:"):
                return "predicted"
    return "annotated"


def annotated_elements(editor):
    """The elements of the document's (or the working copy's) features: promoters, terminators, RBS, polyA signals, IRES, transcription starts and origins."""
    n, circ = editor.length, editor.doc.circular
    out = []
    for f in editor.features:
        if not f.spans:   # (a remote location: no base of this record)
            continue
        kind = feature_kind(f)
        if not kind and f.kind in ("misc_feature", "regulatory", "misc_RNA", "5'UTR") and re.search(IRES_NAME, f.label or "", re.IGNORECASE):
            kind = IRES
        if not kind and (f.kind == TSS or re.search(TSS_NAME, f.label or "", re.IGNORECASE)) \
                and f.kind in (TSS, "misc_feature", "regulatory", "misc_signal"):
            kind = TSS
        if kind or f.kind == ORIGIN:
            kind = kind or ORIGIN
            s, e = units.extent(f, n, circ)
            for strand in ([f.strand] if f.strand else [1, -1]):   # no direction: acts on both strands
                out.append(element(kind, s, e, strand, f.label, origin_of(f), feature=f.index, partial=(f.label or "").endswith("(fragment)")))
    return out


def check(severity, text, where=None):
    """A plasmid check: severity "warning" or "info", its text, and `where` (0-based start, end on the sequence) when it points at a place."""
    return SimpleNamespace(severity=severity, text=text, where=where)


def matches(a, b):
    return sum(x == y for x, y in zip(a, b))


def predict_promoters(st, min_score):
    """Sigma-70 promoters on one strand: SimpleNamespace(a, b, score, detail) in oriented coordinates, the best one
    kept where several overlap."""
    seq, off = st.extended(60)
    found = []
    for m in re.finditer(r"(?=TA...T)", seq):
        i10 = m.start()
        if not off <= i10 < off + st.n:
            continue
        m10 = matches(seq[i10:i10 + 6], BOX10)
        extended = seq[i10 - 3:i10 - 1] == "TG" if i10 >= 3 else False
        best = None
        for spacer in SPACERS:
            i35 = i10 - spacer - 6
            if i35 < 0:
                continue
            box = seq[i35:i35 + 6]
            m35 = matches(box, BOX35)
            if m35 < 3:
                continue
            score = m10 + m35 + extended - 0.5 * abs(spacer - 17)
            if best is None or score > best[0]:
                best = (score, i35, spacer, box, m35)
        if best and best[0] >= min_score:
            score, i35, spacer, box, m35 = best
            detail = (f"-35 {box} ({m35}/6), spacer {spacer} bp, -10 {seq[i10:i10 + 6]} ({m10}/6)"
                      f"{', extended -10' if extended else ''}")
            found.append(SimpleNamespace(a=i35 - off, b=i10 + 6 + TSS_AFTER_10 - off, score=score, detail=detail))
    return best_of(found)


def stem_at(seq, e, k, loop):
    """Score, G-C pairs and G-T pairs of a stem of `k` pairs whose right arm ends at `e` (exclusive) after a loop of
    `loop` bases; None if a base does not pair."""
    left = e - 2 * k - loop
    if left < 0:
        return None
    score = gc = gt = 0
    for t in range(k):
        pair = (seq[left + t], seq[e - 1 - t])
        s = PAIR_SCORE.get(pair)
        if s is None:
            return None
        score += s
        gc += s == 3
        gt += s == 1
    return score, gc, gt


def predict_terminators(st, min_stem):
    """Intrinsic terminators on one strand: a hairpin (stem >= 5 pairs, >= 3 G-C, at most one G-T) ending 0-2 bases
    before a T tract (>= 5 T in 8 bases, starting with T)."""
    seq, off = st.extended(60)
    found = []
    for m in re.finditer(r"(?<!T)(?=T)", seq):
        j = m.start()
        if not off <= j < off + st.n:
            continue
        tail = seq[j:j + TAIL].count("T")
        if tail < 5:
            continue
        best = None
        for e in range(j - 2, j + 1):
            for k in STEMS:
                for loop in LOOPS:
                    got = stem_at(seq, e, k, loop)
                    if got and got[1] >= 3 and got[2] <= 1 and got[0] >= min_stem and (best is None or got[0] > best[0]):
                        best = (got[0], e, k, loop, got[1])
        if best:
            score, e, k, loop, gc = best
            found.append(SimpleNamespace(a=e - 2 * k - loop - off, b=j + TAIL - off, score=score + tail,
                                         detail=f"hairpin {k} bp ({gc} G-C), loop {loop}, T tract {tail}/{TAIL}"))
    return best_of(found)


def best_of(found):
    """The best-scoring of overlapping predictions."""
    kept = []
    for h in sorted(found, key=lambda h: -h.score):
        if not any(h.a < k.b and k.a < h.b for k in kept):
            kept.append(h)
    return sorted(kept, key=lambda h: h.a)


def sd_match(st, cds_start, reach):
    """Best Shine-Dalgarno match in the `reach` bases before the start codon (ending >= 4 bases before it):
    (matching bases of AGGAGG, oriented start, end) or None."""
    window_a = cds_start - reach if st.circular else max(0, cds_start - reach)   # a line's slice starts at base 0
    window = st.slice(window_a, cds_start - 4)
    best = None
    for i in range(len(window) - len(SD) + 1):
        m = matches(window[i:i + 6], SD)
        if best is None or m > best[0]:
            best = (m, window_a + i, window_a + i + 6)
    return best


def overlaps_any(el, others, n):
    """`el` covers mostly the same bases as one of `others` (same kind and strand)."""
    for o in others:
        if o.kind == el.kind and o.strand == el.strand:
            ov = min(el.end, o.end) - max(el.start, o.start)
            if n:   # also compare across the origin
                ov = max(ov, min(el.end, o.end + n) - max(el.start, o.start + n),
                         min(el.end + n, o.end) - max(el.start + n, o.start))
            if ov > 0.5 * min(el.end - el.start, o.end - o.start):
                return True
    return False


# ---- transcription units and verdicts -----------------------------------------------------------------------------
def regulation_notes(label, cds_labels):
    """Notes on what a promoter needs, naming the repressor / activator when the plasmid carries it."""
    out = []
    for pattern, note, partner in REGULATED:
        if re.search(pattern, label or "", re.IGNORECASE):
            if partner:
                have = next((c for c in cds_labels if re.search(partner, c, re.IGNORECASE)), None)
                note += f" ({have} on the plasmid)" if have else " (the host must provide the regulator)"
            if note:
                out.append(note)
            break
    return out


def ends_unit(t, host):
    """Whether `t` ends a unit of a promoter of `host`. Bacterial RNA polymerase reads through polyA signals and eukaryotic
    terminators (yeast CYC1, plant NOS...); a polyA signal ends the unit of any eukaryotic promoter (approximately: it works
    across kingdoms), a terminator only the units of the cell it belongs to, and bacterial terminators none of them."""
    if t.partial:
        return False
    if t.kind == POLYA:
        return host != BACTERIA
    return t.kind == TERMINATOR and terminator_host(t.label) == host


def oriented_of(el, n):
    return to_oriented(el.start, el.end, el.strand, n)


def transcription_units(elements, strands, cds_labels):
    """One unit per promoter: SimpleNamespace(promoter, strand, a, b (oriented: promoter start to terminator end),
    terminator or None, eukaryotic, pol3, notes (what the promoter needs: stated once, here, not on each CDS), ending,
    ending_detail). The first terminator downstream of the transcription start (the promoter's 3' end) ends it."""
    units = []
    for el in elements:
        if el.kind != PROMOTER or el.partial:
            continue
        st = strands[el.strand]
        n = st.n
        start, tss = oriented_of(el, n)
        exact = exact_tss(el, st, elements)
        if exact is not None:
            tss = exact
        host, polymerase = promoter_host(el.label)
        euk = host != BACTERIA
        best = None
        for t in elements:
            if t.strand != el.strand or not ends_unit(t, host):
                continue
            ta, tb = oriented_of(t, n)
            d = st.distance(tss, ta)
            if d is not None and (best is None or d < best[0]) and d < n:
                best = (d, t, tb - ta)
        if best:
            d, term, tlen = best
            b = tss + d + tlen
        else:
            b = start + n if st.circular else n
        notes = regulation_notes(el.label, cds_labels)
        term = best[1] if best else None
        ending, ending_detail = termination(term, euk, st)
        # The unit starts with its promoter: where transcription starts inside an annotated promoter is not known
        # (many annotations run up to the RBS), so a CDS or RBS inside the promoter counts as transcribed. `tss`: +1.
        units.append(SimpleNamespace(promoter=el, strand=el.strand, a=start, b=b, tss=tss, tss_exact=exact is not None,
                                     terminator=term,
                                     eukaryotic=euk, host=host, pol3=polymerase == POL3,
                                     notes=notes, ending=ending, ending_detail=ending_detail))
    return units


def exact_tss(promoter, st, elements):
    """The oriented position of +1 when it is known to the base, else None: an annotated TSS on the promoter's strand,
    inside it or up to TSS_REACH bp after it; or the fixed +1 of a T7 / T3 / SP6 promoter found in its sequence. Where
    +1 is only estimated (a promoter's 3' end, ~7 bp after a predicted -10 box) there is none."""
    n = st.n
    a, b = oriented_of(promoter, n)
    for t in elements:
        if t.kind == TSS and t.strand == promoter.strand:
            ta, _ = oriented_of(t, n)
            d = st.distance(a, ta)
            if d is not None and d <= b - a + TSS_REACH:
                return a + d
    lo = a - 5 if st.circular else max(0, a - 5)   # a line's slice starts at its first base
    window = st.slice(lo, b + 5)
    for box in PHAGE_PLUS1.values():
        i = window.find(box)
        if i >= 0:
            return lo + i + len(box)
    return None


def termination(term, eukaryotic, st):
    """(short word, detail) on how a unit ends. For bacteria, the terminator is searched for the
    hairpin + T tract of an intrinsic terminator (with phase 2's settings): found, it is "intrinsic";
    not found, it may be rho-dependent (or not a terminator at all), which this check cannot tell."""
    if term is None:
        return "runs on", ("no terminator: transcription runs around the whole plasmid" if st.circular
                           else "no terminator: transcription runs to the end of the sequence")
    if term.kind == POLYA:
        return "polyA", f"polyA signal ({term.label}): cleavage and polyadenylation"
    if eukaryotic:
        return "terminator", f"eukaryotic terminator ({term.label})"
    a, b = oriented_of(term, st.n)
    piece = Strand(st.slice(a - 10, b + 10), 1, False)
    hits = predict_terminators(piece, tool_settings.value(TOOL, "min_stem"))
    if hits:
        return "intrinsic", f"intrinsic (rho-independent): {term.label}, {hits[0].detail}"
    return "rho-dependent?", (f"no hairpin and T run found in {term.label}: not shown to be intrinsic; it may depend on rho, "
                              f"or not be a terminator")


def cds_oriented(f, n, circular):
    s, e = units.extent(f, n, circular)
    return to_oriented(s, e, f.strand or 1, n)


def cds_bases(f, st):
    """The coding bases of a CDS read 5'->3' on its strand `st`: its parts one after the other (what lies between two parts of a
    join, an intron, is not read)."""
    parts = units.spans(f, st.n, st.circular)   # (in the order of the top strand: complement(join(a,b)) reads b, then a)
    return "".join(st.slice(*to_oriented(s, e, f.strand or 1, st.n)) for s, e in (parts if (f.strand or 1) > 0 else reversed(parts)))


def protein_problems(dna, start_ok=False, stop_ok=False):
    """Problems of a coding sequence read from its first base: no start / no stop / a stop before the end. The stop codons
    are those of the genetic code chosen in Tools > Settings (the start codons stay the bacterial ATG / GTG / TTG). A part
    of a 2A polyprotein has no start (`start_ok`, it follows a 2A peptide) or no stop (`stop_ok`, a 2A peptide follows)."""
    code = genetic_code.codon_map()
    out = []
    if dna[:3] not in STARTS and not start_ok:
        out.append(f"starts with {dna[:3] or 'nothing'}, not a start codon")
    if len(dna) % 3:
        out.append(f"length {len(dna)} is not a multiple of 3")
    codons = [dna[i:i + 3] for i in range(0, len(dna) - 2, 3)]
    early = next((i for i, c in enumerate(codons if stop_ok else codons[:-1]) if code.get(c) == "*"), None)
    if early is not None:
        out.append(f"stop codon at codon {early + 1} of {len(codons)}: truncated protein")
    if codons and code.get(codons[-1]) != "*" and not stop_ok:
        out.append("does not end with a stop codon")
    forbidden = sorted({c for c in codons if code.get(c) == genetic_code.REMOVED})   # a recoded organism does not use them
    if forbidden:
        out.append(f"uses codons this genetic code does not use: {', '.join(forbidden)}")
    return out


LOW_CAI = 0.5      # a coding sequence below this codon adaptation index gets a note
MANY_RARE = 0.05   # ... and one with this share of rare codons or more


def codon_notes(dna):
    """Notes on how well the codons of a coding sequence suit the codon usage table chosen in Tools > Settings (empty when it
    suits it, or when no table is available): the adaptation index, and the rare codons."""
    table = codon_usage.active()
    index = codon_usage.cai(dna, table) if table is not None else None
    if index is None:
        return []
    rare = codon_usage.rare_codons(dna, table)
    scored = max(1, len(dna) // 3)
    if index >= LOW_CAI and len(rare) / scored < MANY_RARE:
        return []
    shown = ", ".join(dict.fromkeys(c for _, c in rare[:50]))
    return [f"codon adaptation index {index:.2f} for {table.name}" + (f", {len(rare)} rare codons ({shown})" if rare else "")]


def kozak(st, a, host=ANIMAL):
    """Context of a start codon at oriented `a`: (score 0-2, text). Animal and plant cells (Kozak): the purine at -3 and the G at
    +4 matter most (gccRccATGG). Yeast, approximately: an A at -3 and at -1."""
    m3, p4 = st.slice(a - 3, a - 2), st.slice(a + 3, a + 4)
    if host == YEAST:
        score, name = (m3 == "A") + (st.slice(a - 1, a) == "A"), "A-rich"
    else:
        score, name = (m3 in "AG" and m3 != "") + (p4 == "G"), "Kozak"
    return score, f"{st.slice(a - 6, a).lower()}{st.slice(a, a + 4)} ({['weak', 'adequate', 'strong'][score]} {name})"


# A CDS's reasons are told most important first: what decided the verdict, then the doubts, then the notes (inside a tier in
# the order they were found). What is true of the whole unit (its inducer, how it ends) is on the unit, not repeated here.
DECIDED, DOUBT, NOTE = 0, 1, 2
DEMOTED = {YES: UNLIKELY, LIKELY: UNLIKELY}   # the verdict of a CDS with coding problems


def ordered(reasons):
    """The texts of [(tier, text)]: the DECIDED ones, then the DOUBT ones, then the NOTE ones."""
    return [text for _, text in sorted(reasons, key=lambda r: r[0])]   # (sorted keeps the order inside a tier)


PROMOTER_OF = {BACTERIA: "bacterial", ANIMAL: "animal-cell", YEAST: "yeast", PLANT: "plant"}
NO_END = {ANIMAL: "no polyA signal downstream: the mRNA is not polyadenylated",
          PLANT: "no polyA signal or terminator downstream: the mRNA is not polyadenylated",
          YEAST: "no terminator downstream: the mRNA is not cleanly ended"}


def reaching(units, host, st, a, length):
    """(covering, partial), each (distance, unit) or None: of the units of `host` on `st`, the closest one that reaches the start of a CDS at oriented `a`
    and covers all of its `length`, and the closest one that stops inside it."""
    covering, partial = None, None
    for u in units:
        if u.strand != st.strand or u.host != host:
            continue
        d = st.distance(u.a, a)
        if d is None or d >= u.b - u.a:
            continue
        if d + length <= u.b - u.a:
            if covering is None or d < covering[0]:
                covering = (d, u)
        elif partial is None or d < partial[0]:
            partial = (d, u)
    return covering, partial


def check_host(f, host, units, elements, strands, reach, followed=False, others=()):
    """SimpleNamespace(verdict, unit, rbs, reasons) of one CDS in one host: only the units of that host's promoters.
    `followed`: a 2A peptide follows the CDS, so it needs no stop. `others`: [(label, oriented start, oriented end)] of
    the other CDSs on its strand (a eukaryotic mRNA is read from its first CDS: a second one needs an IRES)."""
    strand = f.strand or 1
    st = strands[strand]
    n = st.n
    a, b = cds_oriented(f, n, st.circular)
    length = b - a
    euk = host != BACTERIA
    coding = cds_bases(f, st)
    problems = protein_problems(coding, stop_ok=followed)
    reasons = []   # [(tier, text)]
    covering, partial = reaching(units, host, st, a, length)
    rbs = None
    if covering is None:
        if partial:
            u = partial[1]
            reasons.append((DECIDED, f"the transcript from {u.promoter.label} ends at "
                                     f"{u.terminator.label if u.terminator else 'the end of the sequence'}, inside the CDS"))
        else:
            blocked = blocked_by(a, strand, elements, strands, host)
            reasons.append((DECIDED, f"no {PROMOTER_OF[host]} promoter upstream on this strand" + (f": {blocked}" if blocked else "")))
        return SimpleNamespace(verdict=NO, unit=None, rbs=None, reasons=ordered(reasons) + problems)
    d, unit = covering
    if unit.pol3:
        return SimpleNamespace(verdict=NO, unit=unit, rbs=None, reasons=[
            f"{unit.promoter.label} drives a guide RNA or shRNA (Pol III): it is not translated"])
    if euk:
        score, text = kozak(st, a, host)
        rbs = SimpleNamespace(label=text, origin="sequence", detail=text, weak=score == 0, oriented=(a - 6, a + 4),
                              element=None)
        verdict = YES if score else LIKELY
        if not score:
            reasons.append((DOUBT, f"start codon context {text}"))
        if not unit.terminator:
            reasons.append((DECIDED, NO_END[host]))
            verdict = UNLIKELY
        before = previous_cds(a, unit, others, st)
        if before is None:
            up = upstream_atg(st, a, unit, host)
            if up:
                reasons.append((DOUBT, up))
                verdict = {YES: LIKELY}.get(verdict, verdict)
        elif not ires_between(before[2], a, strand, elements, st):
            reasons.append((DECIDED, f"second CDS of the mRNA from {unit.promoter.label}: no IRES or 2A peptide between it and "
                                     f"{before[0]}, so ribosomes mostly translate only {before[0]}"))
            verdict = UNLIKELY
    else:
        rbs = find_rbs(a, strand, elements, st, reach)
        if rbs is None:
            reasons.append((DECIDED, "no RBS before the start codon"))
            verdict = UNLIKELY
        else:
            ra, _ = rbs.oriented
            from_start = st.distance(unit.a, ra)
            if from_start is None or from_start > d:
                reasons.append((DECIDED, f"the RBS ({rbs.label}) lies before the transcription start, so it is not in the mRNA"))
                verdict = UNLIKELY
            else:
                verdict = YES
    if not unit.terminator:
        if d > FAR:
            reasons.append((NOTE, f"{d / 1000:.1f} kb downstream of {unit.promoter.label}, with no terminator in between"))
    elif euk and unit.b - unit.a > FAR:
        reasons.append((NOTE, f"{unit.terminator.label} is {(unit.b - unit.a) / 1000:.1f} kb from {unit.promoter.label}: a very long transcript"))
    if problems:
        reasons += [(DECIDED, p) for p in problems]
        verdict = DEMOTED.get(verdict, verdict)
    reasons += [(NOTE, x) for x in codon_notes(coding)]
    return SimpleNamespace(verdict=verdict, unit=unit, rbs=rbs, reasons=ordered(reasons))


def previous_cds(a, unit, others, st):
    """(label, start, end) of the CDS just before the CDS starting at oriented `a` on the same mRNA (it starts in `unit` and
    ends before `a`), or None when this one is the first."""
    best, here = None, st.distance(unit.a, a)   # (positions counted from the start of the unit: a CDS before this one has a smaller one)
    for label, pa, pb in others:
        first, last = st.distance(unit.a, pa), st.distance(unit.a, pb)
        if None not in (here, first, last) and first < here and last <= here and (best is None or here - last < best[0]):
            best = (here - last, (label, pa, pb))
    return best[1] if best else None


def ires_between(pb, a, strand, elements, st):
    """An IRES on `strand` between oriented `pb` (the end of the CDS before) and `a`."""
    n, span = st.n, st.distance(pb, a)
    for el in elements:
        if el.kind == IRES and el.strand == strand:
            d = st.distance(pb, oriented_of(el, n)[0])
            if d is not None and d < span:
                return True
    return False


def upstream_atg(st, a, unit, host):
    """A note on the first ATG in the 5' UTR (from +1, at most UTR_MAX bases) of the CDS at oriented `a` whose context is adequate or
    strong: it may take ribosomes before the real start (a weak one is skipped over). "" when there is none."""
    d = st.distance(unit.tss, a)
    if not d:
        return ""
    lo = a - min(d, UTR_MAX)
    region = st.slice(lo, a)
    for i in range(len(region) - 2):
        if region[i:i + 3] == "ATG":
            score, text = kozak(st, lo + i, host)
            if score:
                frame = "in frame" if (a - lo - i) % 3 == 0 else "out of frame"
                return f"upstream ATG {a - lo - i} bp before the start codon, {frame}, {text}: ribosomes may start there instead"
    return ""


RANK = {YES: 0, LIKELY: 1, UNLIKELY: 2, NO: 3}


def check_cds(f, units, elements, strands, reach, hosts=(BACTERIA,), followed=False, by_host=None, others=()):
    """SimpleNamespace(feature, hosts {host: check_host result}, host (the best one), verdict, unit, rbs, reasons) for
    one CDS; verdict / unit / rbs / reasons are those of the host where it does best (bacteria on a tie). `by_host`
    gives the per-host results ready made (a CDS read through a 2A peptide)."""
    by_host = by_host or {h: check_host(f, h, units, elements, strands, reach, followed, others) for h in hosts}
    best = min(hosts, key=lambda h: RANK[by_host[h].verdict])
    r = by_host[best]
    return SimpleNamespace(feature=f, hosts=by_host, host=best, verdict=r.verdict, unit=r.unit, rbs=r.rbs,
                           reasons=r.reasons)


def find_rbs(cds_a, strand, elements, st, reach):
    """The RBS of a CDS starting at oriented `cds_a`: an RBS element ending within `reach` bases before it, or None.
    SimpleNamespace(label, origin, detail, weak, oriented, element). (The Shine-Dalgarno motif is searched in phase 2, predicted_rbs.)"""
    n = st.n
    for el in elements:
        if el.kind == RBS and el.strand == strand and not el.partial:
            ra, rb = oriented_of(el, n)
            gap = st.distance(rb, cds_a)
            if gap is not None and (gap <= reach or gap > n - 3):   # a few bases of overlap are fine
                return SimpleNamespace(label=el.label, origin=el.origin, detail=el.detail, weak=False, oriented=(ra, rb),
                                       element=el)
    return None


def predicted_rbs(cds_features, two_a, units, elements, strands, circ):
    """The Shine-Dalgarno sites (>= 4 of 6 bases of AGGAGG within the RBS reach before the start; 4 is weak) of the CDSs that a bacterial unit
    reaches whole and that have no RBS element: [element] (origin "predicted"). A CDS read through a 2A peptide has none to find."""
    after, _ = two_a_links(cds_features, two_a, strands, circ)
    reach, out = tool_settings.value(TOOL, "rbs_reach"), []
    for f in cds_features:
        strand = f.strand or 1
        st = strands[strand]
        a, b = cds_oriented(f, st.n, circ)
        if id(f) in after or reaching(units, BACTERIA, st, a, b - a)[0] is None or find_rbs(a, strand, elements, st, reach):
            continue
        m = sd_match(st, a, reach)
        if m and m[0] >= 4:
            detail = f"{st.slice(m[1], m[2])} ({m[0]}/6 of AGGAGG), {a - m[2]} bp before the start"
            s, e = to_genomic(m[1], m[2], strand, st.n)
            out.append(element(RBS, s, e, strand, "predicted RBS", "predicted", detail, score=m[0]))
    return out


def blocked_by(cds_a, strand, elements, strands, host=BACTERIA):
    """A promoter upstream whose transcript a terminator stops before the CDS: "P blocked by T", else ""."""
    st = strands[strand]
    n = st.n
    best = None
    for p in elements:
        if p.kind == PROMOTER and not p.partial and p.strand == strand and promoter_host(p.label)[0] == host:
            d = st.distance(oriented_of(p, n)[1], cds_a)
            if d is not None and d < n and (best is None or d < best[0]):
                best = (d, p)
    if not best:
        return ""
    d, p = best
    tss = oriented_of(p, n)[1]
    for t in elements:
        if t.strand == strand and ends_unit(t, host):
            td = st.distance(tss, oriented_of(t, n)[0])
            if td is not None and td < d:
                return f"{p.label} is stopped by {t.label} before it"
    return ""


TWO_A = r"\b[TPEF]2A\b|\b2A\b"   # the 2A peptides T2A, P2A, E2A, F2A: one ORF is cleaved in two at them
TWO_A_GAP = 30   # bp: the most between a CDS and its 2A peptide (a linker), in frame


def two_a_links(cds_features, two_a, strands, circ):
    """({id(CDS after a 2A): (the CDS before it, the 2A)}, {id(CDS followed by a 2A)}): a 2A joins the CDS ending just before
    it and the one starting just after it (at most TWO_A_GAP bp away, a whole number of codons), on the same strand."""
    after, before = {}, set()
    for t in two_a:
        strand = t.strand or 1
        st = strands[strand]
        ta, tb = cds_oriented(t, st.n, circ)
        ends, starts = {}, {}
        for f in cds_features:
            if (f.strand or 1) != strand:
                continue
            a, b = cds_oriented(f, st.n, circ)
            ends[f.label, id(f)] = (st.distance(b, ta), f)
            starts[f.label, id(f)] = (st.distance(tb, a), f)
        near = lambda d: d is not None and d <= TWO_A_GAP and d % 3 == 0   # noqa: E731
        head = min((v for v in ends.values() if near(v[0])), key=lambda v: v[0], default=None)
        tail = min((v for v in starts.values() if near(v[0])), key=lambda v: v[0], default=None)
        if head:
            before.add(id(head[1]))
            if tail and tail[1] is not head[1]:
                after[id(tail[1])] = (head[1], t)
    return after, before


def check_all_cds(cds_features, two_a, units, elements, strands, reach, hosts, circ):
    """check_cds for every CDS in order; one that follows a 2A peptide is not judged alone: it is the same protein as the CDS
    before it, so it takes that one's verdict (and only has its own coding problems)."""
    after, before = two_a_links(cds_features, two_a, strands, circ)
    done = {}
    where = {id(f): (f.label,) + cds_oriented(f, strands[f.strand or 1].n, circ) for f in cds_features}
    others_of = lambda f: [where[id(g)] for g in cds_features if g is not f and (g.strand or 1) == (f.strand or 1)]   # noqa: E731

    def judge(f):
        if id(f) in done:
            return done[id(f)]
        if id(f) not in after:
            done[id(f)] = check_cds(f, units, elements, strands, reach, hosts, id(f) in before, others=others_of(f))
            return done[id(f)]
        head, t = after[id(f)]
        problems = protein_problems(cds_bases(f, strands[f.strand or 1]), start_ok=True, stop_ok=id(f) in before)
        by_host = {}
        for h, r in judge(head).hosts.items():
            verdict = DEMOTED.get(r.verdict, r.verdict) if problems else r.verdict
            reasons = [f"one protein with {head.label}, cut at the {t.label} peptide: same transcript, same verdict"] + problems
            by_host[h] = SimpleNamespace(verdict=verdict, unit=r.unit, rbs=None, reasons=reasons)
        done[id(f)] = check_cds(f, units, elements, strands, reach, hosts, by_host=by_host)
        return done[id(f)]

    return [judge(f) for f in cds_features]


def judge(editor):
    """Phase 3, the units and the verdicts, from the features of `editor` (the working copy of the phases, or any document): SimpleNamespace(elements,
    units, cds, strands, hosts). Only what the features say is read: an element is there or it is not."""
    seq, circ = editor.doc.sequence(), editor.doc.circular
    strands = {1: Strand(seq, 1, circ), -1: Strand(seq, -1, circ)}
    elements = annotated_elements(editor) if editor.length else []
    cds_features, two_a = split_cds(editor)
    labels = [f.label for f in cds_features]
    units = transcription_units(elements, strands, labels)
    reach = tool_settings.value(TOOL, "rbs_reach")
    # A cell is a host of its own only when the plasmid has a promoter of it.
    hosts = (BACTERIA,) + tuple(h for h in EUKARYOTES if any(u.host == h for u in units))
    cds = check_all_cds(cds_features, two_a, units, elements, strands, reach, hosts, circ)
    for u in units:
        u.cds = [c.feature.label for c in cds if any(h.unit is u for h in c.hosts.values())]
    elements.sort(key=lambda e: (e.start, e.kind))
    return SimpleNamespace(elements=elements, units=units, cds=cds, strands=strands, hosts=hosts)


def split_cds(editor):
    """([the CDS features], [the 2A peptides]) of the features of `editor`: a 2A peptide is not a gene, so it is not in the first list, and neither is
    a fragment of a gene (pLannotate's "(fragment)": not a protein the plasmid makes)."""
    every_cds = [f for f in editor.features if f.kind == "CDS" and not (f.label or "").endswith("(fragment)")]
    two_a = [f for f in every_cds if re.search(TWO_A, f.label or "", re.IGNORECASE)]
    return [f for f in every_cds if f not in two_a], two_a


def plasmid_checks(editor, r, said=()):
    """Phase 4, the replication origins and the plasmid checks (see check), warnings first, from the verdicts `r` (judge) of `editor`:
    (origins, origin_notes, checks). `said`: checks already made (what happened to pLannotate in phase 1)."""
    checks = list(said)
    seen = set()
    for e in r.elements:   # (a fragment of a part is listed but counted for nothing: one check each)
        if e.partial and (e.kind, e.start, e.end) not in seen:
            seen.add((e.kind, e.start, e.end))
            what = "origin" if e.kind == ORIGIN else e.kind
            checks.append(check("warning", f"partial {e.label}: a fragment of {'an' if what[0] in 'aeiou' else 'a'} {what} is not counted"))
    circ = editor.doc.circular
    origins, origin_notes = check_origins(r.elements, [c.feature.label for c in r.cds], circ)
    checks += [check("info" if x.startswith("origins of different groups") else "warning", x) for x in origin_notes]
    checks += selection_checks(r.cds, origins, r.hosts) + interference_checks(r.units, r.elements, r.cds, r.strands, circ)
    checks.sort(key=lambda c: c.severity != "warning")   # (warnings first, the order kept inside each)
    return origins, origin_notes, checks


def run(editor, busy=None):
    """The checkup as its defaults run it: the four phases (checkup_phases.run_chain) on a copy of the document, every proposal of phases 1 and 2
    that is ticked at the start accepted. SimpleNamespace(elements, units, cds, strands, note, hosts, origins, origin_notes, checks, phases): the
    document is not changed; `phases`: what phases 1 and 2 proposed. `busy(work)`: how the pLannotate search is run (a thread behind a busy
    dialog); by default, here."""
    import checkup_phases   # (it imports this module)
    return checkup_phases.run_chain(editor, busy)


def origin_kind(label):
    """The ORIGINS row whose pattern matches the label first (pUC before pMB1), or None."""
    return next((row for row in ORIGINS if re.search(row[0], label or "", re.IGNORECASE)), None)


def check_origins(elements, cds_labels, circular):
    """([SimpleNamespace(element, name, host, copies, group, note)], [notes on the plasmid as a whole]). A fragment (`partial`) is listed
    but is no origin: the notes do not count it."""
    seen, origins = set(), []
    for el in elements:
        if el.kind != ORIGIN or (el.start, el.end) in seen:
            continue   # an origin without direction is listed once, not per strand
        seen.add((el.start, el.end))
        row = origin_kind(el.label)
        _, name, host, copies, group, note = row or (None, el.label, "?", "?", "", "origin not recognised by name")
        if name == "R6K" and any(re.search(r"\bpir\b", c, re.IGNORECASE) for c in cds_labels):
            note = "pir is on the plasmid"
        if name.startswith("RK2") and any(re.search(r"trfA", c, re.IGNORECASE) for c in cds_labels):
            note = "broad host range; trfA on the plasmid"
        origins.append(SimpleNamespace(element=el, name=name, host=host, copies=copies, group=group,
                                       note="a fragment: not counted" if el.partial else note))
    whole = [o for o in origins if not o.element.partial]
    notes = []
    if not circular:
        notes.append("linear sequence: a plasmid replicates as a circle")
    if not any(o.host in (BACTERIA, "?") for o in whole):   # (an origin not recognised may well be a bacterial one)
        notes.append("no bacterial replication origin found: it will not replicate in E. coli (fine for a suicide or "
                     "integration vector, or a fragment)")
    groups = {}
    for o in whole:
        if o.group:
            groups.setdefault(o.group, []).append(o.name)
    for group, names in groups.items():
        if len(names) > 1:
            notes.append(f"{len(names)} origins of the {group} group ({', '.join(names)}): one is enough")
    if len(groups) > 1:
        notes.append("origins of different groups: the plasmid may replicate from either (a shuttle or dual-origin vector)")
    return origins, notes


def selection_genes(cds, hosts):
    """[SimpleNamespace(name, drug, cells, verdicts)] the selection genes: the CDS recognised by their text (checkup_names.selection); `verdicts`:
    {cell: the verdict of the CDS there} for the cells of `hosts` the gene selects in."""
    out = []
    for c in cds:
        s = selection(c.feature.qualifiers)
        if s:
            out.append(SimpleNamespace(name=c.feature.label, drug=s.drug, cells=s.cells, verdicts={h: c.hosts[h].verdict for h in hosts if h in s.cells}))
    return out


def selection_checks(cds, origins, hosts):
    """Checks on how the plasmid is kept in each cell: the selection genes (selection_genes). A gene selects in a cell only where it is Expressed
    or Likely there; an auxotrophy gene only in a yeast the plasmid has a promoter for (`hosts`)."""
    genes = [(g.name, g.verdicts) for g in selection_genes(cds, hosts)]
    out = []
    for cell in hosts:
        seen = [(name, cells[cell]) for name, cells in genes if cell in cells]
        works = [name for name, v in seen if v in (YES, LIKELY)]
        severity = "warning" if cell == BACTERIA else "info"
        if cell == BACTERIA and not any(o.host == BACTERIA and not o.element.partial for o in origins):
            pass   # (no bacterial origin: nothing to keep in bacteria)
        elif not works and seen:
            out += [check(severity, f"{name} is a selection gene but is {v} in {cell.lower()}") for name, v in seen]
        elif not works:
            out.append(check(severity, f"no selection gene recognised for {cell.lower()}" + ("" if cell == BACTERIA else " (fine for transient expression)")))
        if len(works) > 1:
            out.append(check("info", f"{len(works)} selection genes select in {cell.lower()}: {', '.join(works)}"))
    return out


def crosses(st, a, b, c, d):
    """Whether the oriented ranges [a, b) and [c, d) of strand `st` share a base (across the origin on a circle)."""
    x, y = st.distance(a, c), st.distance(c, a)
    return (x is not None and x < b - a) or (y is not None and y < d - c)


def interference_checks(unit_list, elements, cds, strands, circular):
    """Notes (info; no verdict changes) on what a unit's transcript, from +1 to the end of its terminator, runs into: a replication origin
    on its strand, CDS of the other strand (one note per unit), and, for a bacterial unit ended by a terminator not shown to be
    intrinsic, a promoter or CDS within FAR bases after it with no other terminator before."""
    n = strands[1].n
    out, told = [], set()
    for u in unit_list:
        st = strands[u.strand]
        a, b = u.tss, min(u.b, u.tss + n)   # the transcribed part
        own = oriented_of(u.promoter, n)
        for o in elements:
            if o.kind == ORIGIN and not o.partial and o.strand == u.strand and crosses(st, a, b, *oriented_of(o, n)) and not crosses(st, *own, *oriented_of(o, n)):
                out.append(check("info", f"{u.promoter.label} transcribes through the {o.label} origin: transcription across an origin may "
                                         f"interfere with replication", (o.start, o.end)))
        anti = [c.feature.label for c in cds if (c.feature.strand or 1) == -u.strand
                and crosses(st, a, b, *to_oriented(*units.extent(c.feature, n, circular), u.strand, n))]
        if anti:
            out.append(check("info", f"{u.promoter.label} transcribes over {', '.join(anti)} on the other strand (antisense)", unit_extent(u, n)))
        if u.host == BACTERIA and u.ending == "rho-dependent?" and id(u.terminator) not in told:
            told.add(id(u.terminator))   # (several units can end at one terminator: one note)
            starts = [(oriented_of(p, n)[0], f"promoter {p.label}") for p in elements if p.kind == PROMOTER and not p.partial and p.strand == u.strand
                      and p is not u.promoter]
            starts += [(cds_oriented(c.feature, n, circular)[0], f"CDS {c.feature.label}") for c in cds if (c.feature.strand or 1) == u.strand]
            inside = lambda x: (n if st.distance(u.a, x) is None else st.distance(u.a, x)) < u.b - u.a   # noqa: E731
            ahead = [(gap, what) for x, what in starts   # (not those inside the unit itself)
                     if (gap := st.distance(u.b, x)) is not None and gap <= FAR and not inside(x)]
            if ahead:
                d, what = min(ahead)
                other = [t for t in elements if t is not u.terminator and t.strand == u.strand and ends_unit(t, BACTERIA)
                         and (st.distance(u.b, oriented_of(t, n)[0]) or n) < d]
                if not other:
                    t = u.terminator
                    out.append(check("info", f"{t.label} is not shown to be intrinsic and is the only barrier before {what}: read-through "
                                             f"from {u.promoter.label} is possible", (t.start, t.end)))
    return out


def unit_extent(u, n):
    """(start, end) of a unit on the sequence (end past the origin when it wraps), capped at one turn."""
    return to_genomic(u.a, min(u.b, u.a + n), u.strand, n)


UNIT_COLOR = "#9575cd"


def unit_label(u):
    """"Ptac → rrnB T1 (intrinsic)": the promoter, the terminator and, for bacteria, how it terminates."""
    if u.terminator is None:
        return f"{u.promoter.label} → runs on"
    how = "" if u.eukaryotic else f" ({u.ending})"
    return f"{u.promoter.label} → {u.terminator.label}{how}"


def unit_feature(u, n):
    """The unit as an mRNA feature the views draw as a unit (units.py): thin over the promoter, thick from +1, a T at
    its terminator."""
    s, e = unit_extent(u, n)
    tss = min(u.tss - u.a, e - s)
    return (units.KIND, site_location(s, e, u.strand, n),
            [("label", unit_label(u)),
             ("note", f"transcription unit (Plasmid Checkup): {u.ending_detail}; CDS: {', '.join(u.cds) or 'none'}"),
             units.tu_qualifier(tss, u.ending_detail, u.terminator is not None, u.tss_exact)]
            + [(k, UNIT_COLOR) for k in COLOR_KEYS])


def element_feature(el, n):
    quals = [("label", el.label)]
    if el.detail:
        quals.append(("note", f"{el.origin}: {el.detail}"))
    kind = {POLYA: "polyA_signal", IRES: "misc_feature"}.get(el.kind, el.kind)
    return (kind, site_location(el.start % n, el.start % n + (el.end - el.start), el.strand, n), quals)
