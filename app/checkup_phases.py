"""The Plasmid Checkup's four phases, as functions: the one seam between the window and the command line.

A checkup runs whole, in order, on a WorkingCopy (a temporary copy in memory of the document's bases and features; the document itself is never
changed by a phase), each phase reading what the one before left:

1. annotate: the auto-annotation (annotation.py: the Features Database and pLannotate) on every kind of feature proposes rows to add or to
   update; the ticked ones, applied, are features of the copy.
2. find_elements: promoters, terminators and RBS found by their motifs, all ticked, applied the same way.
3. judge (checkup.py): the transcription units and the verdict of each CDS, from the features of the copy only.
4. plasmid_checks (checkup.py): the plasmid checks, the origins and the selection genes.

A phase that proposes takes the copy and returns a proposal (`rows`, and `ticked`: what it applies by default); applying a selection writes it into
the copy. The window drives them one at a time, the user changing the ticks; the command line (checkup.run) chains them with the defaults and
writes nothing. What reaches the document is the copy's `changes`, written by the window's Add to Document as one undo step.
"""
from types import SimpleNamespace

from dnatelier_core import Document

import annotation
import checkup as C
import tool_settings
from editor import annotations


class WorkingCopy:
    """A copy of a document's bases and features that the phases read and write. It reads like the editors the other tools take (`doc`, `length`,
    `circular`, `features`). `changes`: what the phases did to the features, [(index of the document's feature or None for one added, feature
    tuple)] in the form of Document.edit_features, so writing them to the document it was copied from gives it what the copy holds; `base`:
    how many features the document had."""

    def __init__(self, editor):
        source = editor.doc
        self.doc = Document.new_sequence(source.name, source.sequence(0, None), source.circular)
        features = source.features()
        if features:
            self.doc.add_features([(f.kind, f.location, [tuple(q) for q in f.qualifiers]) for f in features])
        self.base, self.changes = len(features), []

    @property
    def length(self):
        return self.doc.length

    @property
    def circular(self):
        return self.doc.circular

    @property
    def features(self):
        return annotations(self.doc.features())

    def edit_features(self, changes):
        """Several feature changes in the copy (Document.edit_features): the indexes are the copy's, which are the document's for the features it had."""
        self.doc.edit_features(changes)
        self.changes += changes


def annotate(copy, busy=None):
    """Phase 1, Annotate: SimpleNamespace(number, name, rows, ticked, plannotate) where `rows` are the hits of the auto-annotation on every kind of
    feature (annotation.detect_all) and `ticked` those ticked at the start (annotation.default_choice: the new ones, the turns, the sure
    updates), except a new hit that lies mostly inside a feature of the file or on the same bases as one of its promoters, terminators, RBS or
    origins: another name or view of what is already annotated, which the user may tick; `plannotate`: what happened to pLannotate (annotation.detect_all's state). Nothing at all when the setting "Use library parts" is off.
    `busy(work)`: how the search is run (a thread behind a busy dialog); by default, here."""
    if not tool_settings.value(C.TOOL, "library") or not copy.length:
        return SimpleNamespace(number=1, name="Annotate", rows=[], ticked=[], plannotate=SimpleNamespace(name="off", text=""))
    hits, state = annotation.detect_all(copy, run=busy, plannotate=tool_settings.value(C.TOOL, "use_plannotate"),
                                       own_run=lambda work: work())   # (the Features Database search is quick: only pLannotate's goes behind the busy dialog)
    known = C.annotated_elements(copy)
    again = lambda h: h.update is None and h.reversed is None and (h.covered or C.overlaps_any(h, known, copy.length))   # noqa: E731
    ticked = [h for h in annotation.default_choice(hits) if not again(h)]
    return SimpleNamespace(number=1, name="Annotate", rows=hits, ticked=ticked, plannotate=state)


def apply_annotation(copy, chosen):
    """Write the chosen hits of phase 1 into the copy (annotation.apply_hits): (added, turned, updated)."""
    return annotation.apply_hits(copy, chosen)


def _strands(copy):
    seq, circ = copy.doc.sequence(), copy.circular
    return {1: C.Strand(seq, 1, circ), -1: C.Strand(seq, -1, circ)}


def _predicted_rbs(copy, strands, elements):
    """The RBS predicted for the CDSs a bacterial unit made of `elements` (the copy's annotated ones and the proposals) reaches without one."""
    cds_features, two_a = C.split_cds(copy)
    units = C.transcription_units(elements, strands, [f.label for f in cds_features])
    return [el for el in C.predicted_rbs(cds_features, two_a, units, elements, strands, copy.circular) if not C.overlaps_any(el, elements, copy.length)]


def supported(copy, chosen):
    """`chosen` phase-2 rows without the predicted RBS that no longer have what they were predicted for: an RBS is predicted for a CDS that a unit
    reaches, assuming the proposed promoters and terminators are applied, so one whose CDS the ticked rows and the annotated elements do not reach
    is not applied (nor shown ticked). The promoters and terminators depend on no other row."""
    if not any(el.kind == C.RBS for el in chosen):
        return list(chosen)
    sites = {(el.start, el.end, el.strand) for el in _predicted_rbs(copy, _strands(copy), C.annotated_elements(copy) + [el for el in chosen if el.kind != C.RBS])}
    return [el for el in chosen if el.kind != C.RBS or (el.start, el.end, el.strand) in sites]


def find_elements(copy):
    """Phase 2, Find Elements: SimpleNamespace(number, name, rows, ticked, note) where `rows` are the promoters, terminators and RBS the motifs
    find in the copy as phase 1 left it (checkup.element, origin "predicted"), none where a promoter, terminator or RBS is already, and `ticked` all
    of them. The RBS are those of the CDSs a bacterial unit reaches without one. Nothing when "Predict ..." is off; `note` says when the sequence
    is too long for it."""
    out = SimpleNamespace(number=2, name="Find Elements", rows=[], ticked=[], note="")
    limit = tool_settings.value(C.TOOL, "max_predict")
    if not tool_settings.value(C.TOOL, "predict") or not copy.length:
        return out
    if copy.length > limit * 1000:
        out.note = f"Over {limit} kb: elements are not predicted, only annotated ones are used."
        return out
    n, strands = copy.length, _strands(copy)
    known = C.annotated_elements(copy)
    rows = []
    for st in strands.values():
        for kind, hits in ((C.PROMOTER, C.predict_promoters(st, tool_settings.value(C.TOOL, "min_promoter"))),
                           (C.TERMINATOR, C.predict_terminators(st, tool_settings.value(C.TOOL, "min_stem")))):
            for h in hits:
                s, e = C.to_genomic(h.a, h.b, st.strand, n)
                el = C.element(kind, s, e, st.strand, f"predicted {kind}", "predicted", h.detail)
                if not C.overlaps_any(el, known, n):
                    rows.append(el)
    rows += _predicted_rbs(copy, strands, known + rows)
    out.rows = sorted(rows, key=lambda e: (e.start, e.kind))
    out.ticked = list(out.rows)
    return out


def apply_elements(copy, chosen):
    """Write the chosen elements of phase 2 into the copy as features (checkup.element_feature): how many (not the RBS that `supported` drops)."""
    chosen = supported(copy, chosen)
    if chosen:
        copy.edit_features([(None, C.element_feature(el, copy.length)) for el in chosen])
    return len(chosen)


def conclude(copy, annotate_phase):
    """Phases 3 and 4 on the copy: judge's verdicts (elements, units, cds, strands, hosts) with the origins, their notes and the plasmid checks
    (checkup.plasmid_checks) added; what happened to pLannotate in phase 1 is a check too."""
    r = C.judge(copy)
    state = annotate_phase.plannotate
    said = [C.check("info", f"pLannotate was not used: {state.text}")] if state.name in ("missing", "error") else []
    r.origins, r.origin_notes, r.checks = C.plasmid_checks(copy, r, said)
    for el in r.elements:   # (a feature a phase wrote is not the document's: no index to select)
        if el.feature is not None and el.feature >= copy.base:
            el.feature = None
    return r


def run_chain(editor, busy=None, choose=lambda proposal: proposal.ticked):
    """The four phases on a working copy of `editor`'s document: SimpleNamespace(copy, phases, note, elements, units, cds, strands, hosts, origins,
    origin_notes, checks) where `phases` are the proposals of phases 1 and 2, each with `applied` (what was written into the copy: (added, turned,
    updated) for phase 1, a count for phase 2). `choose(proposal)`: the rows a phase applies, by default the ticked ones. Nothing is written to
    the document. `busy(work)`: how the pLannotate search is run; by default, here."""
    copy = WorkingCopy(editor)
    first = annotate(copy, busy)
    first.applied = apply_annotation(copy, choose(first))
    second = find_elements(copy)
    second.applied = apply_elements(copy, choose(second))
    r = conclude(copy, first)
    r.copy, r.phases, r.note = copy, [first, second], second.note
    return r
