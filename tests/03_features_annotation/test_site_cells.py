"""A site between two bases (`340^341`) covers no base, so the views give it one cell: the base after the gap (the last base for the gap
after the end). The core's window query and the views' own rule (`units.site_cell`) must be the same rule."""

import os
import tempfile

os.environ.setdefault("DNATELIER_DATA_DIR", tempfile.mkdtemp(prefix="dnatelier_test_"))

from dnatelier_core import Document
import units

SEQ = "ACGT" * 100   # 400 bases


def test_03_19_a_site_between_two_bases_has_one_cell_the_same_in_the_core_and_in_the_views():
    """For a site at each gap, the cells whose window (`features_in(c, c+1)`) holds it are exactly the one `units.site_cell` names: the base
    after the gap, the last base for the gap after the end (a line), the first base for the origin of a circle."""
    assert [units.site_cell(k, 400) for k in (0, 1, 200, 399, 400)] == [0, 1, 200, 399, 399]
    assert units.site_cell(0, 0) == 0, "an empty sequence has no last base to clamp to"
    for circular in (True, False):
        gaps = [0, 1, 2, 199, 200, 399] + ([] if circular else [400])
        where = lambda k: ("400^1" if circular else "0^1") if k == 0 else f"{k}^{k + 1}"
        doc = Document.new_sequence("s", SEQ, circular)
        doc.add_features([("misc_feature", where(k), [("label", f"gap{k}")]) for k in gaps])
        for k in gaps:
            cells = [c for c in range(400) if f"gap{k}" in [f.label for f in doc.features_in(c, c + 1)]]
            assert cells == [units.site_cell(k, 400)], (circular, k)
        # a window holds the sites of the cells it holds: bases 198..201 hold the gaps 199 and 200 and not 2 or 399
        held = {f.label for f in doc.features_in(199, 201)}
        assert held >= {"gap199", "gap200"} and not held & {"gap2", "gap399"}, circular


def test_03_20_a_site_between_two_bases_is_not_an_annotation_of_a_hit(tmp_path):
    """A search hit is "already annotated" when a feature covers most of its bases. A site between two bases covers none, so it never makes
    a hit annotated, whether it lies inside the hit or at its first base; a feature that does cover the hit still does."""
    import annotation
    from editor import Editor
    doc = Document.new_sequence("s", SEQ, False)
    doc.add_features([("misc_feature", "200^201", [("label", "inside")]), ("misc_feature", "190^191", [("label", "first")])])
    ed = Editor(doc, tmp_path / "s.gb")
    for exact in (True, False):
        assert not annotation.already_there(ed, "promoter", 190, 210, 1, exact=exact), exact
    doc.add_features([("misc_feature", "191..210", [("label", "covers")])])
    ed = Editor(doc, tmp_path / "s.gb")
    assert annotation.already_there(ed, "promoter", 190, 210, 1, exact=False)
