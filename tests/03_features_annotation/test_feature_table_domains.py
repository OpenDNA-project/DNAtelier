"""The Features tab lists the domains written to the file under their CDS (feature_table.FeatureModel)."""

from dnatelier_core import Document
from PySide6.QtCore import Qt
import domains as dm
from editor import Editor
from feature_table import FeatureModel


def listed(model):
    """The Name column as the table shows it."""
    return [model.data(model.index(r, 0)) for r in range(model.rowCount())]


def test_03_26_written_domains_are_listed_under_their_cds_whatever_the_sort(tmp_path):
    """Each written domain is a row directly under the CDS its qualifier names (the CDS's label may hold an underscore), after any sort,
    with the CDS's arrow folding them; a filter shows what it finds; a domain whose CDS is not in the file is an ordinary row."""
    cds = "ATG" + "GCT" * 20 + "TAA"
    doc = Document.new_sequence("t", "ACGT" * 5 + cds + "ACGT" * 5, False)
    doc.add_features([("CDS", f"21..{20 + len(cds)}", [("label", "bla_1")]), ("promoter", "1..10", [("label", "pro")])])

    def domain(first, last, name, owner):   # amino acids first..last (1-based) of the CDS at 21..
        d = dm.Domain(name, "UniProt", "P12345", "domain", first, last)
        return ("misc_feature", f"{21 + 3 * (first - 1)}..{20 + 3 * last}", dm.qualifiers(d, owner))
    doc.add_features([domain(10, 12, "late", "bla_1"), domain(2, 4, "early", "bla_1"), domain(5, 6, "stray", "gone_cds")])
    ed = Editor(doc, tmp_path / "t.gb")
    model = FeatureModel(ed)
    (parent,) = [f.index for f in ed.features if f.kind == "CDS"]
    kids = {f.label: f.index for f in ed.features if f.kind == "misc_feature"}
    assert model.parent_of == {kids["late"]: parent, kids["early"]: parent} and model.kids == {parent: [kids["late"], kids["early"]]}, \
        "the CDS's label is found again, the domain of a CDS that is not there is not a child"

    # --- every sort: the two domains stay directly under the CDS, sorted among themselves
    for column, name in enumerate(model.columns):
        for order in (Qt.AscendingOrder, Qt.DescendingOrder):
            model.sort(column, order)
            rows = [r[3] for r in model.shown]
            at = rows.index(parent)
            assert set(rows[at + 1:at + 3]) == {kids["late"], kids["early"]} and len(rows) == 5, (name, order)
    model.sort(model.columns.index("Location"), Qt.AscendingOrder)
    assert [r[3] for r in model.shown][:1] == [next(f.index for f in ed.features if f.label == "pro")]
    assert listed(model)[:4] == ["  pro", "▾ bla_1", "      early", "      late"], "the arrow, the indent; the others line up with the names"
    assert listed(model)[-1] == "  stray"

    # --- fold: the domains leave the list, the arrow turns, the fold survives an edit (it is kept by the CDS's name, not its index)
    model.fold(parent, True)
    assert [r[0][0] for r in model.shown] == ["pro", "bla_1", "stray"] and model.data(model.index(1, 0)) == "▸ bla_1"
    model.reload()
    assert model.is_folded(parent) and len(model.shown) == 3
    model.set_filter("early")   # a filter shows what it finds, folded or not, with the CDS that holds it
    assert [r[0][0] for r in model.shown] == ["bla_1", "early"]
    model.set_filter("")
    model.fold(parent, False)
    assert len(model.shown) == 5

    # --- a file with no domain is the plain table
    plain = FeatureModel(Editor(Document.new_sequence("p", "ACGT" * 10, False), tmp_path / "p.gb"))
    assert plain.parent_of == {} and plain.rowCount() == 0
