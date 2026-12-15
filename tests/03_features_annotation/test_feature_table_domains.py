"""The Features tab lists the domains written to the file under their CDS (feature_table.FeatureModel)."""

from dnatelier_core import Document
from PySide6.QtCore import QModelIndex, Qt, qInstallMessageHandler
from PySide6.QtTest import QAbstractItemModelTester
import domains as dm
from editor import Editor
from feature_table import FeatureModel


def names(model, parent=QModelIndex()):
    """The Name column of the rows under `parent`, as the tree lists them."""
    return [model.data(model.index(r, 0, parent)) for r in range(model.rowCount(parent))]


def test_03_26_written_domains_are_listed_under_their_cds_whatever_the_sort(tmp_path):
    """Each written domain is a child row of the CDS its qualifier names (the CDS's label may hold an underscore), after any sort; the CDS's
    closed or open state is remembered by name; a filter shows what it finds; a domain whose CDS is not in the file is an ordinary row;
    the model is a consistent tree (Qt's own checker)."""
    cds = "ATG" + "GCT" * 20 + "TAA"
    doc = Document.new_sequence("t", "ACGT" * 5 + cds + "ACGT" * 5, False)
    doc.add_features([("CDS", f"21..{20 + len(cds)}", [("label", "bla_1")]), ("promoter", "1..10", [("label", "pro")])])

    def domain(first, last, name, owner):   # amino acids first..last (1-based) of the CDS at 21..
        d = dm.Domain(name, "UniProt", "P12345", "domain", first, last)
        return ("misc_feature", f"{21 + 3 * (first - 1)}..{20 + 3 * last}", dm.qualifiers(d, owner))
    doc.add_features([domain(10, 12, "late", "bla_1"), domain(2, 4, "early", "bla_1"), domain(5, 6, "stray", "gone_cds")])
    ed = Editor(doc, tmp_path / "t.gb")
    said = []
    qInstallMessageHandler(lambda kind, context, message: said.append(message))   # (the checker reports what it finds as warnings)
    model = FeatureModel(ed)
    checker = QAbstractItemModelTester(model, QAbstractItemModelTester.FailureReportingMode.Warning)
    (parent,) = [f.index for f in ed.features if f.kind == "CDS"]
    kids = {f.label: f.index for f in ed.features if f.kind == "misc_feature"}
    assert model.parent_of == {kids["late"]: parent, kids["early"]: parent} and model.kids == {parent: [kids["late"], kids["early"]]}, \
        "the CDS's label is found again, the domain of a CDS that is not there is not a child"

    # --- every sort: the two domains stay under the CDS, sorted among themselves
    for column, name in enumerate(model.columns):
        for order in (Qt.AscendingOrder, Qt.DescendingOrder):
            model.sort(column, order)
            at = model.index_of(parent)
            assert model.rowCount(at) == 2 and {model.record(model.index(r, 0, at))[3] for r in range(2)} == {kids["late"], kids["early"]}, (name, order)
            assert len(model.tops) == 3 and len(model.shown) == 5 and model.parent(model.index(0, 0, at)) == at, (name, order)
    model.sort(model.columns.index("Location"), Qt.AscendingOrder)
    assert names(model) == ["pro", "bla_1", "stray"] and names(model, model.index_of(parent)) == ["early", "late"]
    assert [r[3] for r in model.shown][:1] == [next(f.index for f in ed.features if f.label == "pro")]

    # --- closed: remembered by the CDS's name (an index does not stay through an edit); the rows stay in the model, the view closes them
    model.set_folded(parent, True)
    model.reload()
    assert model.is_folded(parent) and len(model.shown) == 5
    model.set_filter("early")   # a filter shows what it finds, with the CDS that holds it
    assert names(model) == ["bla_1"] and names(model, model.index_of(parent)) == ["early"]
    model.set_filter("")
    model.set_folded(parent, False)
    assert not model.is_folded(parent)
    qInstallMessageHandler(None)
    assert said == [] and checker is not None, said

    # --- a file with no domain is the plain table
    plain = FeatureModel(Editor(Document.new_sequence("p", "ACGT" * 10, False), tmp_path / "p.gb"))
    assert plain.parent_of == {} and plain.rowCount() == 0
