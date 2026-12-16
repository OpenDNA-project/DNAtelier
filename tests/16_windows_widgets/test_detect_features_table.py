"""The ticking table of hits (app/hit_table.py), as Detect Features shows it (offscreen)."""
from pathlib import Path
from types import SimpleNamespace

import pytest
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QApplication

from dnatelier_core import Document
import annotation
import hit_table
import plannotate_tool
from editor import Editor
from made_sequences import dna


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


def test_16_30_the_hit_table_ticks_the_defaults_and_applying_them_is_one_undo_step(app, monkeypatch):
    """Detect Features' table: a new part and a part on exactly a feature the file names "unkgene" are ticked (the second is an update row that
    says what it replaces), a part the file already has is listed and not ticked; Add Ticked Features writes both as one undo step and the
    table then shows the update as annotated; a table frozen (hit_table.freeze) keeps its ticks and cannot be ticked."""
    monkeypatch.setattr(plannotate_tool, "_missing", [True])
    monkeypatch.setattr(annotation, "run_busy", lambda parent, text, work: work())
    parts = {"bla": ("CDS", dna(90, 1)), "Pnew": ("promoter", dna(90, 2)), "Tthere": ("terminator", dna(90, 3))}
    monkeypatch.setattr(annotation, "load_parts", lambda kinds=None: [SimpleNamespace(
        name=n, kind=k, sequence=s, source="made up", collection="test", organism="", strength=None, units="") for n, (k, s) in parts.items()])
    gap = dna(50, 9)
    seq = gap + parts["bla"][1] + gap + parts["Pnew"][1] + gap + parts["Tthere"][1] + gap
    doc = Document.new_sequence("t", seq, True)
    doc.add_features([("CDS", "51..140", [("label", "unkgene"), ("note", "mine")]), ("terminator", "331..420", [("label", "Tthere")])])
    editor = Editor(doc, Path("t.gb"))
    dialog = annotation.DetectDialog(None, editor)
    table = dialog.table
    state = {table.item(r, 0).text(): (table.item(r, 0).checkState() == Qt.Checked, table.item(r, 7).text()) for r in range(table.rowCount())}
    assert state == {"bla": (True, "annotated differently (unkgene)"), "Pnew": (True, "new"), "Tthere": (False, "annotated")}
    row = next(r for r in range(table.rowCount()) if table.item(r, 0).text() == "bla")
    assert "unkgene" in table.item(row, 0).toolTip() and "replaced" in table.item(row, 0).toolTip()
    assert "1 annotated differently" in dialog.info.text()
    assert "1 not annotated yet (ticked)." in dialog.info.text() and "fragment" not in dialog.info.text()
    # a new pLannotate fragment is listed unticked: the line counts it apart from the ticked new parts
    real = annotation.detect_all
    rows = [{"name": "CmR", "kind": "CDS", "start": len(seq) - 45, "end": len(seq) - 10, "strand": 1, "identity": 1.0, "match": 0.4, "database": "snapgene", "fragment": True, "note": ""}]
    monkeypatch.setattr(annotation, "detect_all", lambda ed, run=None: (real(ed, run=run)[0] + annotation.plannotate_hits(ed, rows), SimpleNamespace(name="off", text="")))
    dialog.refresh()
    assert "1 not annotated yet (ticked), 1 fragment (not ticked)." in dialog.info.text()
    monkeypatch.setattr(annotation, "detect_all", real)
    dialog.refresh()
    steps = len(editor.doc.history()[0])
    dialog.add()
    assert len(editor.doc.history()[0]) == steps + 1
    assert sorted((f.label, f.kind) for f in editor.doc.features()) == [("Pnew", "promoter"), ("Tthere", "terminator"), ("bla", "CDS")]
    assert {table.item(r, 0).text(): table.item(r, 7).text() for r in range(table.rowCount())} == {"bla": "annotated", "Pnew": "annotated", "Tthere": "annotated"}
    editor.undo()
    assert sorted(f.label for f in editor.doc.features()) == ["Tthere", "unkgene"]
    # a table kept as it was confirmed: the ticks show, and cannot be changed
    fixed = hit_table.HitTable()
    fixed.fill(dialog.hits, lambda h: hit_table.hit_cells(h, 480), dialog.hits[:1])
    hit_table.freeze(fixed)
    assert fixed.item(0, 0).checkState() == Qt.Checked and not fixed.item(0, 0).flags() & Qt.ItemIsUserCheckable
    assert fixed.ticked() == dialog.hits[:1]
