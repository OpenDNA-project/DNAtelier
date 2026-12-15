"""The Plasmid Checkup panel, built on a small construct (offscreen)."""
import random
from pathlib import Path

import pytest
from PySide6.QtGui import QFontMetrics
from PySide6.QtWidgets import QApplication

from dnatelier_core import Document
import checkup
import genetic_code
import plannotate_tool
import tool_settings
from editor import Editor, reverse_complement

PROMOTER = "TTGACAATTAATCATCCGGCTCGTATAATGTGTGGAA"   # consensus sigma-70
RBS = "AAGGAGGTAACAT"
T1 = "AAGGCTCAGTCGAAAGACTGGGCCTTTCGTTTTATCTGTTGTTTGTCGG"   # rrnB T1


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


def test_16_27_the_checkup_panel_shows_whole_verdicts_and_its_checks_only_when_there_are_some(app, monkeypatch):
    """A promoter, an RBS, a gene and a terminator, then a gene on the other strand that no promoter reaches, no origin: the
    second gene's "Not expressed" fits its column (the CDS rows used to be left out of the measure: "Not ex…"), the plasmid
    checks are shown under their title with the missing-origin warning, and with no check left they are hidden."""
    monkeypatch.setattr(plannotate_tool, "_missing", [True])   # never WSL
    rnd = random.Random(3)
    sense = [c for c, a in genetic_code.TABLES[1].codons.items() if a != "*"]
    gene = "ATG" + "".join(rnd.choice(sense) for _ in range(60)) + "TAA"
    fill = "".join(rnd.choice("ACG") for _ in range(80))
    seq = fill + PROMOTER + RBS + gene + T1 + fill + reverse_complement(gene) + fill
    a = len(fill)
    b = a + len(PROMOTER) + len(RBS)
    c = b + len(gene) + len(T1) + len(fill)
    editor = Editor(Document.new_sequence("t", seq, True), Path("t.gb"))
    editor.add_features([("promoter", f"{a + 1}..{a + len(PROMOTER)}", [("label", "P")]),
                         ("RBS", f"{a + len(PROMOTER) + 1}..{b - 6}", [("label", "RBS")]),
                         ("CDS", f"{b + 1}..{b + len(gene)}", [("label", "gfp")]),
                         ("terminator", f"{b + len(gene) + 1}..{b + len(gene) + len(T1)}", [("label", "T1")]),
                         ("CDS", f"complement({c + 1}..{c + len(gene)})", [("label", "lost")])])
    with tool_settings.override({(checkup.TOOL, "library"): False, (checkup.TOOL, "predict"): False}):   # only what is annotated
        panel = checkup.CheckupDialog(None, editor)
        panel.resize(1000, 700)
        panel.show()
        for _ in range(10):
            QApplication.processEvents()
    tree = panel.units_tree
    unit = tree.topLevelItem(0)
    assert unit.text(0) == "P → T1 (intrinsic)"
    cds = unit.child(0)
    assert (cds.text(0), cds.text(2)) == ("gfp", "Expressed")
    lost = tree.topLevelItem(1)
    assert (lost.text(0), lost.child(0).text(0), lost.child(0).text(2)) == ("Not transcribed", "lost", "Not expressed")
    assert tree.header().sectionSize(2) >= QFontMetrics(tree.font()).horizontalAdvance("Not expressed"), "the verdict is not cut"
    assert not panel.checks_info.isHidden()
    assert "Plasmid checks" in panel.checks_info.text() and "no bacterial replication origin" in panel.checks_info.text()
    panel.result.checks = []
    panel._show_result(panel.result)
    assert panel.checks_info.isHidden()


def test_16_28_the_checkup_panel_runs_the_pLannotate_search_behind_the_busy_dialog(app, monkeypatch):
    """The window must not freeze while pLannotate (WSL, seconds) runs: the panel hands the search to the busy dialog, and nothing else of
    the checkup. Here the dialog is a recorder and pLannotate canned (the freeze itself cannot be seen offscreen)."""
    asked = []
    monkeypatch.setattr(checkup, "run_busy", lambda parent, text, work: asked.append((parent, text)) or work())
    ran = []

    def canned(sequence, circular, run=None):
        ran.append(run)
        return (run or (lambda work: work()))(lambda: [])
    monkeypatch.setattr(plannotate_tool, "annotate", canned)
    editor = Editor(Document.new_sequence("t", "ACGT" * 50, True), Path("t.gb"))
    with tool_settings.override({(checkup.TOOL, "library"): True, (checkup.TOOL, "predict"): False, (checkup.TOOL, "use_plannotate"): True}):
        panel = checkup.CheckupDialog(None, editor)
        for _ in range(10):
            QApplication.processEvents()
    assert len(ran) == 1 and ran[0] is not None, "pLannotate was called with the busy wrapper"
    assert asked == [(panel, "Searching with pLannotate…")]
    assert panel.result is not None


def test_16_29_the_checkup_panel_lists_your_annotations_the_auto_annotation_names_differently_only_when_there_are_some(app, monkeypatch):
    """A promoter the file calls "my_prom" that pLannotate calls "CMV promoter": the table under the elements has its row (the file's name,
    its type, the auto name, where it came from, and that the checkup used it); with nothing to say the table is hidden."""
    monkeypatch.setattr(checkup, "run_busy", lambda parent, text, work: work())
    row = {"name": "CMV promoter", "kind": "promoter", "start": 0, "end": 100, "strand": 1, "identity": 1.0, "match": 1.0, "database": "snapgene", "fragment": False, "note": ""}
    rows = [row]
    monkeypatch.setattr(plannotate_tool, "annotate", lambda sequence, circular, run=None: rows)
    rnd = random.Random(4)
    editor = Editor(Document.new_sequence("t", "".join(rnd.choice("ACG") for _ in range(200)), True), Path("t.gb"))
    editor.add_features([("promoter", "1..100", [("label", "my_prom")])])
    with tool_settings.override({(checkup.TOOL, "library"): True, (checkup.TOOL, "predict"): False, (checkup.TOOL, "use_plannotate"): True}):
        panel = checkup.CheckupDialog(None, editor)
        panel.resize(1000, 700)
        panel.show()
        for _ in range(10):
            QApplication.processEvents()
        table = panel.review_table
        assert not panel.review_box.isHidden() and table.rowCount() == 1
        assert [table.item(0, c).text() for c in range(5)] == ["my_prom", "promoter", "CMV promoter", "pLannotate", "Yes"]
        assert [table.horizontalHeaderItem(c).text() for c in range(5)] == ["Your annotation", "Type", "Auto-annotation", "Source", "Used by the checkup"]
        rows.clear()
        panel.refresh()
        for _ in range(10):
            QApplication.processEvents()
        assert panel.review_box.isHidden() and table.rowCount() == 0
