"""The Plasmid Checkup panel, built on a small construct (offscreen)."""
import random
import shutil
from pathlib import Path

import pytest
from PySide6.QtGui import QFontMetrics
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QApplication, QMessageBox

from dnatelier_core import Document
import checkup
import checkup_panel
import checkup_phases
import genetic_code
import plannotate_tool
import tool_settings
from editor import Editor, reverse_complement
from workspace import DEFAULT

PROMOTER = "TTGACAATTAATCATCCGGCTCGTATAATGTGTGGAA"   # consensus sigma-70
RBS = "AAGGAGGTAACAT"
T1 = "AAGGCTCAGTCGAAAGACTGGGCCTTTCGTTTTATCTGTTGTTTGTCGG"   # rrnB T1
DEMO = Path(__file__).resolve().parents[2] / "demo"


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


def settle():
    for _ in range(10):
        QApplication.processEvents()


def cmv_editor(monkeypatch, name="my_prom"):
    """A 200-base plasmid whose promoter the file calls `name`, and a canned pLannotate that calls the same bases "CMV promoter"."""
    monkeypatch.setattr(checkup_panel, "run_busy", lambda parent, text, work: work())
    row = {"name": "CMV promoter", "kind": "promoter", "start": 0, "end": 100, "strand": 1, "identity": 1.0, "match": 1.0, "database": "snapgene", "fragment": False, "note": ""}
    rows = [row]
    monkeypatch.setattr(plannotate_tool, "annotate", lambda sequence, circular, run=None: rows)
    rnd = random.Random(4)
    editor = Editor(Document.new_sequence("t", "".join(rnd.choice("ACG") for _ in range(200)), True), Path("t.gb"))
    editor.add_features([("promoter", "1..100", [("label", name)])])
    return editor, rows


def shown(editor):
    return [(f.kind, f.label, tuple(f.spans)) for f in editor.features]


def test_16_27_the_checkup_pane_opens_running_nothing_then_shows_a_phase_at_a_time(app, monkeypatch):
    """A promoter, an RBS, a gene and a terminator, then a gene on the other strand that no promoter reaches, no origin. The pane opens with no
    box and runs nothing; Run Checkup shows phase 1, confirming it phase 2, confirming that the verdicts and the plasmid checks (the second gene's
    "Not expressed" fits its column; the checks are under their title with the missing-origin warning); the document is the same at every step."""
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
    before = shown(editor)
    with tool_settings.override({(checkup.TOOL, "library"): False, (checkup.TOOL, "predict"): False}):   # only what is annotated
        panel = checkup_panel.CheckupPanel(None, editor).embed()
        panel.resize(1000, 900)
        panel.show()
        settle()
        assert panel.boxes == [] and panel.copy is None and not panel.in_progress and "Press Run Checkup" in panel.info.text(), "opens running nothing"
        panel.run_button.click()
        settle()
        assert len(panel.boxes) == 1 and panel.boxes[0] is panel.annotate_box and panel.in_progress and panel.result is None
        assert panel.hit_table.rowCount() == 0 and "Nothing found" in panel.boxes[0].note.text()
        panel.annotate_box.button.click()
        settle()
        assert len(panel.boxes) == 2 and panel.boxes[1] is panel.element_box and panel.result is None, "phase 2 after phase 1"
        panel.element_box.button.click()
        settle()
        assert len(panel.boxes) == 4 and panel.result is not None, "phases 3 and 4 appear on their own after phase 2"
    tree = panel.units_tree
    unit = tree.topLevelItem(0)
    assert unit.text(0) == "P → T1 (intrinsic)"
    cds = unit.child(0)
    assert (cds.text(0), cds.text(2)) == ("gfp", "Expressed")
    lost = tree.topLevelItem(1)
    assert (lost.text(0), lost.child(0).text(0), lost.child(0).text(2)) == ("Not transcribed", "lost", "Not expressed")
    assert tree.header().sectionSize(2) >= QFontMetrics(tree.font()).horizontalAdvance("Not expressed"), "the verdict is not cut"
    assert "Plasmid checks" in panel.checks_info.text() and "no bacterial replication origin" in panel.checks_info.text()
    assert shown(editor) == before, "nothing reached the document"
    panel.close()
    panel.deleteLater()
    settle()
    assert shown(editor) == before, "closing the pane discards the copy"


def test_16_28_the_checkup_pane_runs_the_pLannotate_search_behind_the_busy_dialog(app, monkeypatch):
    """The window must not freeze while pLannotate (WSL, seconds) runs: phase 1 hands the search to the busy dialog, and nothing else of that
    phase; the verdicts have a busy text of their own. Here the dialog is a recorder and pLannotate canned (the freeze cannot be seen offscreen)."""
    asked = []
    monkeypatch.setattr(checkup_panel, "run_busy", lambda parent, text, work: asked.append((parent, text)) or work())
    ran = []

    def canned(sequence, circular, run=None):
        ran.append(run)
        return (run or (lambda work: work()))(lambda: [])
    monkeypatch.setattr(plannotate_tool, "annotate", canned)
    editor = Editor(Document.new_sequence("t", "ACGT" * 50, True), Path("t.gb"))
    with tool_settings.override({(checkup.TOOL, "library"): True, (checkup.TOOL, "predict"): False, (checkup.TOOL, "use_plannotate"): True}):
        panel = checkup_panel.CheckupPanel(None, editor).embed()
        settle()
        assert ran == [] and asked == [], "nothing runs before Run Checkup"
        panel.run_checkup()
        assert len(ran) == 1 and ran[0] is not None, "pLannotate was called with the busy wrapper"
        assert asked == [(panel, "Searching with pLannotate…")]
        panel.confirm_annotate()
        panel.confirm_elements()
    assert [t for _, t in asked] == ["Searching with pLannotate…", "Checking the plasmid…"] and panel.result is not None


def test_16_29_the_checkup_pane_reads_the_name_phase_1_applies_for_a_feature_of_the_file(app, monkeypatch):
    """A promoter the file calls "my_prom" that pLannotate calls "CMV promoter" over the same bases is an update row, ticked: confirming it makes the
    unit the CMV promoter's (animal cells). Unticked, the unit keeps the file's name. Either way the document still says my_prom."""
    editor, rows = cmv_editor(monkeypatch)
    with tool_settings.override({(checkup.TOOL, "library"): True, (checkup.TOOL, "predict"): False, (checkup.TOOL, "use_plannotate"): True}):
        panel = checkup_panel.CheckupPanel(None, editor).embed()
        panel.resize(1000, 700)
        panel.show()
        panel.run_checkup()
        settle()
        table = panel.hit_table
        assert [table.item(r, 0).text() for r in range(table.rowCount())] == ["CMV promoter"] and table.item(0, 0).checkState() == Qt.Checked
        assert table.item(0, 7).text() == "annotated differently (my_prom)"
        panel.confirm_annotate()
        panel.confirm_elements()
        settle()
        assert panel.units_tree.topLevelItem(0).text(0).startswith("CMV promoter")
        assert [f.label for f in editor.features] == ["my_prom"], "the document is not changed"
        panel.run_checkup()   # starts over
        panel.hit_table.item(0, 0).setCheckState(Qt.Unchecked)
        panel.confirm_annotate()
        panel.confirm_elements()
        settle()
        assert panel.units_tree.topLevelItem(0).text(0).startswith("my_prom")
        assert len(panel.boxes) == 4, "starting over replaced the boxes"


def test_16_31_add_to_document_writes_every_accepted_change_as_one_undo_step(app, monkeypatch):
    """Without it, the checkup's changes could arrive in the document one by one (many Ctrl+Z) or not at all. The update row of phase 1 and, when
    the box is ticked, the transcription units are written by Add to Document in ONE step; Undo restores the document as it was."""
    editor, rows = cmv_editor(monkeypatch)
    before = shown(editor)
    with tool_settings.override({(checkup.TOOL, "library"): True, (checkup.TOOL, "predict"): False, (checkup.TOOL, "use_plannotate"): True}):
        panel = checkup_panel.CheckupPanel(None, editor).embed()
        panel.resize(1000, 900)
        panel.show()
        panel.run_checkup()
        panel.confirm_annotate()
        panel.confirm_elements()
        settle()
        assert shown(editor) == before and panel.add_button.isEnabled()
        panel.units_box.setChecked(True)
        panel.add_button.click()
        settle()
    after = shown(editor)
    assert [(k, l) for k, l, _ in after][:1] == [("promoter", "CMV promoter")] and [k for k, _, _ in after] == ["promoter", "mRNA"]
    assert any(v == "Replaced my_prom" for k, v in editor.features[0].qualifiers if k == "note"), "the old name is kept in a note"
    assert panel.finished and not panel.in_progress and not panel.add_button.isEnabled() and editor.overlay_features == []
    editor.undo()
    assert shown(editor) == before, "one Undo takes back the update and the unit"
    # nothing accepted (the only row unticked): Add to Document has nothing to write, says so, and wakes with the units' box (never "0 changes")
    with tool_settings.override({(checkup.TOOL, "library"): True, (checkup.TOOL, "predict"): False, (checkup.TOOL, "use_plannotate"): True}):
        panel.run_checkup()
        panel.hit_table.item(0, 0).setCheckState(Qt.Unchecked)
        panel.confirm_annotate()
        panel.confirm_elements()
        settle()
        assert not panel.add_button.isEnabled() and "Nothing to add" in panel.add_note.text()
        panel.units_box.setChecked(True)
        assert panel.add_button.isEnabled() and "Nothing to add" not in panel.add_note.text()
        panel.units_box.setChecked(False)
        assert not panel.add_button.isEnabled()
        panel.add_to_document()   # (nothing happens)
        assert shown(editor) == before and not panel.finished and "0 change" not in panel.add_note.text()
        panel.units_box.setChecked(True)
        panel.add_button.click()
        assert [k for k, _, _ in shown(editor)] == ["promoter", "mRNA"] and "1 change in one step" in panel.add_note.text()


def test_16_32_the_map_and_sequence_draw_the_working_copy_and_lose_it_when_the_pane_goes(app, monkeypatch):
    """The views beside the pane show what the checkup holds (the ticked rows pending in the open phase, then what was applied, then the units),
    follow the ticks, and show the document as it is when the pane is hidden or the run cancelled."""
    editor, rows = cmv_editor(monkeypatch)
    with tool_settings.override({(checkup.TOOL, "library"): True, (checkup.TOOL, "predict"): False, (checkup.TOOL, "use_plannotate"): True}):
        panel = checkup_panel.CheckupPanel(None, editor).embed()
        panel.resize(1000, 900)
        panel.show()
        settle()
        assert editor.overlay_features == [], "nothing before Run Checkup"
        panel.run_checkup()
        settle()
        assert [f.label for f in editor.overlay_features] == ["CMV promoter"], "the ticked row, pending"
        panel.hit_table.item(0, 0).setCheckState(Qt.Unchecked)
        assert editor.overlay_features == [], "unticked: not drawn"
        panel.hit_table.item(0, 0).setCheckState(Qt.Checked)
        panel.confirm_annotate()
        settle()
        assert [f.label for f in editor.overlay_features] == ["CMV promoter"], "applied to the copy"
        panel.confirm_elements()
        settle()
        assert sorted(f.kind for f in editor.overlay_features) == ["mRNA", "promoter"], "the copy and the unit"
        panel.hide()
        settle()
        assert editor.overlay_features == [], "another tab: the views show the document"
        panel.show()
        settle()
        assert len(editor.overlay_features) == 2, "back: drawn again"
        panel.cancel()
        assert editor.overlay_features == [] and panel.boxes == [] and not panel.in_progress and shown(editor)[0][1] == "my_prom"
        # a phase that fails (not a pLannotate problem, which is a note): the pane is idle again, the error is shown, Run Checkup works
        errors = []
        monkeypatch.setattr(QMessageBox, "critical", lambda parent, title, text, *args: errors.append(text))

        def fails(*_args, **_kwargs):
            raise RuntimeError("boom")
        with monkeypatch.context() as m:
            m.setattr(checkup_phases, "annotate", fails)
            panel.run_checkup()
        assert panel.copy is None and panel.boxes == [] and not panel.in_progress and editor.overlay_features == []
        assert len(errors) == 1 and "boom" in errors[0] and "Phase 1" in errors[0] and "Run Checkup" in panel.info.text()
        panel.run_checkup()
        panel.confirm_annotate()
        with monkeypatch.context() as m:
            m.setattr(checkup_phases, "conclude", fails)
            panel.confirm_elements()
        assert panel.copy is None and panel.boxes == [] and panel.result is None and not panel.in_progress and editor.overlay_features == []
        assert len(errors) == 2 and "Phases 3 and 4" in errors[1]
        panel.run_checkup()
        panel.confirm_annotate()
        panel.confirm_elements()
        assert panel.result is not None and len(panel.boxes) == 4 and len(errors) == 2, "Run Checkup again goes through"


def test_16_33_a_confirmed_phase_folds_to_one_line_and_opens_read_only(app, monkeypatch):
    """A confirmed phase is one line saying what it applied, so the column does not grow with every phase; its fold button shows the table again,
    its ticks no longer changeable."""
    editor, rows = cmv_editor(monkeypatch)
    with tool_settings.override({(checkup.TOOL, "library"): True, (checkup.TOOL, "predict"): False, (checkup.TOOL, "use_plannotate"): True}):
        panel = checkup_panel.CheckupPanel(None, editor).embed()
        panel.resize(1000, 900)
        panel.show()
        panel.run_checkup()
        settle()
        box = panel.annotate_box
        assert box.content.isVisible() and not box.fold.isVisible() and not box.summary.isVisible()
        panel.confirm_annotate()
        settle()
        assert not box.content.isVisible() and box.fold.isVisible() and box.summary.text() == "·  applied: 1 updated"
        box.fold.click()
        settle()
        assert box.content.isVisible() and not (panel.hit_table.item(0, 0).flags() & Qt.ItemIsUserCheckable) and not box.button.isVisible()


def open_files(tmp_path, monkeypatch, names):
    import main
    monkeypatch.setenv("DNATELIER_DATA_DIR", str(tmp_path / "data"))   # (its settings and recent files stay its own)
    monkeypatch.setattr(tool_settings, "_cache", {})
    host = main.new_window().host
    for name in names:
        shutil.copy(DEMO / name, tmp_path / name)
        host.files.current.open_path(tmp_path / name)
        QApplication.processEvents()
    return host


def test_16_34_leaving_the_file_during_a_checkup_asks_to_cancel_it(app, tmp_path, monkeypatch):
    """Switching to another file's tab throws the working copy away, so it asks "Cancel the Plasmid Checkup?" (No by default): No stays on the file
    with its checkup, Yes goes and discards it. Before any Run Checkup, and after Add to Document, nothing is asked."""
    monkeypatch.setattr(plannotate_tool, "_missing", [True])
    host = open_files(tmp_path, monkeypatch, ["demo_vector.gb", "demo_insert.gb"])
    back, front = host.files.pages
    panel = front.open_pane("Plasmid Checkup")
    asked = []
    answer = [QMessageBox.No]
    unsaved = [QMessageBox.Cancel]

    def question(parent, title, text, *args):
        asked.append((title, text))
        return unsaved[0] if title == "Unsaved Changes" else answer[0]
    monkeypatch.setattr(QMessageBox, "question", question)
    host.select(back)
    assert host.files.current is back and asked == [], "no checkup running: switching is free"
    host.select(front)
    panel.run_checkup()
    host.select(back)
    assert asked == [("Plasmid Checkup", "Cancel the Plasmid Checkup?")] and host.files.current is front and panel.in_progress, "No: stays"
    answer[0] = QMessageBox.Yes
    host.select(back)
    assert host.files.current is back and not panel.in_progress and panel.boxes == [], "Yes: gone, the copy discarded"
    assert len(asked) == 2
    # View > Reset View Tabs rebuilds the panes, the checkup's with them: it asks too
    host.select(front)
    panel.run_checkup()
    workspace, answer[0], asked[:] = front.workspace, QMessageBox.No, []
    front.reset_layout()
    assert asked == [("Plasmid Checkup", "Cancel the Plasmid Checkup?")] and front.workspace is workspace and panel.in_progress, "No: nothing is rebuilt"
    answer[0] = QMessageBox.Yes
    front.reset_layout()
    assert front.workspace is not workspace and len(asked) == 2, "Yes: rebuilt"
    # opening another file with unsaved changes and a checkup: the unsaved-changes question comes first, so a No to it loses nothing of the checkup
    panel = front.open_pane("Plasmid Checkup")
    panel.run_checkup()
    front.editor.add_features([("misc_feature", "1..10", [("label", "edited")])])
    other = str(tmp_path / "demo_insert.gb")
    asked[:], answer[0] = [], QMessageBox.Yes
    assert front.load(other) is False and [t for t, _ in asked] == ["Unsaved Changes"] and panel.in_progress, "Cancel: the checkup is not even asked about"
    unsaved[0], answer[0] = QMessageBox.Discard, QMessageBox.No
    asked[:] = []
    assert front.load(other) is False and [t for t, _ in asked] == ["Unsaved Changes", "Plasmid Checkup"] and panel.in_progress


def test_16_35_the_checkup_opens_beside_the_map_over_the_sequence_in_a_60_40_split(app, tmp_path, monkeypatch):
    """Picked in a new tab, or in a pane of a tab that shows neither, the Plasmid Checkup takes 60 % of the width and the map above the sequence
    the other 40 %, as ordinary panes (each with its own picker and close button)."""
    host = open_files(tmp_path, monkeypatch, ["demo_vector.gb"])
    host.resize(1500, 900)
    host.show()
    page = host.files.current
    ws = page.workspace
    ws.new_tab("Plasmid Checkup")
    settle()
    root = ws.currentWidget()
    panes = {p.view_name: p for p in ws.panes(root)}
    assert sorted(panes) == ["Map", "Plasmid Checkup", "Sequence"] and not panes["Plasmid Checkup"].view.boxes
    total = panes["Plasmid Checkup"].width() + panes["Map"].width()
    assert 0.55 < panes["Plasmid Checkup"].width() / total < 0.65 and abs(panes["Map"].width() - panes["Sequence"].width()) <= 3
    assert abs(panes["Map"].height() - panes["Sequence"].height()) < 0.1 * (panes["Map"].height() + panes["Sequence"].height())
    ws.add_tab(None, {"view": "Features"}, select=True)   # a tab with neither view: picking the tool in its pane brings them
    settle()
    only = ws.panes(ws.currentWidget())[0]
    only.set_view("Plasmid Checkup")
    settle()
    panes = {p.view_name: p for p in ws.panes(ws.currentWidget())}
    assert sorted(panes) == ["Map", "Plasmid Checkup", "Sequence"]
    total = panes["Plasmid Checkup"].width() + panes["Map"].width()
    assert 0.55 < panes["Plasmid Checkup"].width() / total < 0.65, (panes["Plasmid Checkup"].width(), panes["Map"].width())
    # the tab every file opens with (the sequence, the map above the features): the map and the sequence are there already, so none is added or closed,
    # and the checkup picked in the features' pane still gets its 60 % of the width beside the sequence
    ws.add_tab(None, DEFAULT[0]["layout"], select=True)
    settle()
    root = ws.currentWidget()
    before = {p.view_name: p for p in ws.panes(root)}
    before["Features"].set_view("Plasmid Checkup")
    settle()
    after = {p.view_name: p for p in ws.panes(root)}
    assert sorted(after) == ["Map", "Plasmid Checkup", "Sequence"] and after["Sequence"] is before["Sequence"] and after["Map"] is before["Map"]
    share = after["Plasmid Checkup"].width() / (after["Plasmid Checkup"].width() + after["Sequence"].width())
    assert 0.55 < share < 0.65, (after["Plasmid Checkup"].width(), after["Sequence"].width())


def test_16_36_unticking_a_predicted_promoter_unticks_the_RBS_predicted_for_it(app, monkeypatch):
    """Phase 2's RBS is predicted assuming the predicted promoter is applied: unticked, the promoter takes its RBS with it, at once in the table and
    the drawing (the RBS cannot be ticked then, and is ticked again with the promoter), and nothing of them is applied; the CDS no promoter reaches
    is Not expressed."""
    monkeypatch.setattr(plannotate_tool, "_missing", [True])

    def filler(n, seed):
        rnd = random.Random(seed)
        return "".join(rnd.choice("ACG") for _ in range(n))
    rnd = random.Random(1)
    sense = [c for c, a in genetic_code.TABLES[1].codons.items() if a != "*"]
    gene = "ATG" + "".join(rnd.choice(sense) for _ in range(60)) + "TAA"
    start = 150 + len(PROMOTER + "AAAC" + RBS)
    editor = Editor(Document.new_sequence("t", filler(150, 3) + PROMOTER + "AAAC" + RBS + gene + "AAAC" + T1 + filler(150, 4), True), Path("t.gb"))
    editor.add_features([("CDS", f"{start + 1}..{start + len(gene)}", [("label", "g")])])
    with tool_settings.override({(checkup.TOOL, "library"): False, (checkup.TOOL, "predict"): True, (checkup.TOOL, "use_plannotate"): False}):
        panel = checkup_panel.CheckupPanel(None, editor).embed()
        panel.resize(1000, 900)
        panel.show()
        panel.run_checkup()
        panel.confirm_annotate()
        settle()
        table = panel.element_table
        row = {table.item(r, 0).text(): r for r in range(table.rowCount())}
        assert sorted(row) == ["predicted RBS", "predicted promoter", "predicted terminator"], row
        item = lambda name: table.item(row[name], 0)   # noqa: E731
        assert all(item(n).checkState() == Qt.Checked for n in row)
        item("predicted promoter").setCheckState(Qt.Unchecked)
        assert item("predicted RBS").checkState() == Qt.Unchecked and not item("predicted RBS").flags() & Qt.ItemIsUserCheckable
        assert "promoter" in item("predicted RBS").toolTip() and item("predicted terminator").checkState() == Qt.Checked
        assert sorted(f.kind for f in editor.overlay_features) == ["terminator"], "drawn: what is ticked and stands"
        item("predicted promoter").setCheckState(Qt.Checked)
        assert item("predicted RBS").checkState() == Qt.Checked and item("predicted RBS").flags() & Qt.ItemIsUserCheckable
        assert sorted(f.kind for f in editor.overlay_features) == ["RBS", "promoter", "terminator"]
        item("predicted promoter").setCheckState(Qt.Unchecked)
        panel.confirm_elements()
        settle()
        assert panel.phases[1].applied == 1 and panel.result.units == []
        none = panel.units_tree.topLevelItem(0)
        assert (none.text(0), none.child(0).text(0), none.child(0).text(2)) == ("Not transcribed", "g", "Not expressed")
        assert sorted(f.kind for f in panel.copy.features) == ["CDS", "terminator"], "neither the promoter nor its RBS reached the copy"
