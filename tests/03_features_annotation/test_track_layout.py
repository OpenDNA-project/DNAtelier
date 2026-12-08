"""Alignment-view track layout: moving, grouping, reloading and the bulk helpers."""

from pathlib import Path
from types import SimpleNamespace
import pytest

ROOT = Path(__file__).resolve().parents[2]

from dnatelier_core import Document
import primer_db
import track_layout
from editor import Editor
from primer_db import db


@pytest.fixture(autouse=True)
def private_primer_db(tmp_path, monkeypatch):
    monkeypatch.setattr(primer_db, "_db", primer_db.PrimerDB(tmp_path / "primers.tsv"))


def names():
    return [r["name"] for r in db().rows]


# ---- exports and the project file ------------------------------------------------------------------------------------------



def test_03_07_track_layout_moves_groups_reloads_and_bulk_helpers(tmp_path):
    """The Alignment view's track layout (track_layout), which the Tracks panel edits: rows move between groups without being
    lost or doubled, every change is announced once, a saved layout comes back for the rows the file has now, the helpers
    behind Group by Name, the colour range and Fit give the values worked out by hand, and the Editor keeps loaded tracks'
    rows apart (a second file of the same name, a file named like a built-in row)."""
    changes = []   # each change announced: True when made by hand (a project has something new to save)
    L = track_layout.Layout(changes.append)
    assert L.keys() == list(track_layout.BUILTIN) and [g.name for g in L.groups()] == ["Sequence"] and L.keys()[0] == "Bases"
    # before anything is chosen: the bases and the features frozen, the GC % hidden, the rest shown and free to scroll
    assert [(k, L.style(k).shown, L.style(k).frozen) for k in L.keys()] == [
        ("Bases", True, True), ("Features", True, True), ("Primers", True, False), ("Query hits", True, False), ("GC %", False, False)]
    L.add(["a.bed", "b.bed"], "Hub")
    L.add(["c.bed", "a.bed"])   # a.bed is already there: not added twice
    assert L.keys() == [*track_layout.BUILTIN, "a.bed", "b.bed", "c.bed"] and changes == [False, False]
    L.move(["c.bed", "a.bed"], "Hub")   # in display order, to the end of the group
    assert L.group("Hub").keys == ["b.bed", "a.bed", "c.bed"] and "c.bed" not in L.nodes
    L.collapse("Hub", True)
    # a drag and drop: the tree's order; a row the tree does not hold (a.bed) is kept at the end, never lost; collapsed kept
    L.set_tree([("Hub", ["c.bed"]), (None, ["b.bed"]), ("Sequence", list(track_layout.BUILTIN))])
    assert L.keys() == ["c.bed", "b.bed", *track_layout.BUILTIN, "a.bed"] and L.group("Hub").collapsed
    # a height set by hand goes with a new display mode (each mode has its own), not with another change
    L.restyle(["b.bed"], height=40, label="B")
    L.restyle(["b.bed"], shown=False)
    assert L.style("b.bed").height == 40 and L.label("b.bed") == "B" and L.label("a.bed") == "a.bed"
    L.restyle(["b.bed"], mode="dense")
    assert L.style("b.bed").height is None and changes == [False, False] + [True] * 6
    L.remove(["c.bed"])   # the group it leaves empty goes with it
    assert L.group("Hub") is None and "c.bed" not in L.styles
    assert L.rename_group("Sequence", "Built-in") and not L.rename_group("Built-in", "")
    L.ungroup("Built-in")
    assert L.groups() == [] and L.keys() == ["b.bed", *track_layout.BUILTIN, "a.bed"]
    # saved and loaded for the rows the file has now: b.bed gone, d.bed new (at the end), a value that cannot be read ignored
    L.move(["a.bed"], "G")
    L.restyle_each({"a.bed": {"mode": "condensed", "color": "#00ff00"}})
    saved = L.to_json()
    assert saved["styles"] == {"b.bed": {"shown": False, "mode": "dense", "label": "B"},
                               "a.bed": {"mode": "condensed", "color": "#00ff00"}}
    saved["styles"]["a.bed"]["height"] = "tall"
    saved["nodes"].append({"keys": ["x"]})   # (a node that is neither a row nor a group: skipped)
    back = track_layout.Layout()
    back.load_json(saved, [*track_layout.BUILTIN, "a.bed", "d.bed"])
    assert back.keys() == [*track_layout.BUILTIN, "a.bed", "d.bed"] and back.group("G").keys == ["a.bed"]
    assert back.style("a.bed").height is None and back.style("a.bed").mode == "condensed" and "b.bed" not in back.styles
    # freezing is saved too, against each row's own default (the features stay frozen, the GC % hidden, unless changed)
    back.restyle(["Primers"], frozen=True)
    back.restyle(["Bases"], frozen=False)
    again = track_layout.Layout()
    again.load_json(back.to_json(), back.keys())
    assert [(again.style(k).frozen, again.style(k).shown) for k in ("Primers", "Bases", "Features", "GC %")] == [
        (True, True), (False, True), (True, True), (False, False)]
    # Group by Name: the first parts of the names; a group of one is not made
    names = ["HDTM_GluP0A", "HDTM_GluP0B", "RNAseq_Glu_Plus", "solo", "A6S_1_Pos", "A6S_1_Neg", "A6S_2_Pos"]
    assert track_layout.name_groups(names, 1) == {"HDTM_GluP0A": "HDTM", "HDTM_GluP0B": "HDTM", "A6S_1_Pos": "A6S",
                                                  "A6S_1_Neg": "A6S", "A6S_2_Pos": "A6S"}
    assert track_layout.name_groups(names, 2) == {"A6S_1_Pos": "A6S_1", "A6S_1_Neg": "A6S_1"}
    named = track_layout.Layout()
    named.add(names, "Hub")
    named.group_by_name(names, 1)   # the emptied group goes; what is not grouped stays where it was
    assert [(g.name, g.keys) for g in named.groups()] == [("Sequence", list(track_layout.BUILTIN)), ("Hub", ["RNAseq_Glu_Plus", "solo"]),
                                                          ("HDTM", names[:2]), ("A6S", names[4:])]
    # light to dark from #3949ab (57, 73, 171): light = c + (255 - c) * 0.65, dark = c * 0.6, the middle halfway
    assert track_layout.gradient("#3949ab", 3) == ["#babfe2", "#6e76a4", "#222c67"]
    assert track_layout.gradient("#3949AB", 1) == ["#3949ab"]
    # Fit: (100 - 3 * 6) // 3 = 27 px each, never over a row's natural height nor under its least
    assert track_layout.fit_heights({"a": (10, 33), "b": (10, 15), "c": (10, 40)}, 100, 6) == {"a": 27, "b": 15, "c": 27}
    assert track_layout.fit_heights({"a": (10, 33), "b": (10, 15)}, 20, 6) == {"a": 10, "b": 10}
    # the Editor's rows: unique names against every row, a BAM's three rows, a track's colour kept when another goes
    ed = Editor(Document.new_sequence("t", "ACGT" * 25, False), "t.gb")
    for name in ("a.bed", "a.bed", "Features"):
        ed.add_track(SimpleNamespace(name=name, kind="track", path=name), "G")
    ed.add_track(SimpleNamespace(name="r.bam", kind="bam", path="r.bam"))
    assert [t.name for t in ed.tracks] == ["a.bed", "a.bed (2)", "Features (2)"]
    assert ed.row_keys()[len(track_layout.BUILTIN):] == ["a.bed", "a.bed (2)", "Features (2)", "r.bam", "r.bam variants", "r.bam reads"]
    assert ed.row_table["r.bam reads"][0] == "reads" and ed.track_of("r.bam variants").name == "r.bam"
    ed.remove_tracks(["a.bed (2)", "r.bam"])
    assert ed.row_keys()[len(track_layout.BUILTIN):] == ["a.bed", "Features (2)"] and ed.track_layout.group("G").keys == ["a.bed", "Features (2)"]
    assert [t.color_index for t in ed.tracks] == [0, 2]
    # signal tracks: in their own list; overlaid in the first one's row, and separated again (from any of them)
    for name in ("p.bw", "m.bw", "x.bw"):
        ed.add_track(SimpleNamespace(name=name, kind="signal", path=name))
    assert [s.name for s in ed.signals] == ["p.bw", "m.bw", "x.bw"] and len(ed.loaded()) == 5 and ed.row_table["m.bw"][0] == "signal"
    ed.track_layout.overlay(["p.bw", "m.bw", "x.bw"])
    assert [ed.track_layout.style(k).overlay for k in ("p.bw", "m.bw", "x.bw")] == [None, "p.bw", "p.bw"]
    ed.track_layout.separate(["m.bw"])
    assert [ed.track_layout.style(k).overlay for k in ("m.bw", "x.bw")] == [None, "p.bw"]
    ed.track_layout.separate(["p.bw"])   # (the row they are drawn in: all of them)
    # highlighted regions: kept in order of start, saved and read back with the layout; BED out and in (name and colour kept), the
    # lines that are not regions of this sequence named
    L = ed.track_layout
    L.add_regions([track_layout.Region(50, 60, "b", "#26a69a"), track_layout.Region(10, 20, "a")])
    L.change_regions(L.regions[:1], name="first")
    assert [(r.start, r.end, r.name, r.color) for r in L.regions] == [(10, 20, "first", "#ffb300"), (50, 60, "b", "#26a69a")]
    # each is a feature of its own kind: not in the file's feature lists, and the layout no longer carries them
    assert [f.kind for f in ed.highlights] == ["highlight", "highlight"] and not [f for f in ed.features if f.kind == "highlight"]
    assert "regions" not in L.to_json()
    # so they follow an edit and come back with Undo
    ed.select(0, 0)
    ed.type_bases("AAAA")
    assert [(r.start, r.end) for r in L.regions] == [(14, 24), (54, 64)]
    ed.undo()
    assert [(r.start, r.end, r.name) for r in L.regions] == [(10, 20, "first"), (50, 60, "b")]
    bed = track_layout.regions_bed(L.regions, "t", ed.length)
    assert bed == "t\t10\t20\tfirst\t0\t.\t10\t20\t255,179,0\nt\t50\t60\tb\t0\t.\t50\t60\t38,166,154\n"
    read, unread = track_layout.read_regions_bed("track name=x\n" + bed + "t 5 8\nt\t90\t200\nnot a line\n", 100)
    assert read == L.regions + [track_layout.Region(5, 8)] and unread == ["line 5: 90-200 is not within 0-100", "line 6: not sequence, start, end"]
    ed.set_feature(None, "misc_feature", "81..90", [("label", "late")])   # selected; after the highlights in the file's list
    late = ed.current_feature
    L.remove_regions(L.regions[:1])
    assert [r.name for r in L.regions] == ["b"]
    assert late not in ed.by_index or ed.by_index[late].label != "late"   # (the deletion shifted it)
    assert ed.current_feature is None, "removing a highlight shifts the later indices: no feature stays selected by a stale one"
    # a project saved before they were features: its regions become features, which does not make the file modified and is not a
    # step Undo could take back
    old_project = Editor(Document.new_sequence("p", "ACGT" * 25, False), "p.dnatelier")
    old_project.doc.modified = False
    old_project.track_layout.load_json({"nodes": [], "styles": {}, "regions": [
        {"start": 10, "end": 20, "name": "kept", "color": "#26a69a"}, {"start": 30, "end": 20}, {"start": "x"},
        {"start": 90, "end": 200}]}, old_project.row_keys(), old_project.length)
    assert [(r.start, r.end, r.name) for r in old_project.track_layout.regions] == [(10, 20, "kept")]
    assert not old_project.doc.modified and old_project.doc.history() == ([], [])
    # on a circle, a region through the origin is ONE region (its end past the length), drawn, exported and recapped in two pieces
    ring = Editor(Document.new_sequence("r", "ACGT" * 25, True), "r.gb")
    ring.track_layout.add_regions([track_layout.Region(90, 110, "over")])
    (over,) = ring.track_layout.regions
    assert (over.start, over.end) == (90, 110) and track_layout.region_pieces(over, ring.length) == [(90, 100), (0, 10)]
    assert track_layout.regions_bed([over], "r", ring.length) == "r\t90\t100\tover\t0\t.\t90\t100\t255,179,0\nr\t0\t10\tover\t0\t.\t0\t10\t255,179,0\n"
    assert ring.doc.features()[0].location == "join(91..100,1..10)"
    # and the file keeps them: saved and read back, the highlights are there and still out of the feature list
    path = tmp_path / "ring.gb"
    ring.doc.write_genbank(str(path), None)
    again = Editor(Document(str(path)), path)
    assert [(r.start, r.end, r.name, r.color) for r in again.track_layout.regions] == [(90, 110, "over", "#ffb300")]
    assert not again.features
    # a region is ONE stretch: a highlight another program gave two parts is read from its first base to its last, and written so
    # when it is renamed. One with no part on this record is no region (it stopped the list): like any such feature it stays in
    # the file, and the file's note says so.
    path = tmp_path / "parts.gb"
    path.write_text("LOCUS       s                        100 bp    DNA     linear UNK 01-JAN-1970\n"
                    "FEATURES             Location/Qualifiers\n"
                    "     highlight       join(11..20,51..60)\n                     /label=\"two\"\n"
                    "     highlight       J00194.1:100..202\n                     /label=\"far\"\n"
                    "ORIGIN\n        1 " + " ".join(["ACGTACGTAC"] * 6) + "\n       61 " + " ".join(["ACGTACGTAC"] * 4) + "\n//\n")
    parts = Editor(Document(str(path)), path)
    (two,) = parts.track_layout.regions
    assert len(parts.highlights) == 2 and any("another record" in note for note in parts.doc.notes), parts.doc.notes
    assert (two.start, two.end) == (10, 60) and track_layout.region_pieces(two, parts.length) == [(10, 60)]
    parts.track_layout.change_regions([two], name="renamed", color="#26a69a")
    assert sorted((f.label, f.location) for f in parts.highlights) == [("far", "J00194.1:100..202"), ("renamed", "11..60")]
    assert [(r.start, r.end, r.name, r.color) for r in parts.track_layout.regions] == [(10, 60, "renamed", "#26a69a")]
    assert ed.track_layout.style("x.bw").overlay is None
    sig = track_layout.Layout()
    sig.load_json({"nodes": ["s"], "styles": {"s": {"render": "heatmap", "summary": "max", "range": "fixed", "low": -2, "high": 5.5,
                                                    "overlay": "t"}, "t": {"render": "dots", "range": "own", "low": True}}}, ["s", "t"])
    assert (sig.style("s").render, sig.style("s").summary, sig.style("s").range, sig.style("s").low, sig.style("s").high) == ("heatmap", "max", "fixed", -2, 5.5)
    assert (sig.style("t").render, sig.style("t").range, sig.style("t").low) == ("bars", "auto", 0.0)   # (values it cannot read: defaults)
    # a project keeps the layout: a change by hand there is something to save; loading a track is not (a GenBank file: neither)
    for path, marked in (("w.dnatelier", True), ("w.gb", False)):
        doc = Document.new_sequence("w", "ACGT" * 25, False)
        doc.modified = False
        proj = Editor(doc, path)
        proj.add_track(SimpleNamespace(name="x.bed", kind="track", path="x.bed"))
        assert not proj.doc.modified
        proj.track_layout.restyle(["x.bed"], shown=False)
        assert proj.doc.modified == marked, path
