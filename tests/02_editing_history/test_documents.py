"""Documents and the files behind them, without a window: saving never damages a file, corrupt files are refused, editing is
exact through undo / redo (bases, features, edited-base ranges, primer steps of the History), copy keeps annotations, the text
exports and the DNAtelier Project file, and the gene groups of the features."""

import random
import time
from pathlib import Path
import pytest

ROOT = Path(__file__).resolve().parents[2]

from dnatelier_core import Document
import primer_db
import selftest
from editor import MAX_SITES, Editor, feature_color, reverse_complement
from file_history import FileHistory
from history_panel import group
from primer_db import add_primers, db, remove_primers, update_primer

rng = random.Random(8)
SEQ = "".join(rng.choice("ACGT") for _ in range(600))


@pytest.fixture(autouse=True)
def private_primer_db(tmp_path, monkeypatch):
    monkeypatch.setattr(primer_db, "_db", primer_db.PrimerDB(tmp_path / "primers.tsv"))


def editor(seq=SEQ, circular=False, features=()):
    doc = Document.new_sequence("t", seq, circular)
    if features:
        doc.add_features(list(features))
    return Editor(doc, Path("t.gb"))


def texts(ed):
    return [text for _, _, text in group(ed.doc.history()[0])]


def names():
    return [r["name"] for r in db().rows]


# ---- copy ----------------------------------------------------------------------------------------------------------------

def features_by_label(ed):
    return {next(v for k, v in f.qualifiers if k == "label"): f for f in ed.doc.copy_features(0, ed.length) if f.kind != "source"}


# ---- saving never damages a file --------------------------------------------------------------------------------------------



# ---- corrupt and truncated files -------------------------------------------------------------------------------------------



# ---- editing -------------------------------------------------------------------------------------------------------------

def test_02_01_random_edits_keep_bases_and_features_then_undo_redo_exactly():
    """500 random edits (insert, delete, replace, overwrite, paste with features, feature add / delete, reverse complement; rotate
    and edits across the origin on plasmids): after each one the bases equal a plain string and every feature covers exactly the
    bases the per-base identity model says, and the edit is exactly one undo step. Then undo everything and redo everything, snapshot by snapshot, and a save and reload keeps every feature. Three seeds, linear
    and circular (app/selftest.py holds the machinery; the app runs short versions)."""
    for circular in (False, True):
        for seed in range(3):
            assert selftest.run_random_edits(seed, circular, 500) == 500, (seed, circular)


def test_02_02_edited_base_ranges_follow_edits_undo_redo_and_saves(tmp_path):
    """The bases edited since the last save: nothing when opened; a typed run is one stretch, replace and paste mark their bases,
    a deletion marks nothing; later edits shift or shrink the ranges; undo / redo keep them consistent; a save clears them, an
    autosave does not; an edit across the circular origin survives undo, redo and rotation."""
    # --- opened, typed, replaced, pasted
    rng = random.Random(5)        # one generator for all bases (a new one per base gave 200 copies of one letter)
    base = "".join(rng.choice("ACGT") for _ in range(200))
    ed = editor(base)
    assert ed.doc.edited_ranges() == []
    ed.set_cursor(10)
    for b in "ACG":
        ed.type_bases(b)
    assert ed.doc.edited_ranges() == [(10, 13)], "typing a run is one stretch"
    ed.select(50, 54)
    ed.type_bases("TT")           # replace four bases by two
    assert ed.doc.edited_ranges() == [(10, 13), (50, 52)]
    assert ed.doc.deleted_points() == [], "a replacement is not a deletion: its new bases are the mark"
    ed.select(150, 153)
    ed.backspace()
    assert ed.doc.deleted_points() == [150], "removed bases leave a marker at the gap"
    ed.undo()
    assert ed.doc.deleted_points() == []
    ed.select(100, 100)
    ed.paste("GGGGG")
    assert ed.doc.edited_ranges()[-1] == (100, 105)

    # --- later edits shift and shrink the ranges
    ed = editor(base)
    ed.set_cursor(100)
    ed.type_bases("AAAA")
    ed.select(0, 10)
    ed.backspace()                # a deletion before: the stretch moves left, nothing new is marked
    assert ed.doc.edited_ranges() == [(90, 94)]
    ed.set_cursor(0)
    ed.type_bases("CC")           # an insertion before: it moves right
    assert ed.doc.edited_ranges() == [(0, 2), (92, 96)]
    ed.select(93, 95)
    ed.backspace()                # a deletion inside shrinks it
    assert ed.doc.edited_ranges() == [(0, 2), (92, 94)]

    # --- undo and redo
    ed = editor(base)
    ed.set_cursor(20)
    ed.type_bases("GG")
    ed.select(5, 8)
    ed.backspace()
    assert ed.doc.edited_ranges() == [(17, 19)]
    ed.undo()                     # the deleted bases come back: the stretch is where it was
    assert ed.doc.edited_ranges() == [(20, 22)]
    ed.undo()                     # undoing an insertion removes its highlight
    assert ed.doc.edited_ranges() == []
    ed.redo()
    assert ed.doc.edited_ranges() == [(20, 22)]
    ed.redo()
    assert ed.doc.edited_ranges() == [(17, 19)]

    # --- a save clears them, an autosave does not
    ed = editor(base)
    ed.set_cursor(30)
    ed.type_bases("TTT")
    ed.doc.write_genbank(str(tmp_path / "auto.gb"))        # what autosave and the project writer use
    assert ed.doc.edited_ranges() == [(30, 33)], "autosave must not count as a save"
    ed.save(tmp_path / "t.gb")
    assert ed.doc.edited_ranges() == []
    ed.set_cursor(0)
    ed.type_bases("A")
    assert ed.doc.edited_ranges() == [(0, 1)]
    ed.undo()
    ed.undo()                     # back before the save: the removed bases are gone, nothing to mark
    assert ed.doc.edited_ranges() == []
    ed.redo()
    assert ed.doc.edited_ranges() == [], "redo back onto the saved state: nothing differs from the file"
    ed.type_bases("C")
    assert ed.doc.edited_ranges(), "something is marked, so the next line clears something"
    ed.doc.modified = False       # FASTA and project saves mark the document saved this way
    assert ed.doc.edited_ranges() == []

    # --- across the circular origin
    ed = editor(base, circular=True)
    ed.select(190, 205)           # 190..199 and 0..4: passes the origin
    ed.type_bases("GGGGGG")
    ranges = ed.doc.edited_ranges()
    assert sum(b - a for a, b in ranges) == 6
    ed.undo()
    assert ed.doc.edited_ranges() == []
    ed.redo()
    assert ed.doc.edited_ranges() == ranges
    ed.set_cursor(0)
    ed.type_bases("A")
    ed.doc.rotate(50)             # rotation keeps them too
    assert sum(b - a for a, b in ed.doc.edited_ranges()) == 7
    ed.doc.undo()
    ed.doc.undo()
    ed.doc.undo()
    assert ed.doc.edited_ranges() == []

    # --- the same across the origin, with the bases as the oracle for the positions. (`base` above is all G: it builds a
    # new Random(5) for every base. Here no G, so the typed G's can be found in the string.)
    pick = random.Random(5)
    circ = "".join(pick.choice("ACT") for _ in range(200))
    ed = editor(circ, circular=True)
    ed.select(190, 205)           # removes 190..199 and 0..4; the G's go where the selection ended, after base[5:190]
    ed.type_bases("GGGGGG")
    model = circ[5:190] + "GGGGGG"
    assert ed.doc.sequence() == model and model.index("G") == 185
    assert ed.doc.edited_ranges() == [(185, 191)]
    assert "".join(ed.doc.sequence()[a:b] for a, b in ed.doc.edited_ranges()) == "GGGGGG"
    ed.set_cursor(0)
    ed.type_bases("A")
    marked = {0} | set(range(186, 192))
    model = "A" + model
    ed.doc.rotate(50)             # every marked base moves 50 back, around the circle
    model = model[50:] + model[:50]
    assert ed.doc.sequence() == model
    now = {p for a, b in ed.doc.edited_ranges() for p in range(a, b)}
    assert now == {(p - 50) % len(model) for p in marked}
    assert sorted(model[p] for p in now) == sorted("AGGGGGG")


def test_02_03_undo_history_steps(monkeypatch, tmp_path):
    """The undo history: annotation changes are named steps; primer database changes are steps that undo and redo in order with
    the base edits without making the document modified (edit, rename, delete, import; a primer changed or taken meanwhile is
    left alone, with a message; a primer that binds more places than are drawn is cut to the first 50 with a message); the DNA lock refuses base edits and their undo but not feature edits; a file of several records
    keeps one log across them, in the order of the edits, following undo and redo."""
    FWD, REV = SEQ[100:124], SEQ[300:324]

    def fresh_db():
        monkeypatch.setattr(primer_db, "_db", primer_db.PrimerDB(tmp_path / f"primers_{time.perf_counter_ns()}.tsv"))

    # --- annotations
    ed = editor()
    ed.add_features([("misc_feature", "11..40", [("label", "alpha")])])
    index = ed.features[0].index
    ed.set_feature(index, "misc_feature", "11..60", [("label", "alpha")])
    ed.set_feature(index, "misc_feature", "11..60", [("label", "beta")])
    ed.delete_feature(index)
    assert texts(ed) == ["Added feature alpha", "Changed feature alpha", "Added feature beta; Deleted feature alpha", "Deleted feature beta"]

    # --- primer changes undo and redo with the edits
    fresh_db()
    ed = editor()
    ed.doc.save_genbank(tmp_path / "t.gb")   # saved: not modified
    assert add_primers(ed, [("pFwd", FWD)], in_file=True)["added"] == 1 and names() == ["pFwd"]
    assert ed.doc.modified, "a primer that becomes the file's own is something new to save"
    assert [s.label for s in ed.primer_sites] == ["pFwd"]
    ed.select(10, 10)
    ed.type_bases("A")   # a base edit between the two primer steps
    assert add_primers(ed, [("pRev", REV)], in_file=True)["added"] == 1
    assert texts(ed) == ["Added primer pFwd", "Inserted 1 bp at 11: A", "Added primer pRev"]
    assert ed.undo() and names() == ["pFwd"] and ed.doc.modified
    assert ed.undo() and ed.doc.sequence() == SEQ and ed.doc.modified and names() == ["pFwd"], "pFwd is still the file's own"
    assert ed.undo() and not ed.doc.modified and names() == [] and not ed.primer_sites, "the primer is no longer matched on the sequence"
    assert not ed.undo()
    assert ed.redo() and names() == ["pFwd"] and ed.redo() and ed.doc.modified and ed.redo() and names() == ["pFwd", "pRev"]
    assert {s.label for s in ed.primer_sites} == {"pFwd", "pRev"}
    assert ed.undo() and ed.undo()
    ed.select(0, 0)
    ed.type_bases("C")
    assert not ed.redo() and names() == ["pFwd"], "a new edit drops what could have been redone, primer steps included"

    # --- a primer that binds more places than are drawn: the first MAX_SITES are listed, the status line and the panel say how many,
    # and a saved file keeps every exact site ---
    fresh_db()
    unit = "ACGTTGCAAGTCCATGCA"
    rep = Editor(Document.new_sequence("rep", unit * (MAX_SITES + 10), False), tmp_path / "rep.gb")
    rep.file_primer_set[("pRep", unit)] = ("pRep", unit)
    said = []
    rep.error.connect(said.append)
    rep.match_primers()
    assert len(rep.primer_sites) == MAX_SITES and rep.cut_primers() == {"pRep": MAX_SITES + 10}
    assert said and f"{MAX_SITES + 10}" in said[-1] and f"first {MAX_SITES}" in said[-1], said
    assert len([f for f in rep.file_primer_features() if f[0] == "primer_bind"]) == MAX_SITES + 10

    # --- editing and deleting a primer
    fresh_db()
    ed = editor()
    add_primers(ed, [("p1", FWD, "first")], in_file=True)
    add_primers(ed, [("p2", REV)], in_file=True)
    row_before = dict(db().find("p1"))
    assert update_primer(ed, "p1", "p1b", FWD, "renamed") and names() == ["p1b", "p2"]
    assert texts(ed)[-1] == "Renamed primer p1 to p1b"
    assert update_primer(ed, "p1b", "p1b", FWD, "edited") and texts(ed)[-1] == "Edited primer p1b"
    assert not update_primer(ed, "p1b", "p2", FWD, ""), "a name that belongs to another primer is refused"
    assert len(texts(ed)) == 4, "and is not a history step"
    remove_primers(ed, ["p1b", "p2"])
    assert names() == [] and texts(ed)[-1] == "Deleted primers p1b, p2"
    assert ed.undo() and names() == ["p1b", "p2"] and db().find("p1b")["note"] == "edited"
    assert ed.undo() and db().find("p1b")["note"] == "renamed"
    assert ed.undo() and names() == ["p1", "p2"] and db().find("p1") == row_before, "back to the original, date included"
    assert ed.redo() and ed.redo() and ed.redo() and names() == []
    assert ed.undo_steps(3) == 3 and names() == ["p1", "p2"] and ed.undo_steps(-3) == 3 and names() == [], "several steps at once"

    # --- importing primers; a primer changed or taken meanwhile is left alone
    fresh_db()
    ed = editor()
    ed.doc.save_genbank(tmp_path / "u.gb")
    report = add_primers(ed, [("a1", FWD), ("a2", REV), ("a3", SEQ[400:424])], "Imported")
    assert report["added"] == 3 and texts(ed) == ["Imported 3 primers: a1, a2, a3"]
    assert add_primers(ed, [("a1", FWD)])["exists"] == 1 and len(texts(ed)) == 1, "nothing added, nothing recorded"
    assert not ed.doc.modified and not ed.in_file("a1", FWD), "a database-only change leaves the document as it was"
    assert add_primers(ed, [("a1", FWD)], in_file=True)["exists"] == 1 and ed.in_file("a1", FWD) and ed.doc.modified
    assert texts(ed)[-1] == "Added primer a1 to this file" and len(texts(ed)) == 2, "an identical primer of the database becomes the file's own, as the checkbox does"
    add_primers(ed, [("a1", FWD)], in_file=True)
    assert len(texts(ed)) == 2, "already the file's own: nothing recorded"
    assert ed.undo() and not ed.in_file("a1", FWD) and not ed.doc.modified and names() == ["a1", "a2", "a3"]
    assert ed.redo() and ed.in_file("a1", FWD) and ed.doc.modified
    assert ed.undo() and not ed.in_file("a1", FWD)
    errors = []
    ed.error.connect(errors.append)
    update_primer(None, "a2", "a2", REV, "changed elsewhere")   # another document changes a2 meanwhile
    assert ed.undo() and names() == ["a2"] and db().find("a2")["note"] == "changed elsewhere", "a1 and a3 go, a2 stays as it is"
    assert errors and "a2" in errors[-1] and "changed since" in errors[-1]
    assert ed.redo() and names() == ["a1", "a2", "a3"] and "a2" in errors[-1], "redo puts a1 and a3 back; a2 is there already"
    remove_primers(ed, ["a1"])
    add_primers(None, [("a1", SEQ[500:524])])
    assert ed.undo() and db().find("a1")["sequence"] == SEQ[500:524] and "a1" in errors[-1] and "used now" in errors[-1]

    # --- the DNA lock
    ed = editor()
    messages = []
    ed.error.connect(messages.append)
    ed.set_cursor(5)
    assert ed.type_bases("ACGT")       # unlocked: a base edit
    ed.dna_locked = True
    assert not ed.type_bases("A") and not ed.backspace() and not ed.paste("ACGT")
    assert messages and "locked" in messages[0]
    ed.add_features([("misc_feature", "1..20", [("label", "ok")])])   # features still change
    assert ed.undo(), "the feature: allowed"
    assert not ed.undo() and ed.doc.sequence() != SEQ, "the typed bases: refused while locked"
    ed.dna_locked = False
    assert ed.undo() and ed.doc.sequence() == SEQ

    # --- one log across the records of a file
    h = FileHistory()
    h.observe("A", 0, 0)
    h.observe("B", 0, 0)                 # starting points
    h.observe("A", 1, 0)
    h.observe("B", 1, 0)
    h.observe("A", 2, 0)
    assert h.undo_log == ["A", "B", "A"] and h.next_undo() == "A"
    h.observe("A", 1, 1)                 # undo in A
    assert h.undo_log == ["A", "B"] and h.redo_log == ["A"] and h.next_redo() == "A" and h.next_undo() == "B"
    h.observe("B", 0, 1)                 # undo in B
    assert h.undo_log == ["A"] and h.redo_log == ["A", "B"] and h.next_redo() == "B"
    h.observe("B", 1, 0)                 # redo in B
    assert h.undo_log == ["A", "B"] and h.redo_log == ["A"]
    h.observe("A", 2, 0)                 # a new edit in A: A's undone step cannot come back
    assert h.undo_log == ["A", "B", "A"] and h.redo_log == []
    h.reset()
    assert h.undo_log == h.redo_log == [] and h.next_undo() is None
    h.undo_log, h.redo_log = ["A", "B", "A"], ["B", "A"]   # each record's own summaries, in the order of the edits
    undo, redo = h.steps({"A": (["a1", "a2"], ["a3"]), "B": (["b1"], ["b2"])})
    assert undo == [("A", "a1"), ("B", "b1"), ("A", "a2")]
    assert redo == [("A", "a3"), ("B", "b2")], "redo order: the next one first"


def test_02_04_copy_reverse_complement_keeps_annotations_flipped():
    """Copy Reverse Complement keeps the annotations of the selection flipped (a join keeps both parts), a plain copy keeps them
    unflipped (pasted over a selected feature, the new features get lanes and colours of their own); it works across the origin, and
    the reverse complement of the reverse complement is the plain copy."""
    rng = random.Random(9)        # one generator for all bases: the text can tell an offset or a reversal
    seq = "".join(rng.choice("ACGT") for _ in range(300))
    feats = [("gene", "61..100", [("label", "top")]), ("gene", "complement(111..140)", [("label", "bottom")]),
             ("CDS", "join(51..60,121..130)", [("label", "split")])]
    # --- reverse complement: flipped, pasted with the bases
    ed = editor(seq, features=feats)
    ed.select(40, 160)
    mime = ed.copy_reverse_complement_mime()
    assert mime.text() == reverse_complement(seq[40:160])
    target = editor("A" * 50)
    target.set_cursor(10)
    assert target.paste_mime(mime)
    assert target.doc.sequence()[10:130] == reverse_complement(seq[40:160])
    pasted = features_by_label(target)
    assert set(pasted) == {"top", "bottom", "split"}
    for label, strand in (("top", -1), ("bottom", 1), ("split", -1)):
        assert pasted[label].strand == strand, f"{label}: the strand is flipped"
    # "top" covered 61..100 of the original: in the reversed copy of 41..160, pasted at 10
    assert pasted["top"].location == "complement(%d..%d)" % (10 + 160 - 100 + 1, 10 + 160 - 61 + 1)
    assert pasted["split"].location.startswith("complement(join("), "a join keeps both parts, in the new reading order"
    # Exact locations by hand: a base at 0-based p of the copied 40..159 lands at 10 + 159 - p. bottom [110,140) -> [30,60);
    # split's parts [50,60) -> [110,120) and [120,130) -> [40,50), listed in the new reading order.
    assert pasted["bottom"].location == "31..60"
    assert pasted["split"].location == "complement(join(41..50,111..120))"

    # --- the plain copy keeps them unflipped
    ed = editor(seq, features=feats)
    ed.select(40, 160)
    target = editor("A" * 50)
    target.set_cursor(0)
    assert target.paste_mime(ed.copy_mime())
    pasted = features_by_label(target)
    assert pasted["top"].strand == 1 and pasted["bottom"].strand == -1

    # --- pasted over a selected feature: one feature goes, one comes (same count, same indices, now naming other features); the lanes
    # and colours are made again, so the pasted gene is drawn in the gene colour, not in that of the misc_feature it replaced
    ed = editor(seq, features=[("gene", "61..100", [("label", "top")])])
    ed.select(60, 100)
    target = editor("A" * 200, features=[("misc_feature", "21..30", [("label", "old")]), ("CDS", "101..150", [("label", "keep")])])
    target.select_feature(next(i for i, f in target.by_index.items() if f.label == "old"))
    assert target.paste_mime(ed.copy_mime())
    assert set(features_by_label(target)) == {"top", "keep"}
    for f in target.shown:
        assert f.index in target.lanes and target.colors[f.index] == feature_color(f), f.label
    # a pasted feature of a hidden type is not drawn, but the Feature Table lists it with its colour
    target.set_display(hidden_kinds={"misc_feature"})
    source = editor(seq, features=[("misc_feature", "11..20", [("label", "hid")])])
    source.select(10, 20)
    target.set_cursor(0)
    assert target.paste_mime(source.copy_mime())
    for f in target.features:
        assert target.colors[f.index] == feature_color(f), f.label

    # --- across the origin, and twice is the original
    ed = editor(seq, circular=True, features=feats)
    ed.select(280, 320)   # 280..299 and 0..19
    mime = ed.copy_reverse_complement_mime()
    assert mime.text() == reverse_complement(seq[280:] + seq[:20])
    middle = editor("A" * 10)
    middle.set_cursor(0)
    middle.paste_mime(mime)
    middle.select(0, 40)
    assert middle.copy_reverse_complement_mime().text() == seq[280:] + seq[:20]

    # --- a feature across the origin goes along, at the place the bases say
    varied = seq
    ed = editor(varied, circular=True, features=[("misc_feature", "join(291..300,1..10)", [("label", "ori")])])
    ed.select(280, 320)   # copied: varied[280:300] + varied[0:20]; ori is copy[10:30], which the reversal keeps at [10,30)
    target = editor("A" * 10)
    target.set_cursor(0)
    assert target.paste_mime(ed.copy_reverse_complement_mime())
    ori = features_by_label(target)["ori"]
    assert ori.location == "complement(11..30)"
    assert target.doc.sequence()[10:30] == reverse_complement(varied[290:300] + varied[:10])


# ---- drawing ------------------------------------------------------------------------------------------------------------------





def test_02_05_a_feature_through_the_origin_is_one_stretch_for_every_reader_and_edits_at_the_origin_keep_it_whole():
    """units.spans / extent / contains / read_dna hold a feature across the origin as ONE stretch (end past the length, positions read
    modulo it, bases read across; `pieces` cuts it at the origin for what slices or draws); bases typed at either end of the sequence go inside it with no hole and into the `source` feature;
    an overwrite across the origin is one undo step; a minus-strand join written in reading order is the same feature as complement(join(...))."""
    import units
    seq = "ACGT" * 25
    doc = Document.new_sequence("c", seq, True)
    doc.add_features([("gene", "complement(join(95..100,1..10))", [("label", "g")]), ("gene", "join(11..20,31..40)", [("label", "j")]),
                      ("source", "1..100", [])])
    g, j = doc.features()[:2]
    assert units.spans(g, 100, True) == [(94, 110)] and units.extent(g, 100, True) == (94, 110) and g.strand == -1
    assert units.spans(j, 100, True) == [(10, 20), (30, 40)] and units.extent(j, 100, True) == (10, 40)
    assert units.pieces(g, 100, True) == [(94, 100), (0, 10)] and units.pieces(j, 100, True) == [(10, 20), (30, 40)], "cut at the origin"
    assert g.location == "complement(join(95..100,1..10))", "the text is the usual GenBank join; only the memory holds one range"
    assert [units.contains(g, p, 100, True) for p in (93, 94, 99, 0, 9, 10, 104, 110)] == [False, True, True, True, True, False, True, False]
    assert units.read_dna(doc, g) == seq[94:] + seq[:10] and units.read_dna(doc, j) == seq[10:20] + seq[30:40]
    # bases typed at the origin and after the last base go into the feature through it and into the whole-sequence source
    doc.insert(0, "TTT")
    assert doc.features()[0].location == "complement(join(98..103,1..13))" and doc.features()[2].location == "1..103"
    doc.insert(103, "GG")
    assert doc.features()[0].location == "complement(join(98..105,1..13))" and doc.features()[2].location == "1..105"
    assert units.read_dna(doc, doc.features()[0]) == doc.sequence(97, 105) + doc.sequence(0, 13)
    # an overwrite across the origin is ONE undo step and moves no feature
    before, steps = doc.sequence(), len(doc.history()[0])
    doc.overwrite_across_origin(103, "NNNN")
    assert doc.sequence() == "NN" + before[2:103] + "NN" and len(doc.history()[0]) == steps + 1
    assert doc.features()[0].location == "complement(join(98..105,1..13))"
    assert doc.undo() and doc.sequence() == before and len(doc.history()[0]) == steps
    # a minus-strand join written in READING order (parts high to low) is the same feature as complement(join(...)): same stretch, same protein,
    # whether it stays inside the sequence or goes round the origin (hand-computed: reading ATGAAA + TGGTAA is M K W stop)
    import sequence_view
    for text, usual, top, want in (("join(complement(31..36),complement(11..16))", "complement(join(11..16,31..36))",
                                    "A" * 10 + "TTACCA" + "A" * 14 + "TTTCAT" + "A" * 64, (10, 36)),
                                   ("join(complement(1..6),complement(95..100))", "complement(join(95..100,1..6))",
                                    "TTTCAT" + "A" * 88 + "TTACCA", (94, 106))):
        ring = Document.new_sequence("r", top, True)
        ring.add_features([("CDS", text, []), ("CDS", usual, [])])
        a, b = ring.features()
        assert a.location == (text if want[1] <= 100 else usual) and b.location == usual, "the text is kept as written, except a part across the origin, written in the usual order"
        assert units.spans(a, 100, True) == units.spans(b, 100, True) and units.extent(a, 100, True) == want and a.strand == -1
        assert [x[1] for x in sequence_view.cds_codons(ring, a)] == [x[1] for x in sequence_view.cds_codons(ring, b)] == list("MKW*")
