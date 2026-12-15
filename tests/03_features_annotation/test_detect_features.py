"""Detect Features' own rules (app/annotation.py, app/plannotate_run.py), shared by the window and the `annotate` command: which hits
of DNAtelier and pLannotate are one thing, where a pLannotate row lies, and when a part is already annotated (also through the origin)."""

import copy
from types import SimpleNamespace

from dnatelier_core import Document


def test_03_23_detect_features_merges_only_the_same_thing_in_the_same_place():
    import annotation
    hit = lambda kind, s, e, strand, origin: SimpleNamespace(name=kind, kind=kind, start=s, end=e, strand=strand, origin=origin, also=None, source=origin)
    own = [hit("terminator", 100, 200, 1, "DNAtelier"), hit("CDS", 300, 600, 1, "DNAtelier"), hit("promoter", 700, 760, 1, "DNAtelier")]
    theirs = [hit("terminator", 105, 200, -1, "pLannotate"),   # same bases, other strand: a terminator is annotated on either
              hit("CDS", 300, 600, -1, "pLannotate"),          # same bases but a coding sequence on the other strand: another gene
              hit("misc_feature", 700, 760, 1, "pLannotate"),  # only says misc_feature: the same thing
              hit("terminator", 1000, 1050, 1, "pLannotate")]
    merged = annotation.merge(own, theirs)
    assert [(h.kind, h.start, h.origin) for h in merged] == [("terminator", 100, annotation.BOTH), ("CDS", 300, "DNAtelier"), ("CDS", 300, "pLannotate"),
                                                              ("promoter", 700, annotation.BOTH), ("terminator", 1000, "pLannotate")]
    assert merged[0].also is theirs[0] and merged[0].source == "DNAtelier + pLannotate"


def test_03_24_plannotate_rows_become_positions_the_way_the_windows_draw_them():
    import plannotate_run
    rows = plannotate_run.rows_from([
        {"name": "AmpR", "type": "CDS", "qstart": 520, "qend": 1381, "sframe": 1, "pident": 100.0, "abs percmatch": 100.0, "db": "snapgene", "fragment": False, "blurb": None},
        {"name": "f1 ori", "type": "origin of replication", "qstart": 5900, "qend": 40, "sframe": -1, "pident": 99.34, "abs percmatch": 96.67, "db": "snapgene", "fragment": True, "blurb": "x"}], 5936)
    assert [(r["start"], r["end"], r["strand"], r["kind"], r["identity"], r["fragment"]) for r in rows] == [
        (520, 1381, 1, "CDS", 1.0, False), (5900, 5976, -1, "rep_origin", 0.9934, True)]   # across the origin: the end runs past the length, like a library hit


def test_03_25_detect_features_calls_a_part_known_only_when_a_feature_covers_exactly_its_bases():
    import annotation
    having = lambda start, end, strand=1, spans=None: SimpleNamespace(length=1000, circular=True, doc=SimpleNamespace(features_in=lambda a, b: [
        SimpleNamespace(kind="terminator", strand=strand, spans=spans or [(start, end)])]))
    # a feature through the origin, join(951..1000,1..20), is the hit 950..1020 (end past the length), annotated and turned the same way
    across = having(0, 0, spans=[(950, 1020)])
    assert annotation.already_there(across, "terminator", 950, 1020, 1) and not annotation.already_there(across, "terminator", 950, 1010, 1)
    assert annotation.reversed_twin(having(0, 0, -1, [(950, 1020)]), "terminator", 950, 1020, 1) is not None
    assert [annotation.turned(t) for t in ("101..160", "complement(101..160)", "join(complement(5..9),complement(1..3))")] == [
        "complement(101..160)", "101..160", "join(1..3,5..9)"]


def test_03_26_a_hit_that_covers_a_feature_of_the_file_is_an_update_ticked_only_for_an_exact_match(tmp_path, monkeypatch):
    """Detect Features lists a hit on bases the file already annotates differently as an update row that replaces the feature (kind,
    location, label, notes; the user's old label and notes kept in a "Replaced ..." note, the source named; the feature's reading frame,
    genetic code and colours kept, the reading frame only when the hit starts on the same base). It is ticked only
    for a hit on exactly the file feature's bases that matches the part's sequence exactly, and not when the file's name is one the rules
    know (AmpR) or the feature is already the part. Applying the ticked rows is one undo step: additions, updates and turns together. Of
    several hits over one file feature only the best is ticked (and applied if all are ticked; the same feature number on two records is two features); a new fragment is listed, never ticked."""
    import annotation
    from editor import Editor
    from made_sequences import dna
    parts = {name: dna(90, i) for i, name in enumerate(["bla", "gfpx", "Pfake", "Tfake", "Pnew", "Pturn"], start=1)}
    kinds = {"bla": "CDS", "gfpx": "CDS", "Pfake": "promoter", "Tfake": "terminator", "Pnew": "promoter", "Pturn": "promoter"}
    monkeypatch.setattr(annotation, "load_parts", lambda kinds_=None: [SimpleNamespace(
        name=n, kind=kinds[n], sequence=s, source="made up", collection="test", organism="", strength=None, units="") for n, s in parts.items()])
    gap = dna(60, 99)
    seq = "".join(gap + s for s in parts.values()) + gap
    at = {name: 60 + i * 150 for i, name in enumerate(parts)}   # 0-based start of each part
    where = lambda name, a=0, b=0: f"{at[name] + 1 + a}..{at[name] + 90 + b}"
    doc = Document.new_sequence("t", seq, True)
    doc.add_features([
        ("CDS", where("bla"), [("label", "unkgene"), ("note", "mine"), ("codon_start", "1"), ("transl_table", "4"), ("ApEinfo_fwdcolor", "#ff0000"),
                               ("ApEinfo_revcolor", "#ff0000")]),           # exact bases, exact sequence, a name that says nothing: ticked update
        ("CDS", where("gfpx"), [("label", "AmpR")]),                                 # exact, but a name the rules know: listed, not ticked
        ("promoter", where("Pfake"), [("label", "Pfake")]),                          # already the part: nothing to do
        ("misc_feature", where("Tfake", 8, 0), [("label", "mine too"), ("note", "n1"), ("note", "n2"), ("transl_table", "4"), ("ApEinfo_fwdcolor", "#00ff00")]),   # covers most of it, not exactly: not ticked
        ("promoter", "complement(" + where("Pturn") + ")", [("label", "back")])])    # the other way round: turned
    ed = Editor(doc, tmp_path / "t.gb")
    hits = {h.name: h for h in annotation.detect(ed)}
    assert {n: (h.update.label if h.update is not None else None) for n, h in hits.items()} == {
        "bla": "unkgene", "gfpx": "AmpR", "Pfake": None, "Tfake": "mine too", "Pnew": None, "Pturn": None}
    assert hits["Pturn"].reversed is not None and hits["Pfake"].known and not hits["Pnew"].known
    chosen = annotation.default_choice(list(hits.values()))
    assert {h.name for h in chosen} == {"bla", "Pnew", "Pturn"}   # the exact update, the new part, the turn; AmpR and the loose cover are listed only
    assert annotation.status(hits["bla"]).startswith("annotated differently") and annotation.status(hits["Pnew"]) == "new"
    steps = len(ed.doc.history()[0])
    assert annotation.apply_hits(ed, chosen + [hits["Tfake"]]) == (1, 1, 2)   # (added, turned, updated): the user also ticked the loose one
    assert len(ed.doc.history()[0]) == steps + 1, "additions, updates and turns are one undo step"
    by = {f.label: f for f in ed.doc.features()}
    assert "unkgene" not in by and "mine too" not in by and by["back"].strand == 1
    bla = by["bla"]
    assert (bla.kind, bla.spans) == ("CDS", [(at["bla"], at["bla"] + 90)])
    notes = [v for k, v in bla.qualifiers if k == "note"]
    assert notes[0].startswith("detected: 100 % identity to made up") and notes[1:] == ["Replaced unkgene: mine"]
    assert {k: v for k, v in bla.qualifiers if k != "note"} == {"label": "bla", "codon_start": "1", "transl_table": "4", "ApEinfo_fwdcolor": "#ff0000",
                                                               "ApEinfo_revcolor": "#ff0000"}, "the reading frame, the genetic code and the colours are the file's"
    tfake = by["Tfake"]   # the update takes the part's own location and kind: the file's shorter misc_feature is gone
    assert (tfake.kind, tfake.spans) == ("terminator", [(at["Tfake"], at["Tfake"] + 90)])
    assert [v for k, v in tfake.qualifiers if k == "note"][1:] == ["Replaced mine too: n1; n2"]
    assert dict(tfake.qualifiers).get("ApEinfo_fwdcolor") == "#00ff00" and "transl_table" not in dict(tfake.qualifiers), "the colour is kept, a table only for a CDS"
    assert by["Pnew"].kind == "promoter"
    ed.undo()
    assert {f.label for f in ed.doc.features()} == {"unkgene", "AmpR", "Pfake", "mine too", "back"} and ed.doc.features()[-1].strand == -1
    # a pLannotate fragment over a file feature is listed as an update and never ticked, however exact it is
    rows = [{"name": "AmpR", "kind": "CDS", "start": at["bla"], "end": at["bla"] + 90, "strand": 1, "identity": 1.0, "match": 0.4, "database": "snapgene", "fragment": True, "note": ""}]
    (frag,) = annotation.plannotate_hits(ed, rows)
    assert frag.update.label == "unkgene" and annotation.default_choice([frag]) == []
    # a new fragment (over no feature of the file) is listed and never ticked; ticked by the user, it is added
    rows = [{"name": "CmR", "kind": "CDS", "start": len(seq) - 50, "end": len(seq) - 10, "strand": 1, "identity": 1.0, "match": 0.4, "database": "snapgene", "fragment": True, "note": ""}]
    (new_frag,) = annotation.plannotate_hits(ed, rows)
    assert (new_frag.update, new_frag.known, new_frag.name) == (None, False, "CmR (fragment)") and annotation.default_choice([new_frag]) == []
    assert annotation.apply_hits(ed, [new_frag]) == (1, 0, 0) and ed.doc.features()[-1].label == "CmR (fragment)"
    ed.undo()
    # several hits over one file feature (the library's and pLannotate's "bla" on the very bases of "unkgene", and a looser pLannotate one): only the
    # best is ticked (exact bases first, then the larger overlap, then the library); ticking all of them applies the best and counts the others
    rows = [{"name": "bla", "kind": "CDS", "start": at["bla"], "end": at["bla"] + 90, "strand": 1, "identity": 1.0, "match": 1.0, "database": "snapgene", "fragment": False, "note": ""},
            {"name": "bla2", "kind": "CDS", "start": at["bla"] + 5, "end": at["bla"] + 90, "strand": 1, "identity": 1.0, "match": 1.0, "database": "snapgene", "fragment": False, "note": ""}]
    exact_theirs, loose_theirs = annotation.plannotate_hits(ed, rows)
    library = hits["bla"]
    assert [h.exact_bases for h in (library, exact_theirs, loose_theirs)] == [True, True, False]
    assert annotation.default_choice([exact_theirs, library]) == [library] and annotation.default_choice([library, exact_theirs]) == [library]
    assert annotation.default_choice([loose_theirs, exact_theirs]) == [exact_theirs]
    assert annotation.one_per_feature([loose_theirs, exact_theirs, hits["Pnew"]]) == ([exact_theirs, hits["Pnew"]], [loose_theirs])
    keys = lambda h: {k for k, _ in annotation.update_feature(h, ed.length)[2]}   # noqa: E731
    assert {"codon_start", "transl_table"} <= keys(exact_theirs) and "codon_start" not in keys(loose_theirs) and {"transl_table", "ApEinfo_fwdcolor"} <= keys(loose_theirs), \
        "a looser hit starts elsewhere: the file's reading frame no longer fits it, the genetic code and the colours do"
    assert annotation.apply_hits(ed, [loose_theirs, exact_theirs]) == (0, 0, 1)
    assert sorted(f.label for f in ed.doc.features() if f.kind == "CDS") == ["AmpR", "bla"]   # (AmpR: the other CDS of the file, untouched)
    # two records of a multi-record file: feature 0 of each is a different feature, so both exact updates stay ticked (the record a hit is on tells them apart)
    other = copy.copy(library)
    library.record, other.record = None, "chrB"
    assert annotation.default_choice([library, other]) == [library, other] and annotation.one_per_feature([library, other]) == ([library, other], [])
