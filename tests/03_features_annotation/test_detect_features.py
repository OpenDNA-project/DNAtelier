"""Detect Features' own rules (app/annotation.py, app/plannotate_run.py), shared by the window and the `annotate` command: which hits
of DNAtelier and pLannotate are one thing, where a pLannotate row lies, and when a part is already annotated (also through the origin)."""

from types import SimpleNamespace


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
