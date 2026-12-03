"""A feature between two bases (an insertion site, `340^341`): one rule in every format.

Such a site covers no base. It is held as one boundary `k` (0 to the length): the gap after base `k`, the zero-width span (k, k). Every
format has to say the same thing about it, and the places that read it back have to give the same boundary again:

- GenBank / EMBL: `k^k+1` (`n^1` at the origin of a circle), `complement(...)` for the other strand;
- GFF3: start = end = k, the site being to the right of that base (GFF3's own rule for a zero-length feature), the strand column the site's,
  and `interbase=1` so that a reader can tell it from a one-base feature (which is also start = end);
- BED: start = end = k (0-based, so the same number); a zero-length interval;
- NCBI feature table: has no way I could confirm to write one, so the sites are left out and counted (`exports.tbl_omitted`);
- the command line: start = end = k with `between_bases`.
"""

import json
import os
import random
import tempfile

os.environ.setdefault("DNATELIER_DATA_DIR", tempfile.mkdtemp(prefix="dnatelier_test_"))

import dnatelier_core as core
from dnatelier_core import Document
import cli
import exports
import track_features
from editor import Editor

SEQ = "".join(random.Random(46).choice("ACGT") for _ in range(400))
SITES = {"site": "340^341", "site_minus": "complement(340^341)", "origin_site": "400^1", "one_base": "341..341"}


def circle_with_sites():
    doc = Document.new_sequence("sites", SEQ, True)
    doc.add_features([("misc_feature", loc, [("label", name)]) for name, loc in SITES.items()])
    return doc


def table(text, name_column):
    """{name: columns} of the data lines of a GFF3 or BED text."""
    rows = [line.split("\t") for line in text.splitlines() if line and not line.startswith("#")]
    return {(dict(kv.split("=", 1) for kv in r[8].split(";"))["Name"] if name_column == 8 else r[name_column]): r for r in rows}


def test_01_46_a_site_between_two_bases_is_one_boundary_in_every_format(tmp_path, capsys):
    """A site between two bases is written, read back and edited as one boundary: GenBank `340^341`, GFF3 start = end = 340 with
    `interbase=1`, BED 340 340, no entry in the feature table (counted), start = end in the command line; its strand is kept; a track of
    such sites gives the same boundary back (a GFF3 line without `interbase` is one base); and an edit never leaves a bad `340^344`."""
    doc = circle_with_sites()
    ed = Editor(doc, tmp_path / "x.gb")
    # --- the strand is read from `complement(...)`, and the boundary is the same
    got = {f.label: (f.spans, f.strand) for f in doc.features()}
    assert got["site"] == ([(340, 340)], 1) and got["site_minus"] == ([(340, 340)], -1)
    assert got["origin_site"] == ([(0, 0)], 1) and got["one_base"] == ([(340, 341)], 1)
    # --- GFF3: start = end = k to the right of base k (n at the origin of a circle, never 0), the strand, interbase=1 on the sites only
    gff = table(exports.gff3_text(ed), 8)
    assert [(r[3], r[4], r[6]) for r in (gff[n] for n in ("site", "site_minus", "origin_site", "one_base"))] == \
        [("340", "340", "+"), ("340", "340", "-"), ("400", "400", "+"), ("341", "341", "+")]
    assert all("interbase=1" in gff[n][8].split(";") for n in ("site", "site_minus", "origin_site"))
    assert "interbase=1" not in gff["one_base"][8]
    # --- BED: a zero-length interval at the same number, the strand
    bed = table(exports.bed_text(ed), 3)
    assert [(r[1], r[2], r[5]) for r in (bed[n] for n in ("site", "site_minus", "origin_site", "one_base"))] == \
        [("340", "340", "+"), ("340", "340", "-"), ("0", "0", "+"), ("340", "341", "+")]
    # --- the feature table has no form for a site: left out, and counted so the export can say so
    tbl = exports.tbl_text(ed)
    assert tbl.count("misc_feature") == 1 and "341\t341\tmisc_feature" in tbl, "only the one-base feature is listed"
    assert exports.tbl_omitted(ed) == ["site", "site_minus", "origin_site"]
    assert exports.left_out(ed, exports.tbl_text) == ["3 site(s) between two bases, which the feature table has no form for: site, site_minus, origin_site"]
    assert exports.left_out(ed, exports.gff3_text) == exports.left_out(ed, exports.bed_text) == [], "GFF3 and BED hold every feature of this file"
    # --- GenBank: the text and the strand come back
    out = tmp_path / "s.gb"
    doc.save_genbank(out)
    back = Document(out)
    assert {f.label: f.location for f in back.features()} == {**SITES, "one_base": "341"}   # (one base is written as its number)
    assert {f.label: f.strand for f in back.features()}["site_minus"] == -1
    # --- the command line: start = end = the boundary, length 0, `between_bases`
    for name, (start, end, strand, between) in {"site": (340, 340, 1, True), "site_minus": (340, 340, -1, True), "origin_site": (400, 400, 1, True),
                                               "one_base": (341, 341, 1, False)}.items():
        assert cli.main(["feature", str(out), name]) == 0
        row = json.loads(capsys.readouterr().out)
        assert (row["start"], row["end"], row["strand"], row.get("between_bases", False)) == (start, end, strand, between), name
        assert row["length"] == (0 if between else 1) and "crosses_origin" not in row, name
    # --- a track: the GFF3 and BED we wrote give the same boundaries, and Copy to Features turns them into the same sites
    (tmp_path / "sites.gff3").write_text(exports.gff3_text(ed), encoding="utf-8")
    (tmp_path / "sites.bed").write_text(exports.bed_text(ed), encoding="utf-8")
    for fname in ("sites.gff3", "sites.bed"):
        track = core.Track(str(tmp_path / fname))
        track.keep([k for k, _, whole in track.types() if not whole], "sites")   # (the types the track window ticks)
        items = {i[3]: i for i in track.query("sites", 0, 1000, 100)[0]}
        # (a site at the very start of a window is not in it, whatever the track: the BED origin site 0 0 is not found by a window from 0)
        want = {"site": (340, 340, 1), "site_minus": (340, 340, -1), "one_base": (340, 341, 1)}
        if fname.endswith("gff3"):
            want["origin_site"] = (400, 400, 1)
        assert {n: items[n][:3] for n in want} == want, fname
        locations = {n: track_features.item_feature(items[n], "t", "misc_feature", "label", 400)[1] for n in want}
        assert locations == {"site": "340^341", "site_minus": "complement(340^341)", "one_base": "341..341",
                             **({"origin_site": "400^1"} if "origin_site" in want else {})}, fname
    # a site at the origin is `400^1` from either number (BED 0 0, GFF3 400 400), on the other strand too
    for at in (0, 400):
        assert track_features.item_feature((at, at, 1, "o", "bed", None, None, None), "t", "misc_feature", "label", 400)[1] == "400^1"
        assert track_features.item_feature((at, at, -1, "o", "bed", None, None, None), "t", "misc_feature", "label", 400)[1] == "complement(400^1)"
    # a GFF3 line with start = end and no interbase is ONE base, a bed line of 0 length is a site
    (tmp_path / "plain.gff3").write_text("##gff-version 3\nsites\ts\tmisc_feature\t341\t341\t.\t+\t.\tName=plain\n", encoding="utf-8")
    plain = core.Track(str(tmp_path / "plain.gff3"))
    plain.keep([k for k, _, whole in plain.types() if not whole], "sites")
    assert plain.query("sites", 0, 1000, 100)[0][0][:3] == (340, 341, 1)
    # --- the location a site is given when it is added from a cursor or a track (New Feature, Add as Feature, Copy to Features)
    from editor import site_location
    assert [site_location(k, k, 1, 400) for k in (0, 200, 400)] == ["400^1", "200^201", "400^1"], "on a circle the ends are the origin"
    assert [site_location(k, k, 1, 400, circular=False) for k in (0, 200, 400)] == ["0^1", "200^201", "400^401"], "on a line, before and after the ends"
    assert site_location(200, 200, -1, 400) == "complement(200^201)"
    assert track_features.item_feature((0, 0, 1, "o", "bed", None, None, None), "t", "misc_feature", "label", 400, False)[1] == "0^1"
    # a site already in the sequence is not added again from a track, whichever number the track writes it with (0 or 400 for the origin)
    have = track_features.feature_keys(doc.features())
    for item in ((340, 340, 1, "x", "bed", None, None, None), (400, 400, 1, "x", "bed", None, None, None), (0, 0, 1, "x", "bed", None, None, None)):
        assert track_features.to_features([item], "t", "misc_feature", "label", have, 400) == ([], 1), item
    assert track_features.to_features([(340, 340, -1, "x", "bed", None, None, None)], "t", "misc_feature", "label", set(), 400)[1] == 0
    # --- edits keep the two numbers of the text neighbours, in the file and for another program
    from Bio import SeqIO
    for label, edit, text in [("insert at the site", lambda d: d.insert(340, "GGG"), "340^341"),
                              ("insert before it", lambda d: d.insert(339, "GGG"), "343^344"),
                              ("delete the base before", lambda d: d.delete(339, 340), "339^340"),
                              ("delete the base after", lambda d: d.delete(340, 341), "340^341"),
                              ("delete around it", lambda d: d.delete(339, 342), "339^340")]:
        d = Document.new_sequence("e", SEQ, True)
        d.add_features([("misc_feature", "340^341", [("label", "site")])])
        edit(d)
        path = tmp_path / "e.gb"
        d.save_genbank(path)
        assert [f.location for f in Document(path).features()] == [text], label
        assert SeqIO.read(str(path), "genbank").features[0].location is not None, f"{label}: another program reads the location"
