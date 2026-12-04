"""The DNAtelier Project file (.dnatelier).

A project is the one file that holds more than a sequence: the tracks the user loaded, how the Alignment view was laid
out, which display switches were on, the DNA lock and the primers imported into the file. It is what somebody reopens
weeks later, or sends to a colleague, so anything it fails to carry is work quietly lost. It is a zip, written through a
temporary file so a crash mid-save cannot leave a half-written project where the old one was.
"""

import json
import zipfile
from pathlib import Path
from types import SimpleNamespace
import pytest

ROOT = Path(__file__).resolve().parents[2]

from dnatelier_core import Document
import exports
import track_layout
from editor import Editor, reverse_complement

DEMO = ROOT / "demo" / "demo_vector.gb"


def test_01_15_a_project_file_carries_everything_back(tmp_path):
    """A .dnatelier round-trips the sequence, every feature, the tracks (found again beside the project when the folder has
    moved), the Alignment view's layout with only the styles changed from the defaults, the display settings, the DNA
    lock and the primers imported into the file. A file that is not a project is refused with a message."""
    ed = Editor(Document(str(DEMO)), DEMO)
    # --- the project file
    track = tmp_path / "extra.gff3"
    track.write_text(f"{ed.doc.name}\tx\tgene\t10\t50\t.\t+\t.\tName=g1\n")
    ed.add_track(SimpleNamespace(name=track.name, kind="track", path=str(track), seqid=ed.doc.name, types=["gene"], fields=[]), "Hub")   # as load_track does
    ed.track_layout.style(track.name).mode = "dense"
    ed.track_layout.style("GC %").shown = True   # (hidden unless chosen)
    ed.track_layout.style("Bases").frozen = False   # (frozen unless chosen)
    ed.add_track(SimpleNamespace(name="s.bw", kind="signal", path=str(tmp_path / "s.bw"), seqid=ed.doc.name))
    ed.set_display(enzymes=True, hidden_kinds={"misc_feature"})
    ed.dna_locked = True
    site = ed.doc.sequence()[100:120]
    assert ed.doc.sequence().upper().count(site.upper()) == 1 and reverse_complement(site).upper() not in ed.doc.sequence().upper()
    assert ed.import_primers([("pX", site)]) == 1     # a primer of this file: written as a primer_bind feature
    project = tmp_path / "work.dnatelier"
    assert exports.PROJECT_EXT == ".dnatelier" and all(exports.is_project(n) for n in ("a.dnatelier", "B.DNATELIER", "old.oDNA", "old.odp"))   # (the last two: older versions)
    assert not exports.is_project("a.gb")
    exports.save_project(ed, project)
    with zipfile.ZipFile(project) as z:
        assert set(z.namelist()) == {"sequence.gb", "project.json"}
        meta = json.loads(z.read("project.json"))
    assert meta["version"] == exports.PROJECT_VERSION and meta["dna_locked"]
    assert meta["tracks"][0]["relative"] == "extra.gff3" and meta["tracks"][0]["path"] == str(track)
    assert meta["tracks"][0]["types"] == ["gene"] and set(meta["primer_sites"]) == {"rule", "primers"}   # what was imported, sites hidden by hand
    assert meta["display"]["enzymes"] and meta["display"]["hidden_kinds"] == ["misc_feature"]
    # the Alignment view's layout: the track in its group, only the styles changed from the defaults
    assert meta["signals"] == [{"path": str(tmp_path / "s.bw"), "relative": "s.bw", "seqid": ed.doc.name, "name": "s.bw"}]
    assert meta["track_layout"] == {"nodes": [{"group": "Sequence", "keys": list(track_layout.BUILTIN), "collapsed": False},
                                              {"group": "Hub", "keys": ["extra.gff3"], "collapsed": False}, "s.bw"],
                                    "styles": {"extra.gff3": {"mode": "dense"}, "GC %": {"shown": True}, "Bases": {"frozen": False}}}
    assert not list(tmp_path.glob("*.saving")), "written through a temporary file"
    doc, back = exports.open_project(project)
    assert doc.sequence() == ed.doc.sequence() and back == meta
    # every feature comes back whole (kind, location, qualifiers), plus the file's primer at the site its bases say
    want = [(f.kind, f.location, list(f.qualifiers)) for f in ed.doc.features()]
    want.append(("primer_bind", "101..120", [("label", "pX"), ("note", f"sequence: {site}")]))
    assert sorted((f.kind, f.location, list(f.qualifiers)) for f in doc.features()) == sorted(want)
    moved = tmp_path / "moved"
    moved.mkdir()
    (moved / "extra.gff3").write_text(track.read_text())
    entry = dict(meta["tracks"][0], path=str(tmp_path / "gone.gff3"))
    assert exports.project_file(entry, moved / "work.dnatelier") == str(moved / "extra.gff3"), "found beside the moved project"
    # opened again as the window and the command line both open it (exports.apply_project): the GFF track back in its group with
    # its look and the project's types, the signal whose file is gone listed as missing; a track with no feature of the types
    # the project chose is left out, and said
    again = Editor(doc, project)
    missing, said, adopted = exports.apply_project(again, back, project, adopt=False)
    assert missing == [str(tmp_path / "s.bw")] and adopted == [] and said == []
    (loaded,) = again.loaded()
    assert (loaded.name, loaded.types, again.track_layout.style("extra.gff3").mode) == ("extra.gff3", ["gene"], "dense")
    assert again.track_layout.to_json()["nodes"][1] == {"group": "Hub", "keys": ["extra.gff3"], "collapsed": False}
    other = Editor(exports.open_project(project)[0], project)
    missing, said, _ = exports.apply_project(other, dict(back, tracks=[dict(back["tracks"][0], types=["CDS"])], signals=[]), project, adopt=False)
    assert (missing, other.loaded(), said) == ([], [], [f"extra.gff3: no feature of the chosen types on {ed.doc.name}: not loaded."])
    bad = tmp_path / "bad.dnatelier"
    bad.write_bytes(b"not a zip")
    with pytest.raises(OSError, match="not a DNAtelier Project"):
        exports.open_project(bad)
