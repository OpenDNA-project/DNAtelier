"""The Tutorial files (demo/tutorial_*) and what the tutorial says about them: through the command line, as an agent or a reader runs it."""
import gzip
import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
from dnatelier_core import Document  # noqa: E402
import make_tutorial_files  # noqa: E402

DEMO = ROOT / "demo"
FIRST, LAST = 4560, 4844   # the araBAD promoter of pBAD30_eilR, 1-based inclusive: the stretch the clone lacks


@pytest.fixture(autouse=True)
def no_wsl(monkeypatch):
    """No call reaches a real pLannotate: the answer would depend on the machine."""
    import plannotate_tool

    def gone(*args, **kwargs):
        raise plannotate_tool.PlannotateError(plannotate_tool.WSL_HELP)
    monkeypatch.setattr(plannotate_tool, "_run", gone)
    plannotate_tool.forget()
    yield
    plannotate_tool.forget()


def answer(capsys, *argv):
    from cli import main
    capsys.readouterr()
    assert main([str(a) for a in argv]) in (0, None)
    return json.loads(capsys.readouterr().out)


def test_14_40_tutorial_files_are_rebuilt_exactly(tmp_path):
    make_tutorial_files.main(tmp_path)
    names = sorted(p.name for p in tmp_path.iterdir())
    assert names == ["tutorial_clone.gb", "tutorial_plasmid.gb", "tutorial_reads.bam", "tutorial_reads.bam.bai"]
    for name in names[:2]:   # the committed files are what the script writes: nobody edited one by hand
        assert (tmp_path / name).read_bytes() == (DEMO / name).read_bytes().replace(b"
", b"
"), name   # (a Windows checkout turns line ends into CRLF)
    # (the BAM is compared by its content: another zlib compresses the same bytes to other blocks, and the .bai follows those blocks)
    assert gzip.decompress((tmp_path / names[2]).read_bytes()) == gzip.decompress((DEMO / names[2]).read_bytes())


def test_14_41_the_clone_is_the_plasmid_without_the_promoter_and_its_annotation():
    plasmid, clone = Document(str(DEMO / "tutorial_plasmid.gb")), Document(str(DEMO / "tutorial_clone.gb"))
    bases = plasmid.sequence()
    assert clone.sequence() == bases[:FIRST - 1] + bases[LAST:]
    assert not [f for f in plasmid.features() if f.label == "araBAD promoter"]
    assert plasmid.circular and clone.circular


def test_14_42_the_reads_show_the_deleted_stretch_where_nothing_is_annotated(capsys):
    got = answer(capsys, "variants", DEMO / "tutorial_plasmid.gb", DEMO / "tutorial_reads.bam")
    gaps = [v for v in got["variants"] if v["kind"] == "gap"]
    assert len(gaps) == 1 and gaps[0]["position"] == FIRST and gaps[0]["reads"] == 0
    clips = {v["position"] for v in got["variants"] if v["kind"] == "clip" and v["level"] == "consensus"}
    assert {FIRST, LAST + 1} <= clips   # the reads break at the first base of the gap and just after its last


def test_14_43_detect_features_names_the_missing_stretch_a_promoter(capsys):
    hits = answer(capsys, "annotate", DEMO / "tutorial_plasmid.gb", "--no-plannotate")["hits"]
    ara = [h for h in hits if h["name"] == "araBAD promoter"]
    assert len(ara) == 1 and not ara[0]["already_annotated"] and FIRST <= ara[0]["start"] <= ara[0]["end"] <= LAST


def test_14_44_every_command_of_the_tutorial_runs_and_the_repair_gives_the_design_back(capsys, tmp_path, monkeypatch):
    """The command blocks and tables of chapter 0 of the guide are run as written, in a folder that holds `demo/`: a renamed command or a
    changed file breaks this test, not the reader. The Gibson repair must be the designed plasmid again (the same circle, another base 1)."""
    import re
    import shutil
    from cli import main
    text = (ROOT / "docs" / "guide" / "DNAtelier-guide.md").read_text(encoding="utf-8").replace("\r\n", "\n")
    chapter = text[text.index('<a id="chapter-0"></a>'):text.index('<a id="part-1"></a>')]
    shutil.copytree(DEMO, tmp_path / "demo")
    monkeypatch.chdir(tmp_path)
    for name, body in re.findall(r"Save as `([^`]+)`:\n\n```csv\n(.*?)```", chapter, re.S):
        Path(name).write_text(body, encoding="utf-8")
    lines = [l for block in re.findall(r"```console\n(.*?)```", chapter, re.S) for l in block.splitlines()]
    assert len(lines) >= 8
    import shlex
    for line in lines:
        assert line.startswith("DNAtelier-cli "), line
        code = main(shlex.split(line)[1:])
        assert code in (0, None), line
        capsys.readouterr()
    plasmid = Document(str(DEMO / "tutorial_plasmid.gb")).sequence().upper()
    repaired = Document("repaired/repaired.gb").sequence().upper()
    assert len(repaired) == len(plasmid) and repaired in plasmid + plasmid   # (the same circle read from another base)
    assert len(list(Path("ala_scan").glob("araC_*.gb"))) == 10   # one edited plasmid per row of the ten-row table
