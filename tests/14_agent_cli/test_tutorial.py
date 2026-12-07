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
FIRST, LAST = 4809, 4836   # the araBAD promoter Detect Features finds, 1-based inclusive: the stretch the clone lacks
SILENT = 4132               # the base of araC that is G in the clone and A in the design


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
        assert (tmp_path / name).read_bytes() == (DEMO / name).read_bytes().replace(b"\r\n", b"\n"), name   # (a Windows checkout turns line ends into CRLF)
    # (the BAM is compared by its content: another zlib compresses the same bytes to other blocks, and the .bai follows those blocks)
    assert gzip.decompress((tmp_path / names[2]).read_bytes()) == gzip.decompress((DEMO / names[2]).read_bytes())


def test_14_41_the_clone_lacks_the_promoter_and_has_one_silent_change_in_araC(capsys):
    plasmid, clone = Document(str(DEMO / "tutorial_plasmid.gb")), Document(str(DEMO / "tutorial_clone.gb"))
    bases = plasmid.sequence()
    assert clone.sequence() == bases[:SILENT - 1] + "G" + bases[SILENT:FIRST - 1] + bases[LAST:] and bases[SILENT - 1] == "A"
    assert not [f for f in plasmid.features() if f.label == "araBAD promoter"]
    assert plasmid.circular and clone.circular
    protein = lambda path: answer(capsys, "feature", path, "araC")["protein"]
    assert protein(DEMO / "tutorial_clone.gb") == protein(DEMO / "tutorial_plasmid.gb")   # silent: the protein is the same


def test_14_42_the_reads_show_the_deletion_and_the_silent_change_and_nothing_else(capsys):
    got = answer(capsys, "variants", DEMO / "tutorial_plasmid.gb", DEMO / "tutorial_reads.bam")
    shown = [(v["position"], v["kind"], v["level"], v["can_apply"]) for v in got["variants"]]
    assert shown == [(SILENT, "snp", "consensus", True), (FIRST, "del", "consensus", True)]   # the sequencing errors stay below the 20 % bar
    assert got["variants"][0]["alternative"] == "G" and got["variants"][1]["change"] == f"deletion of {LAST - FIRST + 1} bp"


def test_14_43_detect_features_names_the_missing_stretch_a_promoter(capsys):
    hits = answer(capsys, "annotate", DEMO / "tutorial_plasmid.gb", "--no-plannotate")["hits"]
    ara = [h for h in hits if h["name"] == "araBAD promoter"]
    assert len(ara) == 1 and not ara[0]["already_annotated"] and (ara[0]["start"], ara[0]["end"]) == (FIRST, LAST)


def test_14_44_every_command_of_the_tutorial_runs_and_the_repair_gives_the_design_back(capsys, tmp_path, monkeypatch):
    """The command blocks and tables of chapter 0 of the guide are run as written, in a folder that holds `demo/`: a renamed command or a
    changed file breaks this test, not the reader. The Gibson repair must be the design again, with the clone's silent change (the same circle, another base 1)."""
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
    assert len(lines) >= 6
    import shlex
    for line in lines:
        assert line.startswith("DNAtelier-cli "), line
        code = main(shlex.split(line)[1:])
        assert code in (0, None), line
        capsys.readouterr()
    design = Document(str(DEMO / "tutorial_plasmid.gb")).sequence().upper()
    clone_as_sequenced = design[:SILENT - 1] + "G" + design[SILENT:]   # (the backbone is the clone, so it keeps its silent change)
    repaired = Document("repaired/repaired.gb").sequence().upper()
    assert len(repaired) == len(design) and repaired in clone_as_sequenced + clone_as_sequenced   # (the same circle read from another base)
    assert len(list(Path("ala_scan").glob("araC_*.gb"))) == 10   # one edited plasmid per row of the ten-row table
