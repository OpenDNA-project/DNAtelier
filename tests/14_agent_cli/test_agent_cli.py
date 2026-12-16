"""The command line for agents (app/cli.py and the recipes in app/agent/): what an agent reads from a plasmid must be what the
GenBank file says, a mistake must be one `ERROR:` line, and the example in every recipe must still run."""

import csv
import io
import json
import os
import re
import shlex
import tempfile
from types import SimpleNamespace
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
ROOT = Path(__file__).resolve().parents[2]

import pytest
import add_record
import assembly
import cas9
import cli
import cli_tools
import editor
import enzymes
import kld
import local_align
import msa
import mutation
import primer_design
import recombineering
import repeats
import search
import synthesis_salis
import tools
from cut_sites import NUCLEASES
from dnatelier_core import Document
from made_sequences import CDS, dna, plasmid
from user_error import UserError

DEMO = str(ROOT / "demo" / "pBAD30_eilR.gb")


def run(capsys, *argv):
    code = cli.main([str(a) for a in argv])
    out = capsys.readouterr()
    return code, out.out, out.err

# ---- the KLD batch ------------------------------------------------------------------------------------------------------------


# ---- the analysis commands (sites, guides, repeats, search): read-only, one JSON answer -------------------------------------------
def planted(tmp_path, *plants, n=400, circular=True):
    """A random n bp sequence with each (0-based position, bases) written over it, saved as a GenBank file: (path, sequence)."""
    seq = list(dna(n, 5))
    for at, bases in plants:
        seq[at:at + len(bases)] = bases
    seq = "".join(seq)
    gb = tmp_path / "p.gb"
    Document.new_sequence("p", seq, circular).write_genbank(str(gb), None)
    return gb, seq


def answer(capsys, *argv):
    code, text, err = run(capsys, *argv)
    assert code == 0, err
    return json.loads(text)


def refused(capsys, words, *argv):
    """The command stops with one `ERROR:` line holding `words` and nothing on stdout (the line is returned)."""
    code, out, err = run(capsys, *argv)
    assert code == 1 and out == "" and err.startswith("ERROR: ") and words in err and err.count("\n") == 1, (words, err)
    return err

READS = ROOT / "app" / "agent" / "examples" / "pBAD30_eilR_clone_reads.bam"


@pytest.fixture(autouse=True)
def no_wsl(monkeypatch):
    """No test in this file reaches the real WSL or a real pLannotate (the answer would depend on the machine): every call into WSL fails
    as if it were not installed. A test of the merge puts canned rows in place of the search itself."""
    import plannotate_tool
    import wsl

    def gone(*args, **kwargs):
        raise plannotate_tool.PlannotateError(wsl.HELP)
    monkeypatch.setattr(plannotate_tool, "_run", gone)
    monkeypatch.setattr(wsl, "problem", lambda: "no_wsl")
    plannotate_tool.forget()
    yield
    plannotate_tool.forget()

HUB = ROOT / "demo" / "hub" / "pBAD30_eilR"   # plus.bw: 10 over [0, 2000), 30 to 4000, 20 to 5,936; minus.bw; sites.bb: 3 items
PLASMID = ROOT / "demo" / "pBAD30_eilR.gb"


def fake_ncbi(monkeypatch, tmp_path):
    """Replace the one network call of ncbi.py with a canned NCBI: a search finds pUC19-like record L09137.2 (60 bp); the requests made are listed."""
    import ncbi
    gb = tmp_path / "r.gb"
    Document.new_sequence("L09137", dna(60, 3), True).write_genbank(str(gb), None)
    asked = []

    def fetch(url, timeout=60):
        asked.append(url)
        if "esearch" in url:
            return json.dumps({"esearchresult": {"idlist": ["111"]}})
        if "esummary" in url:
            return json.dumps({"result": {"111": {"accessionversion": "L09137.2", "title": "Cloning vector pUC19", "slen": 60, "organism": "synthetic construct",
                                                 "updatedate": "2026/01/01", "topology": "circular", "sourcedb": "genbank"}}})
        return gb.read_text(encoding="utf-8")
    monkeypatch.setattr(ncbi, "fetch", fetch)
    monkeypatch.setattr(ncbi.time, "sleep", lambda s: None)
    monkeypatch.setattr(ncbi, "path_of", lambda record: Path(tempfile.mkdtemp(dir=tmp_path)) / "cache.gb")   # (never a file left by an earlier test)
    return asked


def test_14_01_agent_reads_the_plasmid(capsys, tmp_path):
    doc = Document(DEMO)
    code, out, _ = run(capsys, "inspect", DEMO)
    info = json.loads(out)
    assert code == 0 and (info["length"], info["circular"]) == (doc.length, doc.circular)
    assert len(info["features"]) == len(doc.features())
    # a reverse-strand CDS (araC, 3655..4533) is read from its own start codon: the reverse complement of the file's bases
    code, out, _ = run(capsys, "feature", DEMO, "araC")
    f = json.loads(out)
    assert (f["start"], f["end"], f["strand"]) == (3655, 4533, -1)
    assert f["sequence"] == mutation.reverse_complement(doc.sequence(3654, 4533)) and f["sequence"].startswith("ATG")
    import exports
    from mutation import find_feature
    want = exports.protein_of(doc, find_feature(doc, "araC"))   # what the window's Copy Translation gives: no final stop
    assert f["protein"]["sequence"] == want and f["protein"]["length"] == (4533 - 3655 + 1) // 3 - 1
    assert "warning" not in f["protein"]
    # a GTG start codon is read as Met, as the window's translation reads it (it once gave V here)
    gtg = Document.new_sequence("gtg", "GTGAAATTTTAA" + "C" * 30, False)
    gtg.set_feature(None, "CDS", "1..12", [("label", "gtgCDS"), ("transl_table", "11")])   # (GTG starts in the bacterial code)
    gtg.save_genbank(str(tmp_path / "gtg.gb"))
    code, out, _ = run(capsys, "feature", tmp_path / "gtg.gb", "gtgCDS")
    assert json.loads(out)["protein"]["sequence"] == "MKF"
    # a /transl_except DNAtelier cannot reproduce: translated plainly, as Copy Translation does, with a warning (it once gave only a note)
    odd = Document.new_sequence("odd", "ATGTGATAA" + "C" * 30, False)
    odd.set_feature(None, "CDS", "1..9", [("label", "oddCDS"), ("transl_except", "(pos:4..5,aa:TERM)")])
    odd.save_genbank(str(tmp_path / "odd.gb"))
    got = answer(capsys, "feature", tmp_path / "odd.gb", "oddCDS")["protein"]
    assert got["sequence"] == exports.protein_of(odd, find_feature(odd, "oddCDS")) and "not reproducible" in got["warning"]
    assert [x["protein"] for x in answer(capsys, "inspect", tmp_path / "odd.gb")["features"] if x["kind"] == "CDS"] == [got]
    # a highlighted region of the Alignment view is saved in the file but is not an annotation, here as in the window: `inspect`
    # does not list it, and one named like a gene does not make that name mean two features
    from editor import Editor
    marked = Document(DEMO)
    marked.add_features([("highlight", "3700..3800", [("label", "araC")])])
    marked.write_genbank(str(tmp_path / "marked.gb"), None)
    listed = answer(capsys, "inspect", tmp_path / "marked.gb")["features"]
    assert len(listed) == len(doc.features()) and "highlight" not in {x["kind"] for x in listed}
    assert answer(capsys, "feature", tmp_path / "marked.gb", "araC")["start"] == 3655
    assert "No feature called" in run(capsys, "feature", tmp_path / "marked.gb", f"#{len(doc.features())}")[2]
    assert [x.kind for x in cli_tools.doc_editor(Document(str(tmp_path / "marked.gb"))).features] == [x.kind for x in Editor(doc, DEMO).features]
    # region is 1-based inclusive, like the file
    code, out, _ = run(capsys, "region", DEMO, 1, 12)
    assert json.loads(out)["sequence"] == doc.sequence(0, 12)
    # through the origin: the bases Copy gives for that selection in the window (an end past the length)
    ed, n = Editor(doc, DEMO), doc.length
    ed.select(n - 5, n + 7)
    through = answer(capsys, "region", DEMO, n - 4, 7)
    assert through == {"start": n - 4, "end": 7, "length": 12, "crosses_origin": True, "sequence": ed.copy()}
    assert ed.copy() == doc.sequence(n - 5, n) + doc.sequence(0, 7)


def test_14_02_agent_mistakes_are_one_error_line(capsys, tmp_path, monkeypatch):
    """A mistake the sender can fix is one ERROR line and exit 1; a bug of ours is a traceback, whole and unprefixed, because
    every command used to turn any ValueError into an ERROR line, so a coding mistake read as the sender's and was chased in the
    input forever."""
    (tmp_path / "taken").write_text("")   # a file where the command would need a folder: it cannot write there
    for argv, words in [(("inspect", "nofile.gb"), "File not found"), (("feature", DEMO, "nope"), "No feature called"),
                        (("region", DEMO, 0, 12), "Positions must satisfy"), (("region", DEMO, 5, 99999), "Positions must satisfy"),
                        (("skills", "show", "nope"), "No recipe called"),
                        (("export", DEMO, "fasta", tmp_path / "taken" / "o.fasta"), "taken")]:
        code, out, err = run(capsys, *argv)
        assert code == 1 and out == "" and err.startswith("ERROR: ") and words in err and err.count("\n") == 1

    # --- a bug of ours is never dressed as the sender's mistake ---
    import enzymes
    import kld
    from user_error import UserError
    assert issubclass(UserError, ValueError), "the panels catch ValueError around the same functions"

    monkeypatch.setattr(enzymes, "find_cuts", lambda *a, **k: (_ for _ in ()).throw(ValueError("a bug of ours")))
    with pytest.raises(ValueError, match="a bug of ours"):      # a whole command: the traceback reaches the window's reporter
        run(capsys, "sites", DEMO)

    doc, _ = plasmid()                                          # one row of a batch: not that row's error either
    gb, table = tmp_path / "t.gb", tmp_path / "m.csv"
    doc.write_genbank(str(gb), None)
    table.write_text("id,mutation\none,gx:p.Ala2Ser\n", encoding="utf-8")
    assert json.loads(run(capsys, "kld", "run", gb, table, "--out", tmp_path / "ok")[1])["rows"][0]["status"] == "ok"
    monkeypatch.setattr(kld, "design_selected", lambda *a, **k: (_ for _ in ()).throw(ValueError("a bug of ours")))
    row = json.loads(run(capsys, "kld", "run", gb, table, "--out", tmp_path / "boom")[1])["rows"][0]
    assert "a bug in DNAtelier" in row["error"] and "a bug of ours" in row["error"], "said to be a bug, not the row's mistake"
    assert "Traceback" in row["detail"], "with the traceback to report; it used to be the row's error, bare"
    monkeypatch.setattr(kld, "design_selected", lambda *a, **k: (_ for _ in ()).throw(UserError("too short")))
    assert json.loads(run(capsys, "kld", "run", gb, table, "--out", tmp_path / "said")[1])["rows"][0]["error"] == "too short"


def test_14_03_every_recipe_example_still_runs(capsys, tmp_path, monkeypatch):
    """The `## Example` block of each recipe is a list of commands, one per line: all of them must succeed (a recipe that drifted from
    the tool is caught here)."""
    monkeypatch.chdir(tmp_path)   # (an example that writes a file writes it here)
    fake_ncbi(monkeypatch, tmp_path)        # (and none of them reaches the network)
    Services(monkeypatch)                   # (nor `match` and `structure`: UniProt, the PDB, AlphaFold DB and the ESM Atlas answer from here)
    code, out, _ = run(capsys, "skills", "list")
    names = [line.split(":")[0] for line in out.splitlines()]
    assert code == 0 and {"index", "inspect", "kld", "pcr", "recombineering", "sites", "guides", "repeats", "search", "align", "msa", "codon", "export", "order", "variants", "checkup", "annotate", "gibson", "ncbi", "synthesis", "match", "structure", "domains"} <= set(names)
    for name in names:
        if name == "synthesis" and not synthesis_salis.have_vienna():
            continue   # (needs ViennaRNA, which is optional)
        code, text, _ = run(capsys, "skills", "show", name)
        assert code == 0
        ran = 0
        for block in re.findall(r"## Example.*?```\n(.*?)```", text, re.S):
            for line in block.splitlines():
                ran += 1
                code, _, err = run(capsys, *shlex.split(line.replace("demo/", (ROOT / "demo").as_posix() + "/").replace("app/agent/", (ROOT / "app" / "agent").as_posix() + "/")))
                assert code == 0, f"{name}: {line}: {err}"
        assert ran or name == "index", f"{name}: no command in its example"


def test_14_08_a_change_through_the_origin_is_made_and_the_file_keeps_its_origin(tmp_path, capsys):
    doc, seq = plasmid()   # 521 bp: bases 520, 521, 1, 2, 3 are neighbours
    gb = tmp_path / "t.gb"
    doc.write_genbank(str(gb), None)
    table = tmp_path / "m.csv"
    table.write_text("id,mutation\ndel,o.520_3del\nins,o.521_1insATG\nrep,o.520_2delinsGG\ndup,o.520_2dup\nlow,o.3_1del\n", encoding="utf-8")
    code, text, _ = run(capsys, "kld", "run", gb, table, "--out", tmp_path / "out")
    res = json.loads(text)
    assert code == 1 and [r["status"] for r in res["rows"]] == ["ok"] * 4 + ["error"] and "o.520_3del" == res["rows"][0]["hgvs_dna"]
    # hand-computed on the string: the origin stays at base 1 unless the change replaced it (then the first base after the change)
    expected = {"del": seq[3:519], "ins": seq + "ATG", "rep": seq[2:519] + "GG", "dup": seq[:2] + seq[519:] + seq[:2] + seq[2:]}
    for name, want in expected.items():
        assert Document(str(tmp_path / "out" / f"{name}.gb")).sequence(0, None).upper() == want, name


def test_14_04_kld_batch_gives_the_files_and_primers_the_panel_gives(tmp_path, capsys):
    doc, seq = plasmid()
    gb = tmp_path / "t.gb"
    doc.write_genbank(str(gb), None)
    table = tmp_path / "m.csv"
    table.write_text("id,mutation\nsub,gx:p.Ala2Thr\nrev,gy:c.4G>A\ndel,gx:p.Glu3del\nbad,gx:c.4C>A\n", encoding="utf-8")
    out = tmp_path / "out"
    code, text, _ = run(capsys, "kld", "run", gb, table, "--out", out)
    res = json.loads(text)
    assert code == 1 and res["summary"] == {"rows": 3 + 1, "ok": 3, "errors": 1, "with_warnings": 3, "files_written": 3}
    assert [r["status"] for r in res["rows"]] == ["ok", "ok", "ok", "error"] and "not C" in res["rows"][3]["error"]
    assert sorted(p.name for p in out.iterdir()) == ["del.gb", "primers.csv", "report.jsonl", "rev.gb", "settings.json", "sub.gb"]
    for name, edit in (("sub", (103, 104, "A")), ("rev", (417, 418, "T")), ("del", (106, 109, ""))):
        s, e, t = edit
        made = Document(str(out / f"{name}.gb"))
        assert made.sequence(0, None).upper() == seq[:s] + t + seq[e:]                # the edited plasmid, nothing else changed
        assert {f.label for f in made.features() if f.kind == "primer_bind"} == {"KLD-F", "KLD-R"}               # with the two primers placed on it, as the panel saves it
        direct = kld.design_selected(seq, [edit])                                      # the panel's own function gives the same primers
        row = next(r for r in res["rows"] if r["id"] == name)
        assert [p["sequence"] for p in row["primers"]] == [seq_ for _, seq_, _ in direct.rows]
        assert [p["score"] for p in row["primers"]] == [round(direct.scores[n], 1) for n, _, _ in direct.rows]   # the score the panel shows beside each primer
        panel = assembly.snapshot(doc, doc.name)   # the file the panel's "Save as New File" writes: its edited copy, then with_primers
        panel.replace(s, e, t)
        panel = kld.with_primers(panel, direct)
        assert made.sequence(0, None).upper() == panel.sequence(0, None).upper()
        assert sorted(f.location for f in made.features() if f.kind == "primer_bind") == \
               sorted(f.location for f in panel.features() if f.kind == "primer_bind")
    rows = list(csv.DictReader(open(out / "primers.csv", encoding="utf-8")))
    assert [r["id"] for r in rows] == ["sub", "rev", "del"] and rows[0]["forward_primer"] == res["rows"][0]["primers"][0]["sequence"]
    assert res["settings"]["kld"]["tm"] == {"value": 60.0, "source": "default", "min": 45.0, "max": 72.0} and "pcr_conditions" in res["settings"]
    # nothing is overwritten, and a bad table is refused whole
    code, text, err = run(capsys, "kld", "run", gb, table, "--out", out)
    assert code == 1 and text == "" and "already exists" in err
    table.write_text("id,mutation,note\nx,gx:A2T,hello\n", encoding="utf-8")
    assert "exactly id,mutation" in run(capsys, "kld", "check", gb, table)[2]


# ---- PCR primers ---------------------------------------------------------------------------------------------------------------


def test_14_05_pcr_batch_gives_the_pairs_the_panel_gives(tmp_path, capsys, monkeypatch):
    doc, seq = plasmid()
    gb = tmp_path / "t.gb"
    doc.write_genbank(str(gb), None)
    table = tmp_path / "t.csv"
    table.write_text("id,target\na,150..400\nb,200..450\nshort,150..161\nbad,nope\n", encoding="utf-8")
    code, text, _ = run(capsys, "pcr", "check", gb, table)   # check writes nothing
    res = json.loads(text)
    assert code == 1 and not (tmp_path / "t_pcr").exists() and res["summary"]["ok"] == 2 and res["summary"]["errors"] == 2
    assert [r["status"] for r in res["rows"]] == ["ok", "ok", "error", "error"]
    assert "No pair found" in res["rows"][2]["error"] and "No feature called" in res["rows"][3]["error"]   # (12 bp: shorter than a primer)
    for row, (a, b) in zip(res["rows"][:2], ((150, 400), (200, 450))):
        direct = primer_design.design_region(doc, a - 1, b)      # the panel's own call
        assert [(p["fwd"]["sequence"], p["rev"]["sequence"], p["product_size"]) for p in row["pairs"]] == \
               [(d["fwd"]["seq"], d["rev"]["seq"], d["size"]) for d in direct]
        best = row["pairs"][0]   # on the ends of the target: the product is the target
        assert best["product_size"] == b - a + 1 and best["fwd"]["start"] == a and best["rev"]["end"] == b
        levels = {c["level"] for c in best["fwd"]["issues"] + best["rev"]["issues"]}   # the mark is the worst check of either primer
        assert best["mark"] == ("bad" if "bad" in levels else "warn" if "warn" in levels else "ok" if not direct[0]["notes"] else "warn")
        import primer_panel   # the mark the PCR designer puts on the pair, and the sentences it shows under the target
        assert best["mark"] == primer_panel.pair_checks(primer_design.editor_like(doc), direct[0], "wait")[1]
        notes = primer_design.cap_notes(direct)
        assert row.get("warnings", [])[:len(notes)] == notes
        assert best["fwd"]["sequence"] == seq[a - 1:a - 1 + len(best["fwd"]["sequence"])]
    assert res["settings"]["pcr_design"]["tm"] == {"value": 60.0, "source": "default", "min": 45.0, "max": 75.0} and "pcr_conditions" in res["settings"]
    out = tmp_path / "out"
    code, text, _ = run(capsys, "pcr", "run", gb, table, "--out", out, "--tm", 62)
    res = json.loads(text)
    assert code == 1 and res["settings"]["pcr_design"]["tm"] == {"value": 62.0, "source": "override (command line)", "min": 45.0, "max": 75.0}
    assert sorted(p.name for p in out.iterdir()) == ["primers.csv", "report.jsonl", "settings.json"]
    rows = list(csv.DictReader(open(out / "primers.csv", encoding="utf-8")))
    assert len(rows) == sum(len(r.get("pairs", [])) for r in res["rows"]) and {r["id"] for r in rows} == {"a", "b"}
    assert "already exists" in run(capsys, "pcr", "run", gb, table, "--out", out)[2]
    # by default each primer is a summary (the checks that are not fine); the file and --full keep every check
    first = res["rows"][0]["pairs"][0]["fwd"]
    assert "checks" not in first and first["checks_passed"] + len(first["issues"]) == 9 and all(c["level"] != "ok" for c in first["issues"])
    saved = json.loads((out / "report.jsonl").read_text(encoding="utf-8").splitlines()[0])["pairs"][0]["fwd"]
    full = json.loads(run(capsys, "pcr", "check", gb, table, "--tm", 62, "--full")[1])["rows"][0]["pairs"][0]["fwd"]
    assert len(saved["checks"]) == len(full["checks"]) == 9 and "issues" not in full and [c for c in saved["checks"] if c["level"] != "ok"] == first["issues"]
    # every pair bad: the row warns and offers a wider window, and the window itself stays at 0 (the user's choice)
    import primer_panel
    monkeypatch.setattr(primer_panel, "worst", lambda checks: "bad")
    table.write_text("id,target\na,150..400\n", encoding="utf-8")
    row = json.loads(run(capsys, "pcr", "check", gb, table)[1])
    warns = row["rows"][0]["warnings"]
    assert any("--window 0" in w and "offer" in w for w in warns) and row["settings"]["pcr_design"]["window"]["value"] == 0
    assert any("Only the best 5 pairs are listed" in w for w in warns)   # (a cut list is a warning, never silent)
    # on a circle a window wider than half of what is left would make the two sides meet: it is narrowed, and said
    wide = json.loads(run(capsys, "pcr", "check", gb, table, "--window", 150)[1])["rows"][0]["warnings"]
    assert any("narrowed to 135 bases" in w for w in wide)


# ---- recombineering ------------------------------------------------------------------------------------------------------------


def test_14_06_recombineering_batch_gives_the_designs_the_panel_gives(tmp_path, capsys):
    genome, seq = plasmid()
    cas = dna(120, 9)
    genome.write_genbank(str(tmp_path / "g.gb"), None)
    cassette = Document.new_sequence("cas", cas, False)
    cassette.write_genbank(str(tmp_path / "cas.gb"), None)
    table = tmp_path / "r.csv"
    table.write_text("id,region,cassette,orientation\nko,gx,cas.gb,\nflip,150..160,cas.gb,reverse\ndel,gy,none,\nbad,nope,cas.gb,\nori,150..160,cas.gb,up\n", encoding="utf-8")
    out = tmp_path / "out"
    code, text, _ = run(capsys, "recombineering", "run", tmp_path / "g.gb", table, "--out", out)
    res = json.loads(text)
    assert code == 1 and [r["status"] for r in res["rows"]] == ["ok", "ok", "ok", "error", "error"]
    assert "No feature called" in res["rows"][3]["error"] and "forward or reverse" in res["rows"][4]["error"]
    assert sorted(p.name for p in out.iterdir()) == ["del.gb", "flip.gb", "ko.gb", "primers.csv", "report.jsonl", "settings.json"]
    # hand-computed: gx is bases 101..121 (0-based 100..121); the cassette replaces them; 50 bp of the genome either side are the homologies
    ko = res["rows"][0]
    assert Document(str(out / "ko.gb")).sequence(0, None).upper() == seq[:100] + cas + seq[121:]
    direct = recombineering.design(genome, cassette, 100, 121)   # the panel's own function gives the same rows
    assert [(p["name"], p["sequence"]) for p in ko["primers"]] == [(n, s) for n, s, _, _ in direct.rows]
    panel = recombineering.design_primers(genome, cassette, 100, 121)   # what the Assembly panel designs for the same region
    assert [(p["name"], p["sequence"]) for p in ko["primers"]] == [(n, s) for n, s, _, _ in panel.rows]
    assert ko["warnings"] == recombineering.region_warnings(genome, 100, 121)
    assert {x.label for x in Document(str(out / "ko.gb")).features() if x.kind == "primer_bind"} == {"Rec 101-121-F", "Rec 101-121-R"}
    assert Document(str(out / "flip.gb")).sequence(0, None).upper() == seq[:149] + mutation.reverse_complement(cas) + seq[160:]
    assert Document(str(out / "del.gb")).sequence(0, None).upper() == seq[:400] + seq[421:] and res["rows"][2]["primers"] == []   # a deletion has nothing to amplify
    assert len(list(csv.DictReader(open(out / "primers.csv", encoding="utf-8")))) == 3 and "already exists" in run(capsys, "recombineering", "run", tmp_path / "g.gb", table, "--out", out)[2]
    code, text, _ = run(capsys, "recombineering", "run", tmp_path / "g.gb", table, "--out", tmp_path / "o2", "--primers-only", "--homology", 600)
    assert "no room" in json.loads(text)["rows"][0]["error"] and not list((tmp_path / "o2").glob("*.gb"))


def test_14_07_batches_keep_going_past_bad_rows_and_never_collide_on_file_names(tmp_path, capsys, monkeypatch):
    doc, seq = plasmid()
    gb = tmp_path / "t.gb"
    doc.write_genbank(str(gb), None)
    table = tmp_path / "m.csv"
    # cp1252, as Excel saves it: ids that differ only by case, with unsafe characters, a Windows device name, a ragged row, an empty cell,
    # a mutation that changes nothing (base 104 is already G), a failure nobody foresaw
    table.write_bytes("id,mutation\nA,gx:p.Ala2Thr\na,gx:p.Ala2Thr\nbad id!,gx:p.Ala2Thr\nCON,gx:p.Ala2Thr\nragged,gx:p.Ala2Thr,extra\nempty,\n"
                      "noop,o.104G>G\ncaf\xe9,gx:p.Glu3del\nboom,gx:c.7_9dup\n".encode("cp1252"))
    real = mutation.resolve
    monkeypatch.setattr(mutation, "resolve", lambda d, spec, usage=None: (_ for _ in ()).throw(RuntimeError("surprise")) if spec == "gx:c.7_9dup" else real(d, spec, usage))
    out = tmp_path / "out"
    code, text, err = run(capsys, "kld", "run", gb, table, "--out", out)
    res = json.loads(text)
    rows = {r["id"]: r for r in res["rows"]}
    assert code == 1 and [r["status"] for r in res["rows"]] == ["ok", "ok", "ok", "ok", "error", "error", "ok", "ok", "error"]
    files = sorted(p.name for p in out.glob("*.gb"))
    assert files == ["A.gb", "_CON.gb", "a_2.gb", "bad_id_.gb", "caf_.gb", "noop.gb"] and len({f.lower() for f in files}) == len(files)   # every ok row has its own file
    assert all((out / r["file"]).is_file() for r in res["rows"] if r["status"] == "ok") and res["summary"]["files_written"] == 6
    assert "a_2.gb" in rows["a"]["warnings"][-1] and not any("file name" in w for w in rows["A"]["warnings"])   # (only the renamed one is told)
    assert "3 cells but the header has 2" in rows["ragged"]["error"] and "mutation is empty" in rows["empty"]["error"] and "skipped" in rows["empty"]["error"]
    assert rows["boom"]["error"].startswith("Unexpected RuntimeError: surprise") and "Traceback" in rows["boom"]["detail"]
    assert rows["noop"]["effect"] == "no change" and rows["noop"]["primers"] == [] and "no change" in rows["noop"]["warnings"][0] and rows["noop"]["hgvs_dna"] == "o.104="
    assert Document(str(out / "noop.gb")).sequence(0, None).upper() == seq
    assert "ERROR [row ragged]" in err and "ERROR [row boom]" in err and "Traceback" in err    # loud, on stderr too
    assert len(list(csv.DictReader(open(out / "primers.csv", encoding="utf-8")))) == 6
    # a value beyond what the windows accept is used, with a warning that it is the sender's responsibility
    table.write_text("id,mutation\nm,gx:p.Ala2Thr\n", encoding="utf-8")
    code, text, err = run(capsys, "kld", "check", gb, table, "--tm", 80)
    res = json.loads(text)
    assert code == 0 and res["settings"]["kld"]["tm"]["max"] == 72.0 and "responsibility" in res["warnings"][0] and "WARNING: --tm = 80.0" in err
    # the other batch commands keep the same promises: a ragged row or an empty cell is that row's error, and ids differing by case get two files
    ptable = tmp_path / "p.csv"
    ptable.write_text("id,target\nok,150..400\nragged,150..400,x\nempty,\n", encoding="utf-8")
    code, text, err = run(capsys, "pcr", "check", gb, ptable)
    prow = json.loads(text)["rows"]
    assert code == 1 and [r["status"] for r in prow] == ["ok", "error", "error"] and "3 cells but the header has 2" in prow[1]["error"] and "target is empty" in prow[2]["error"]
    assert "ERROR [row ragged]" in err and "ERROR [row empty]" in err
    rtable = tmp_path / "r.csv"
    rtable.write_text("id,region,cassette\nA,gx,none\na,gy,none\nragged,gx,none,extra\nempty,gx,\n", encoding="utf-8")
    code, text, err = run(capsys, "recombineering", "run", gb, rtable, "--out", tmp_path / "rout")
    rrows = json.loads(text)["rows"]
    assert code == 1 and [r["status"] for r in rrows] == ["ok", "ok", "error", "error"] and sorted(p.name for p in (tmp_path / "rout").glob("*.gb")) == ["A.gb", "a_2.gb"]
    assert "cassette is empty" in rrows[3]["error"] and "a_2.gb" in rrows[1]["warnings"][-1]


def test_14_09_sites_command_gives_the_cuts_and_fragments_of_the_windows(tmp_path, capsys):
    gb, seq = planted(tmp_path, (200, "GAATTC"), (300, "GGATCC"))
    assert seq.count("GAATTC") == seq.count("GGATCC") == 1
    res = answer(capsys, "sites", gb, "--enzymes", "EcoRI,BamHI,NotI", "--digest", "EcoRI,BamHI,NotI")
    eco, bam, notl = res["enzymes"]
    # the Digest window's function: the enzymes that cut, by name; NotI cuts nowhere, so it is left out and said so
    names, frags, idle = tools.digest(len(seq), True, enzymes.find_cuts(seq, True), ["EcoRI", "BamHI", "NotI"])
    assert res["digest"]["enzymes"] == names == ["BamHI", "EcoRI"] and idle == ["NotI"] and any(w.startswith("NotI does not cut") for w in res["warnings"])
    assert [(f["size"], f["start"] - 1, f["end"], f["left"], f["right"]) for f in res["digest"]["fragments"]] == frags
    # G^AATTC at bases 201..206 cuts the top strand after base 201 and the bottom after 205; GGATCC at 301..306 likewise; NotI is absent
    assert (eco["notation"], eco["sites"], eco["cuts"]) == ("G^AATTC", [{"start": 201, "end": 206, "strand": 1}], [{"top_after_base": 201, "bottom_after_base": 205}])
    assert bam["cuts"][0]["top_after_base"] == 301 and notl["count"] == 0
    assert [(f["size"], f["start"], f["end"], f["left"], f["right"]) for f in res["digest"]["fragments"]] == [(300, 302, 201, ["BamHI"], ["EcoRI"]), (100, 202, 301, ["EcoRI"], ["BamHI"])]
    # the default list is the window's: the enzymes that cut once and recognise 6 bases or more, and it is what the module says
    want = {n for n, c in enzymes.find_cuts(seq, True).items() if len(c) == 1 and len(next(e for e in enzymes.COMMON if e.name == n).site) >= 6}
    assert {e["enzyme"] for e in answer(capsys, "sites", gb)["enzymes"]} == want >= {"EcoRI", "BamHI"}
    assert {e.name for e in tools.listed_enzymes(enzymes.find_cuts(seq, True), enzymes.EnzymeFilter())} == want   # (the Digest's list, with the default filter)
    assert "No enzyme called" in run(capsys, "sites", gb, "--enzymes", "Nope")[2]
    both = answer(capsys, "sites", gb, "--digest", "EcoRI,BamHI")    # a digest alone keeps the list of single cutters and adds the fragments
    assert {e["enzyme"] for e in both["enzymes"]} == want and sorted(f["size"] for f in both["digest"]["fragments"]) == [100, 300]


def test_14_10_guides_command_gives_the_guides_and_marks_of_the_spacer_finder(tmp_path, capsys):
    guide = "GCGCATGCAAGTCCGATGAC"
    gb, seq = planted(tmp_path, (100, guide + "AGG"))
    res = answer(capsys, "guides", gb, "--no-genome", "--top", "400")
    # the planted site is there: bases 101..123 (guide and PAM) on the top strand, cut 3 bp from the PAM, before base 118
    mine = next(g for g in res["guides"] if g["guide"] == guide)
    assert (mine["start"], mine["end"], mine["strand"], mine["pam"]) == (101, 123, 1, "AGG") and mine["cut"].endswith("before base 118")
    # the window's own functions give the same list, order (by mark, then score, once checked) and marks
    nuc = NUCLEASES["SpCas9 (NGG, 20 nt)"]
    found = cas9.find_guides(Document(str(gb)), nuc)[0]
    shown, specs = cas9.ranked(found, cas9.scan(seq, True, "p", found, nuc, 3, None))
    assert [g["guide"] for g in res["guides"]] == [g.guide for g in shown] and res["guides_found"] == len(found)
    assert [g["mark"] for g in res["guides"]] == [cas9.verdict(s, g)[0] for s, g in zip(specs, shown)]
    marks = [["ok", "warn", "bad"].index(g["mark"]) for g in res["guides"]]
    assert marks == sorted(marks) and [g["rank"] for g in res["guides"]] == list(range(1, len(shown) + 1))
    assert res["settings"]["cas9"]["max_mismatches"] == {"value": 3, "source": "default", "min": 1, "max": 4}
    # a region keeps to its bases, and the limits warn without stopping
    sub = answer(capsys, "guides", gb, "--no-genome", "--region", "90..130", "--max-mm", "9")
    assert all(90 <= g["start"] and g["end"] <= 130 for g in sub["guides"]) and "responsibility" in sub["warnings"][0]
    assert "No nuclease called" in run(capsys, "guides", gb, "--nuclease", "Cas99")[2]
    assert "--top must be at least 1" in run(capsys, "guides", gb, "--no-genome", "--top", "-5")[2]
    assert len(answer(capsys, "guides", gb, "--no-genome", "--top", "2")["guides"]) == 2


def test_14_11_repeats_command_gives_the_stretches_the_compare_view_gives(tmp_path, capsys):
    gb, seq = planted(tmp_path, (20, dna(30, 9)), (220, dna(30, 9)))
    res = answer(capsys, "repeats", gb, "--min-len", "20")
    assert [(r["kind"], r["start_in_a"], r["start_in_b"], r["length"], r["differences"]) for r in res["repeats"]] == [("direct", 21, 221, 30, 0)]
    assert [(k, i + 1, j + 1, n) for k, i, j, n, _ in repeats.pair_repeats(seq, seq, 20).repeats] == [("direct", 21, 221, 30)]
    other = tmp_path / "q.gb"
    Document.new_sequence("q", dna(100, 7) + dna(30, 9) + dna(100, 8), False).write_genbank(str(other), None)
    two = answer(capsys, "repeats", gb, other, "--min-len", "25")
    assert {(r["start_in_a"], r["start_in_b"]) for r in two["repeats"] if r["kind"] == "direct"} == {(21, 101), (221, 101)}
    twin = tmp_path / "twin.gb"      # another file, the same bases: one sequence compared with itself, as the Compare view does (repeats.is_self)
    Document.new_sequence("twin", seq.lower(), True).write_genbank(str(twin), None)
    same = answer(capsys, "repeats", gb, twin, "--min-len", "20")
    assert same["compared"] == {"a": gb.name, "b": "twin.gb", "same_file": False, "identical_sequences": True} and repeats.is_self(seq, seq.lower())
    assert same["repeats"] == res["repeats"] and "identical" in same["note"] and not answer(capsys, "repeats", gb, "--min-len", "20")["compared"]["identical_sequences"]
    assert not repeats.is_self(seq, seq[1:] + seq[0])


@pytest.mark.skipif(not synthesis_salis.have_vienna(), reason="needs ViennaRNA (pip install ViennaRNA)")
def test_14_31_synthesis_command_gives_what_the_synthesis_module_gives(tmp_path, capsys):
    gb, seq = planted(tmp_path, n=260)
    res = answer(capsys, "synthesis", gb, "--region", "1..200")
    direct = synthesis_salis.evaluate(seq[:200])
    assert (res["probability"], res["features"], res["predicted_quick_synthesis"]) == (direct["probability"], direct["features"], direct["outcome"])
    assert res["region"] == {"start": 1, "end": 200} and res["bases"] == 200 and "Halper" in res["citation"]
    assert res["places"] == {k: [{"start": x + 1, "end": y} for x, y in v] for k, v in direct["places"].items()}   # (1-based on the file)
    assert any("straight piece" in w for w in answer(capsys, "synthesis", gb)["warnings"])   # a circular file: the model reads it straight
    through = answer(capsys, "synthesis", gb, "--region", "250..10")   # through the origin of the circle: the piece is joined, read straight
    assert through["bases"] == 21 and through["region"] == {"start": 250, "end": 10, "crosses_origin": True} and through["features"] == synthesis_salis.evaluate(seq[249:] + seq[:10])["features"]
    linear = tmp_path / "linear.gb"
    Document.new_sequence("l", seq, False).write_genbank(str(linear), None)
    assert run(capsys, "synthesis", linear, "--region", "200..100")[2].startswith("ERROR: ")


def test_14_12_search_command_finds_dna_on_both_strands_and_names(tmp_path, capsys):
    site = "TTGACAGCTAGCTCAGTCC"
    gb, seq = planted(tmp_path, (50, site))
    rc = mutation.reverse_complement(site)
    both = answer(capsys, "search", gb, rc)["hits"]
    assert [(h["kind"], h["start"], h["end"], h["strand"]) for h in both] == [("dna", 51, 69, -1)]
    assert answer(capsys, "search", gb, rc, "--single-strand")["hits"] == []
    assert [(h["start"], h["strand"]) for h in answer(capsys, "search", gb, site[:-1] + "A", "--fuzzy", "1")["hits"]] == [(51, 1)]
    assert [h["label"] for h in answer(capsys, "search", DEMO, "araC")["hits"]][0] == "araC"
    sites = editor.document_primer_sites(Document(DEMO))[0]   # (the window's defaults: search.Options(), primers too)
    ed = SimpleNamespace(doc=Document(DEMO), features=Document(DEMO).features(), tracks=[], primer_sites=sites, start=0, end=0)
    direct, _ = search.search_sequence(ed, "araC", search.Options())
    assert [(h.start + 1, h.end) for h in direct] == [(h["start"], h["end"]) for h in answer(capsys, "search", DEMO, "araC")["hits"]]
    # IUPAC codes: N stands for any base, unless --no-iupac (then the query is no DNA, and no name matches it)
    coded = "N" + site[1:]
    assert [h["start"] for h in answer(capsys, "search", gb, coded, "--single-strand")["hits"]] == [51] and answer(capsys, "search", gb, coded, "--no-iupac")["hits"] == []
    # a primer the file holds (a primer_bind feature) is found by its name where it binds, as an open window finds it
    primed = tmp_path / "primed.gb"
    Document(str(gb)).save_genbank(str(primed), [("primer_bind", "51..69", [("label", "fwdSite"), ("note", f"sequence: {site}")])])
    hits = answer(capsys, "search", primed, "fwdSite")["hits"]
    assert [(h["kind"], h["start"], h["end"], h["strand"]) for h in hits if h["kind"] == "primer"] == [("primer", 51, 69, 1)]
    assert [s.label for s in editor.document_primer_sites(Document(str(primed)))[0]] == ["fwdSite"]


def test_14_13_every_command_has_a_recipe_example_and_a_test_that_compares_it_with_the_window(capsys):
    """A command added without a recipe whose example runs, or without a `test_14_<nn>_<command>_...` here, fails this test."""
    commands = set(cli.parser()._subparsers._group_actions[0].choices) - {"skills", "inspect", "feature", "region"}   # (the three that read a file are tested above, with skills)
    examples = chr(10).join(re.findall(r"## Example.*?```\n(.*?)```", "".join(p.read_text(encoding="utf-8") for p in cli.recipes().values()), re.S))
    mine = [n for n in globals() if n.startswith("test_")]
    for name in commands:
        assert re.search(rf"^{name} ", examples, re.M), f"{name}: no recipe has a runnable example for it"
        test = name.replace("-", "_")
        assert any(re.match(rf"test_14_\d\d_{test}_", n) for n in mine), f"{name}: no test_14_<nn>_{test}_... compares it with the module the window calls"


def test_14_14_align_command_finds_pieces_and_structural_changes_like_local_align(tmp_path, capsys):
    gb, seq = planted(tmp_path)
    one = answer(capsys, "align", gb, seq[100:160])
    assert [(p["query_start"], p["query_end"], p["start"], p["end"], p["strand"], p["identity"]) for p in one["pieces"]] == [(1, 60, 101, 160, 1, 1.0)]
    assert one["pieces"][0]["aligned_bp"] == 60   # (the window's "Aligned (bp)" column: query bases in the piece)
    rev = answer(capsys, "align", gb, mutation.reverse_complement(seq[100:160]))
    assert [(p["start"], p["end"], p["strand"]) for p in rev["pieces"]] == [(101, 160, -1)]
    gap = seq[100:130] + seq[160:190]   # 30 bp of the template skipped between the two pieces
    two = answer(capsys, "align", gb, gap)
    p0, p1 = two["pieces"]   # (the second piece may start a base or two early: the bases next to a junction can match by chance)
    assert (p0["start"], p0["end"], p1["end"]) == (101, 130, 190) and 28 <= p1["start"] - p0["end"] - 1 <= 30 and p1["before"].startswith("deletion from the query")
    base = "A" if seq[130].upper() != "A" else "C"      # one base of the query changed: it is named, with its place, on both strands
    changed = seq[100:130] + base + seq[131:160]
    for q, strand in ((changed, 1), (mutation.reverse_complement(changed), -1)):
        piece = answer(capsys, "align", gb, q)["pieces"][0]
        assert piece["strand"] == strand and [(m["position"], m["plasmid_base"].upper(), m["query_base"].upper()) for m in piece["mismatch_list"]] == [(131, seq[130].upper(), base)]
    cut = answer(capsys, "align", gb, seq[100:130] + seq[135:165])["pieces"]     # 5 bases of the plasmid missing from the query: one gapped piece that names the deletion
    assert len(cut) == 1 and cut[0]["deletion_list"] == [{"start": 131, "end": 135}]
    direct, notes = local_align.find_hits(seq, gap, True)    # the window's own function
    assert notes == [] and two["warnings"] == []
    # a changed base just past the origin of the circle is named at its own place (it used to crash the command)
    other = "A" if seq[1].upper() != "A" else "C"
    over = answer(capsys, "align", gb, seq[-30:] + seq[0] + other + seq[2:30])["pieces"][0]
    assert [(m["position"], m["query_base"].upper()) for m in over["mismatch_list"]] == [(2, other)]
    # a query longer than the circle: matched once round, and the answer says so
    assert any("longer than the circular template" in w for w in answer(capsys, "align", gb, seq + seq[:100])["warnings"])
    # a time limit already over: no place aligned, the warning says so and how to search everything; --threads is shown, never saved
    cut = answer(capsys, "align", gb, seq[100:160], "--time-limit", "0.000000001", "--threads", "2")
    assert cut["pieces"] == [] and any(w.startswith("The time limit") for w in cut["warnings"]) and any("--time-limit 0" in w for w in cut["warnings"])
    assert (cut["settings"]["align"]["time_limit"]["value"], cut["settings"]["align"]["cores"]["value"]) == (1e-09, 2)
    assert [(h.start + 1, h.end) for h in direct] == [(p["start"], p["end"]) for p in two["pieces"]]
    assert [p["before"] for p in two["pieces"]] == local_align.befores(direct, len(seq), True)   # (the window's "before" column)
    # a query file is checked as a typed query is (the window's checked_query): the same pieces, and under 4 bp is refused
    qfile, short = tmp_path / "q.fasta", tmp_path / "short.fasta"
    qfile.write_text(f">q\n{seq[100:160]}\n", encoding="utf-8")
    short.write_text(">s\nACG\n", encoding="utf-8")
    assert answer(capsys, "align", gb, qfile)["pieces"] == one["pieces"]
    assert "Query too short" in run(capsys, "align", gb, short)[2] and "Query too short" in run(capsys, "align", gb, "ACG")[2]
    with pytest.raises(local_align.QueryError, match="too short"):
        local_align.checked_query("ACG")
    err = run(capsys, "align", gb, "MKLVPQ")[2]
    assert err.startswith("ERROR: ") and "protein" in err


def test_14_15_msa_command_aligns_the_files_and_never_overwrites(tmp_path, capsys):
    a = dna(200, 11)
    b = a[:80] + a[90:]   # 10 bases deleted
    for name, s in (("a", a), ("b", b)):
        Document.new_sequence(name, s, False).write_genbank(str(tmp_path / f"{name}.gb"), None)
    out = tmp_path / "aln.fa"
    res = answer(capsys, "msa", tmp_path / "a.gb", tmp_path / "b.gb", "--out", out)
    ra, rb = (s["aligned"] for s in res["sequences"])
    assert ra.replace("-", "") == a and rb.replace("-", "") == b and rb.count("-") == 10 and res["width"] == 200
    assert [s["file"] for s in res["sequences"]] == [str(tmp_path / "a.gb"), str(tmp_path / "b.gb")]
    assert [s["identity_to_first"] for s in res["sequences"]] == [100.0, 95.0]    # 190 identical columns of the 200 where either has a base
    assert res["sequences"][0]["blocks"] == [] and [(b["kind"], b["start"], b["end"], b["reference_start"], b["reference_end"]) for b in res["sequences"][1]["blocks"]] == [("in place", 1, 190, 1, 200)]
    assert msa.parse_aligned_fasta(out.read_text())[1] == [ra, rb]
    code, text, err = run(capsys, "msa", tmp_path / "a.gb", tmp_path / "b.gb", "--out", out)
    assert code == 1 and "already exists" in err
    assert "at least two" in run(capsys, "msa", tmp_path / "a.gb")[2]
    # a multi-FASTA is aligned whole (no splitting), the same as its records given one by one
    fa = tmp_path / "both.fasta"
    fa.write_text(f">a\n{a}\n>b\n{b}\n", encoding="utf-8")
    whole = answer(capsys, "msa", fa)
    assert [(s["name"], s["file"], s["aligned"]) for s in whole["sequences"]] == [("a", f"{fa}#a", ra), ("b", f"{fa}#b", rb)]
    assert answer(capsys, "msa", f"{fa}#a", f"{fa}#b")["sequences"][1]["aligned"] == rb
    # two files whose records share a name: told apart by the file, as the window's Files… choice names them (add_record.files_records)
    (tmp_path / "x").mkdir()
    for name, s in (("a", a), ("x/a", b)):
        Document.new_sequence("same", s, False).write_genbank(str(tmp_path / f"{name}.gb"), None)
    twins = answer(capsys, "msa", tmp_path / "a.gb", tmp_path / "x" / "a.gb")
    window = [n for n, _ in add_record.files_records([tmp_path / "a.gb", tmp_path / "x" / "a.gb"])]
    assert [s["name"] for s in twins["sequences"]] == window == ["same", "same (a)"]


def test_14_16_codon_batch_recodes_in_place_keeping_the_protein(tmp_path, capsys, monkeypatch):
    import codon_tools as CT
    helps = " ".join(cli.parser()._subparsers._group_actions[0].choices["codon"].format_help().split())   # (typed out: codon_tools loads Qt)
    for text in (CT.MATCHED, CT.HIGHEST, f"default {CT.DEFAULT_GC[0]})", f"default {CT.DEFAULT_GC[1]})", f"default {CT.GC_WINDOW})", f"default {CT.MAX_RUN})",
                 f"at most {CT.LIMITS['tries'][1]})"):
        assert text in helps, text
    doc, seq = plasmid()
    gb = tmp_path / "t.gb"
    doc.write_genbank(str(gb), None)
    table = ROOT / "app" / "agent" / "examples" / "codon_usage_ecoli.csv"
    rows = tmp_path / "r.csv"
    rows.write_text("id,feature\nfwd,gx\nrev,gy\nbad,nope\n", encoding="utf-8")
    out = tmp_path / "out"
    code, text, _ = run(capsys, "codon", "run", gb, rows, "--usage", table, "--method", "Highest frequency", "--out", out)
    res = json.loads(text)
    assert code == 1 and [r["status"] for r in res["rows"]] == ["ok", "ok", "error"] and "No feature called" in res["rows"][2]["error"]
    # hand-computed from the table: the most used synonym of each codon (M ATG, A GCG, E GAA, K AAA, F TTT, G GGC, stop TAA)
    best = "ATGGCGGAAAAATTTGGCTAA"
    assert res["rows"][0]["sequence"] == res["rows"][1]["sequence"] == best and res["rows"][0]["codons_changed"] == 2
    assert Document(str(out / "fwd.gb")).sequence(0, None).upper() == seq[:100] + best + seq[121:]
    assert Document(str(out / "rev.gb")).sequence(0, None).upper() == seq[:400] + mutation.reverse_complement(best) + seq[421:]   # the reverse CDS is written on the other strand
    # the window's first preview (seed 1, its default boxes as recode_rules gives them, the CDS's own code) gives the same recoding
    import codon_tools
    import codon_usage
    import genetic_code
    s = codon_tools.feature_source(doc, doc.features()[0], allow_exceptions=True)
    want = codon_tools.recode_source(s, codon_usage.read_csv(str(table)), s.table, seed=1, **codon_tools.recode_rules())
    matched = json.loads(run(capsys, "codon", "check", gb, rows, "--usage", table)[1])
    assert matched["rows"][0]["sequence"] == want.seq and codon_tools.translate(want.seq, genetic_code.codon_map(1)) == codon_tools.translate(CDS, genetic_code.codon_map(1))
    assert "lowest GC is above the highest" in run(capsys, "codon", "check", gb, rows, "--usage", table, "--gc-low", "70")[2]
    # the genetic code follows the chosen table, as the window's code box does, and the written CDS says so (/transl_table)
    import codon_usage
    ecoli = next(n for n, u in codon_usage.all_tables().items() if u.code == 11)
    out2 = tmp_path / "out2"
    coded = json.loads(run(capsys, "codon", "run", gb, rows, "--usage", ecoli, "--out", out2)[1])["rows"][0]
    assert coded["genetic_code"] == 11 and dict(Document(str(out2 / "fwd.gb")).features()[0].qualifiers)["transl_table"] == "11"
    one = json.loads(run(capsys, "codon", "check", gb, rows, "--usage", table, "--gc-low", "0", "--gc-high", "20", "--tries", "3")[1])
    assert one["settings"]["codon_usage_table"]["source"] == "command line" and one["settings"]["codon_usage_table"]["value"] == one["settings"]["codon"]["usage_table"]["value"]
    assert one["rows"][0]["seed_used"] in (1, 2, 3) and "above 20 %" in one["rows"][0]["warnings"][0]     # a GC rule that cannot be met says which limit it breaks
    s = codon_tools.feature_source(doc, doc.features()[0])
    best = codon_tools.recode_tries(s, codon_usage.read_csv(str(table)), 4, 1, gc_range=(0, 20))
    assert best.seed in (1, 2, 3, 4) and len(best.unmet) == min(len(codon_tools.recode_source(s, codon_usage.read_csv(str(table)), seed=k, gc_range=(0, 20)).unmet) for k in (1, 2, 3, 4))
    assert "--tries is between" in run(capsys, "codon", "check", gb, rows, "--usage", table, "--tries", "99")[2]
    nogc = json.loads(run(capsys, "codon", "check", gb, rows, "--usage", table, "--no-gc")[1])["settings"]["codon"]   # the settings say what was applied
    assert nogc["gc_limits"]["value"] == "none" and "gc_low" not in nogc and "gc_window" not in nogc
    # the safety check that fires when recoding changed the protein is a bug of ours: said to be one, not the row's mistake
    def changed(*a, **k):
        raise RuntimeError("Recoding changed the protein: nothing was written.")
    monkeypatch.setattr(codon_tools, "recode_tries", changed)
    bug = json.loads(run(capsys, "codon", "check", gb, rows, "--usage", table)[1])["rows"][0]
    assert "a bug in DNAtelier" in bug["error"] and "changed the protein" in bug["error"]


def test_14_17_export_command_writes_the_formats_and_never_overwrites(tmp_path, capsys):
    import exports
    from editor import Editor
    from sample_files import DNA_FILE
    assert cli_tools.EXPORTS == exports.FORMATS
    doc, seq = plasmid()
    gb = tmp_path / "t.gb"
    doc.write_genbank(str(gb), None)
    assert answer(capsys, "export", gb, "fasta", tmp_path / "o.fasta") and (tmp_path / "o.fasta").read_text(encoding="utf-8") == \
        exports.fasta_text("t", doc.sequence(0, None), "[topology=circular]")   # (the window's Export > FASTA writes the tag too)
    # every format, of a GenBank file and of a .dna file (its primer list kept as primer_bind features): the bytes the Export menu writes
    for source in (gb, DNA_FILE):
        for fmt in exports.FORMATS:
            out, want = tmp_path / f"{Path(source).stem}.{fmt}", tmp_path / f"{Path(source).stem}_window.{fmt}"
            exports.write(Editor(Document(str(source)), source), fmt, want)
            assert answer(capsys, "export", source, fmt, out)["file"] == str(out) and out.read_bytes() == want.read_bytes(), (source, fmt)
    assert (tmp_path / "pFG051_Chlor.genbank").read_text().count("primer_bind") == len(Document(str(DNA_FILE)).primers()) == 15
    # a source and a primer_bind feature in the file: the window's lists leave them out, so does every format of the command
    doc.add_features([("source", "1..521", [("label", "src")]), ("primer_bind", "11..30", [("label", "pX")])])
    gb2 = tmp_path / "t2.gb"
    doc.write_genbank(str(gb2), None)
    from editor import Editor
    window = Editor(Document(str(gb2)), gb2)
    for fmt, text in (("gff3", exports.gff3_text), ("bed", exports.bed_text), ("tbl", exports.tbl_text)):
        out = tmp_path / f"w.{fmt}"
        answer(capsys, "export", gb2, fmt, out)
        assert out.read_text(encoding="utf-8") == text(window) and "pX" not in out.read_text() and "src" not in out.read_text(), fmt
    answer(capsys, "export", gb, "genbank", tmp_path / "o.gb")
    assert Document(str(tmp_path / "o.gb")).sequence(0, None).upper() == seq.upper()
    assert "already exists" in run(capsys, "export", gb, "fasta", tmp_path / "o.fasta")[2]


def test_14_18_order_command_writes_the_supplier_file_or_nothing(tmp_path, capsys):
    table = tmp_path / "p.csv"
    table.write_text("id,sequence\nF1,atgcgtacgttagcagct\nR1,TTAGCGGCATCGATCGAA\n", encoding="utf-8")
    res = answer(capsys, "order", table, tmp_path / "o.csv", "--scale", "100nm", "--purification", "PAGE")
    assert res["primers"] == 2 and list(csv.reader(open(tmp_path / "o.csv", encoding="utf-8"))) == [
        ["Well Position", "Name", "Sequence", "Scale", "Purification"], ["A1", "F1", "ATGCGTACGTTAGCAGCT", "100nm", "PAGE"], ["B1", "R1", "TTAGCGGCATCGATCGAA", "100nm", "PAGE"]]
    answer(capsys, "order", table, tmp_path / "plain.csv", "--format", "plain")
    assert list(csv.reader(open(tmp_path / "plain.csv", encoding="utf-8"))) == [["F1", "ATGCGTACGTTAGCAGCT"], ["R1", "TTAGCGGCATCGATCGAA"]]
    assert "already exists" in run(capsys, "order", table, tmp_path / "o.csv")[2]
    table.write_text("id,sequence\nF1,ATGCGTACGTTAGCAGCT\nshort,ACGT\nbad,ATGCXTACGTTAG\n", encoding="utf-8")
    code, _, err = run(capsys, "order", table, tmp_path / "never.csv")
    assert code == 1 and "short" in err and "bad" in err and not (tmp_path / "never.csv").exists()
    # the rules of primer_db.export_order (the window's Export for Ordering): a name twice with two sequences is refused, as the database refuses it
    table.write_text("id,sequence\nF1,ATGCGTACGTTAGCAGCT\nF1,TTAGCGGCATCGATCGAA\n", encoding="utf-8")
    code, _, err = run(capsys, "order", table, tmp_path / "never.csv")
    assert code == 1 and "line 3 (F1): another primer called F1 has another sequence" in err and not (tmp_path / "never.csv").exists()
    # 100 primers: two plate files, named by primer_db.order_paths, the window's defaults (its combos' first choices) on every row
    import primer_db
    rows = [{"name": f"P{i}", "sequence": "ACGTACGTAC"} for i in range(100)]
    table.write_text("id,sequence\n" + "".join(f"{r['name']},{r['sequence']}\n" for r in rows), encoding="utf-8")
    (tmp_path / "win").mkdir()
    window = primer_db.export_order(rows, tmp_path / "win" / "big.csv")
    res = answer(capsys, "order", table, tmp_path / "big.csv")
    assert [Path(f).name for f in res["files"]] == [w.name for w in window] == ["big_plate1.csv", "big_plate2.csv"]
    assert all((tmp_path / w.name).read_bytes() == w.read_bytes() for w in window)
    assert (res["settings"]["order"]["scale"]["value"], res["settings"]["order"]["purification"]["value"]) == (primer_db.SCALES[0], primer_db.PURIFICATIONS[0]) == ("25nm", "STD")
    # a plate file there already: refused before anything is written (it was overwritten)
    (tmp_path / "again_plate2.csv").write_text("keep", encoding="utf-8")
    code, _, err = run(capsys, "order", table, tmp_path / "again.csv")
    assert code == 1 and "again_plate2.csv already exists" in err and not (tmp_path / "again_plate1.csv").exists() and (tmp_path / "again_plate2.csv").read_text() == "keep"


def test_14_19_variants_command_finds_what_the_simulated_reads_were_given(tmp_path, capsys):
    """The reads were simulated from the plasmid with the changes listed in tests/pBAD30_eilR_reads/truth.tsv (the 100 percent ones are consensus changes,
    the 30 percent one is a mixed colony)."""
    res = answer(capsys, "variants", DEMO, READS)
    found = {(v["position"], v["kind"], v["reference"], v["alternative"]): v for v in res["variants"]}
    assert found[(4000, "snp", "C", "A")]["level"] == "consensus" and found[(5300, "snp", "T", "A")]["level"] == "consensus"
    assert found[(4200, "snp", "A", "T")]["level"] == "variant" and 0.2 <= found[(4200, "snp", "A", "T")]["fraction"] < 0.8      # truth.tsv: 30 % of the plasmids
    assert found[(4700, "ins", "", "A")]["level"] == "consensus" and found[(5400, "del", "GGA", "")]["can_apply"]
    assert any(v["kind"] == "gap" and v["position"] == 2000 for v in res["variants"])     # the 100-bp deletion: no read covers it
    # the variants track's own scan, with the window's settings (defaults: 5, 20, 80, 13, 0), gives the same list
    import alignments
    import variants
    from dnatelier_core import Bam
    assert alignments.scan_settings() == (5, 20, 80, 13, 0)
    direct = alignments.scan_variants(Bam(str(READS)), "pBAD30_eilR", Document(DEMO).sequence(0, None), alignments.scan_settings(), True)
    assert [(v.pos + 1, v.kind, v.count) for v in direct] == [(v["position"], v["kind"], v["reads"]) for v in res["variants"]]
    # --apply writes the consensus changes into a copy: 1 base inserted, 3 + 1 deleted, the substitution at 4000 made
    out = tmp_path / "fixed.gb"
    applied = answer(capsys, "variants", DEMO, READS, "--apply", out)["applied"]
    fixed = Document(str(out))
    assert fixed.length == 5936 + 1 - 3 - 1 and fixed.sequence(3999, 4000).upper() == "A" and Document(DEMO).sequence(3999, 4000).upper() == "C"
    assert applied["changes"] == len(variants.consensus_changes(direct))   # (what the track's Apply All Consensus Changes writes)
    code, _, err = run(capsys, "variants", DEMO, READS, "--apply", out)
    assert code == 1 and "already exists" in err
    assert "Cannot read" in run(capsys, "variants", DEMO, DEMO)[2] and "responsibility" in answer(capsys, "variants", DEMO, READS, "--min-depth", "0")["warnings"][0]


def test_14_20_checkup_command_gives_the_verdicts_of_the_checkup_window(tmp_path, capsys):
    doc, seq = plasmid()
    gb = tmp_path / "t.gb"
    doc.write_genbank(str(gb), None)
    bare = answer(capsys, "checkup", gb, "--no-predict", "--no-library")
    assert [(c["cds"], c["verdict"]) for c in bare["cds"]] == [("gx", "Not expressed"), ("gy", "Not expressed")]   # a CDS with nothing upstream
    assert "no bacterial promoter upstream on this strand" in bare["cds"][0]["reasons"]
    # annotated promoter, RBS and terminator around gx (forward, 101..121): the design is complete
    doc.add_features([("promoter", "40..70", [("label", "Pgx")]), ("RBS", "88..99", [("label", "rbs_gx")]), ("terminator", "130..160", [("label", "Tgx")])])
    doc.write_genbank(str(tmp_path / "full.gb"), None)
    full = answer(capsys, "checkup", tmp_path / "full.gb", "--no-predict", "--no-library")
    gx = full["cds"][0]
    assert gx["verdict"] == "Expressed" and gx["hosts"]["Bacteria"]["promoter"] == "Pgx" and gx["hosts"]["Bacteria"]["terminator"] == "Tgx" and full["cds"][1]["verdict"] == "Not expressed"
    assert {(e["kind"], e["origin"]) for e in full["elements"]} == {("promoter", "annotated"), ("RBS", "annotated"), ("terminator", "annotated")}
    # the units the window draws are in the answer, with how each ends, and each CDS says how its unit ends
    (unit,) = full["units"]
    assert (unit["promoter"], unit["terminator"], unit["strand"], unit["cds"], unit["host"]) == ("Pgx", "Tgx", 1, ["gx"], "Bacteria") and unit["ending"] in ("intrinsic", "rho-dependent?") and unit["ending_detail"]
    assert unit["start"] <= 40 and unit["end"] >= 160 and gx["hosts"]["Bacteria"]["ending"] == unit["ending"]
    # one shape per host entry, with or without a unit (null where there is none); `unit` points into `units`, where the inducer notes are said once
    shape = ["verdict", "unit", "promoter", "terminator", "ending", "ending_detail", "rbs", "reasons"]
    assert all(list(h) == shape for a in (bare, full) for c in a["cds"] for h in c["hosts"].values())
    assert gx["hosts"]["Bacteria"]["unit"] == 0 and bare["cds"][0]["hosts"]["Bacteria"]["unit"] is None and "notes" in unit
    # the window's own function gives the same verdicts
    import checkup
    import tool_settings
    with tool_settings.override({(checkup.TOOL, "predict"): False, (checkup.TOOL, "library"): False}):
        direct = checkup.run(cli_tools.doc_editor(Document(str(tmp_path / "full.gb"))))
    assert [c.verdict for c in direct.cds] == [c["verdict"] for c in full["cds"]]
    assert full["checks"] == [{"severity": c.severity, "text": c.text} for c in direct.checks] and [c["severity"] for c in full["checks"]] == ["warning"]   # (no origin; the plasmid checks are the module's)
    assert answer(capsys, "checkup", tmp_path / "full.gb", "--no-predict", "--no-library", "--no-plannotate")["settings"]["checkup"]["use_plannotate"]["value"] is False
    assert [(u.promoter.label, u.ending, u.cds) for u in direct.units] == [(u["promoter"], u["ending"], u["cds"]) for u in full["units"]]
    assert "responsibility" in answer(capsys, "checkup", gb, "--min-promoter", "99")["warnings"][0]
    doc.add_features([("rep_origin", "200..400", [("label", "p15A")])])   # an origin comes out as fields, not as a Python object's text
    doc.write_genbank(str(tmp_path / "ori.gb"), None)
    origin = answer(capsys, "checkup", tmp_path / "ori.gb", "--no-predict", "--no-library")["origins"][0]
    assert (origin["label"], origin["start"], origin["end"], origin["name"], origin["incompatibility_group"]) == ("p15A", 200, 400, "p15A", "p15A")
    # a check that points at a place says where (1-based): Pgx's transcript runs through an origin at 150..180, a selection gene is missing
    doc = Document(str(tmp_path / "full.gb"))
    doc.add_features([("rep_origin", "150..180", [("label", "p15A")])])
    doc.write_genbank(str(tmp_path / "thru.gb"), None)
    checks = answer(capsys, "checkup", tmp_path / "thru.gb", "--no-predict", "--no-library")["checks"]
    assert [(c["severity"], c["text"]) for c in checks][0] == ("warning", "no selection gene recognised for bacteria")
    (through,) = [c for c in checks if "transcribes through" in c["text"]]
    assert (through["severity"], through["start"], through["end"]) == ("info", 150, 180) and "start" not in checks[0]
    with tool_settings.override({(checkup.TOOL, "predict"): False, (checkup.TOOL, "library"): False}):
        direct = checkup.run(cli_tools.doc_editor(Document(str(tmp_path / "thru.gb"))))
    assert [c["text"] for c in checks] == [c.text for c in direct.checks]
    # a file name the rules do not know over a library part they know: phase 1's `phases` lists the update (fixed keys, 1-based) and says the defaults applied it;
    # the file is untouched and the verdicts read the new name
    import annotation
    ara = next(p.sequence.upper() for p in annotation.load_parts() if p.name == "araBAD promoter")
    doc = Document.new_sequence("a", ara + "ACG" * 20, True)
    doc.add_features([("promoter", f"1..{len(ara)}", [("label", "my_prom")])])
    doc.write_genbank(str(tmp_path / "auto.gb"), None)
    auto = answer(capsys, "checkup", tmp_path / "auto.gb", "--no-predict", "--no-plannotate")
    one, two = auto["phases"]
    assert (one["phase"], one["name"], one["plannotate"], two["phase"], two["name"], two["proposals"]) == (1, "Annotate", "off", 2, "Find Elements", [])
    (row,) = one["proposals"]
    assert (row["name"], row["kind"], row["start"], row["end"], row["replaces"], row["applied"]) == ("araBAD promoter", "promoter", 1, len(ara), "my_prom", True)
    assert auto["units"][0]["promoter"] == "araBAD promoter" and "annotation_review" not in auto
    assert Document(str(tmp_path / "auto.gb")).features()[0].label == "my_prom", "nothing is written"
    off = answer(capsys, "checkup", tmp_path / "auto.gb", "--no-predict", "--no-library")
    assert off["phases"][0]["proposals"] == [] and off["units"][0]["promoter"] == "my_prom"


def test_14_21_annotate_command_finds_library_parts_and_adds_only_new_ones(tmp_path, capsys):
    import annotation
    part = max((p for p in annotation.load_parts() if p.kind == "terminator" and set(p.sequence.upper()) <= set("ACGT")), key=lambda p: len(p.sequence))
    gb, seq = planted(tmp_path, (100, part.sequence.upper()), n=600)
    res = answer(capsys, "annotate", gb, "--kinds", "terminator")
    mine = [h for h in res["hits"] if h["start"] == 101]
    assert mine and mine[0]["end"] == 100 + len(part.sequence) and mine[0]["strand"] == 1 and mine[0]["identity"] == 1.0 and not mine[0]["already_annotated"]
    direct = annotation.detect(cli_tools.doc_editor(Document(str(gb))), {"terminator"})
    assert [(h.start + 1, h.end, h.name) for h in direct] == [(h["start"], h["end"], h["name"]) for h in res["hits"]]
    out = tmp_path / "annotated.gb"
    added = answer(capsys, "annotate", gb, "--kinds", "terminator", "--add", out)["added"]
    made = Document(str(out))
    assert added["features"] == len(res["hits"]) and any(f.kind == "terminator" and f.spans[0] == (100, 100 + len(part.sequence)) for f in made.features())
    again = tmp_path / "again.gb"      # a second pass over the annotated copy finds the same parts, already annotated, and adds nothing
    assert answer(capsys, "annotate", out, "--kinds", "terminator", "--add", again)["added"]["features"] == 0
    assert "responsibility" in answer(capsys, "annotate", gb, "--min-dna", "10")["warnings"][0]
    # A promoter annotated the wrong way round in the file: reported as such, and --add turns it round, keeping its name
    promoter = max((p for p in annotation.load_parts() if p.kind == "promoter" and set(p.sequence.upper()) <= set("ACGT")), key=lambda p: len(p.sequence))
    gb, seq = planted(tmp_path, (100, promoter.sequence.upper()), n=600)
    doc = Document(str(gb))
    doc.add_features([("promoter", f"complement(101..{100 + len(promoter.sequence)})", [("label", "mine")])])
    doc.write_genbank(str(gb), None)
    hit = next(h for h in answer(capsys, "annotate", gb, "--kinds", "promoter")["hits"] if h["start"] == 101)
    assert hit["annotated_other_way"] and not hit["already_annotated"] and hit["strand"] == 1
    fixed = tmp_path / "fixed.gb"
    assert answer(capsys, "annotate", gb, "--kinds", "promoter", "--add", fixed)["added"]["turned_round"] >= 1
    mine = [f for f in Document(str(fixed)).features() if f.label == "mine"]
    assert len(mine) == 1 and mine[0].strand == 1 and mine[0].spans[0] == (100, 100 + len(promoter.sequence))   # turned, not doubled
    again = next(h for h in answer(capsys, "annotate", fixed, "--kinds", "promoter")["hits"] if h["start"] == 101)
    assert again["already_annotated"] and not again["annotated_other_way"]   # a second pass: nothing left to turn


def test_14_22_annotate_command_lists_plannotate_hits_beside_the_library_and_says_who_found_each(tmp_path, capsys, monkeypatch):
    import annotation
    import plannotate_tool
    part = max((p for p in annotation.load_parts() if p.kind == "terminator" and set(p.sequence.upper()) <= set("ACGT")), key=lambda p: len(p.sequence))
    gb, seq = planted(tmp_path, (100, part.sequence.upper()), n=600)
    n = len(part.sequence)
    rows = [{"name": "rrnB T1", "kind": "terminator", "start": 100, "end": 100 + n, "strand": 1, "identity": 0.99, "match": 1.0, "database": "snapgene", "fragment": False, "note": ""},
            {"name": "AmpR", "kind": "CDS", "start": 300, "end": 420, "strand": -1, "identity": 0.9, "match": 0.8, "database": "swissprot", "fragment": True, "note": "beta-lactamase"}]
    monkeypatch.setattr(plannotate_tool, "_search", lambda sequence, circular: rows)
    res = answer(capsys, "annotate", gb, "--kinds", "terminator,CDS")
    by = {h["found_by"]: h for h in res["hits"]}
    assert "doi:10.1093/nar/gkab374" in res["plannotate_citation"]
    assert res["plannotate"] == "ran" and len(res["hits"]) == 2 and set(by) == {"DNAtelier + pLannotate", "pLannotate"}   # nothing dropped, nothing doubled
    both, theirs = by["DNAtelier + pLannotate"], by["pLannotate"]
    assert (both["name"], both["start"], both["end"]) == (part.name, 101, 100 + n) and both["plannotate"] == {"name": "rrnB T1", "database": "snapgene", "identity": 0.99}
    assert "pLannotate: snapgene" in both["source"] and part.source in both["source"]
    assert (theirs["name"], theirs["kind"], theirs["start"], theirs["end"], theirs["strand"], theirs["protein_match"], theirs["source"]) == (
        "AmpR (fragment)", "CDS", 301, 420, -1, True, "pLannotate: swissprot")
    off = answer(capsys, "annotate", gb, "--kinds", "terminator,CDS", "--no-plannotate")
    assert off["plannotate"] == "off" and {h["found_by"] for h in off["hits"]} == {"DNAtelier"} and off["settings"]["detect_features"]["use_plannotate"]["value"] is False
    out = tmp_path / "annotated.gb"
    added = answer(capsys, "annotate", gb, "--kinds", "terminator,CDS", "--add", out)["added"]
    notes = {f.label: dict(f.qualifiers)["note"] for f in Document(str(out)).features() if f.label}
    assert added["features"] == 1 and "AmpR (fragment)" not in notes, "a new pLannotate fragment is listed, not written (the window does not tick it either)"
    assert "also found by pLannotate as rrnB T1 (database snapgene, 99 % identity)" in notes[part.name]
    monkeypatch.setattr(plannotate_tool, "_search", lambda sequence, circular: (_ for _ in ()).throw(plannotate_tool.NotInstalled("pLannotate is not installed.")))
    plannotate_tool.forget()
    missing = answer(capsys, "annotate", gb, "--kinds", "terminator,CDS")
    assert missing["plannotate"] == "missing" and "wsltools install" in missing["warnings"][-1] and {h["found_by"] for h in missing["hits"]} == {"DNAtelier"}


def test_14_23_wsltools_command_says_what_is_missing_and_never_installs_wsl(capsys, monkeypatch):
    import plannotate_tool
    import runner
    status = answer(capsys, "wsltools", "status")
    assert status["wsl"] is False and status["plannotate"] == {"state": "no_wsl", "problem": "no_wsl"} and set(status["terminal_tools"]) == set(runner.terminal_tools())
    code, out, err = run(capsys, "wsltools", "install")
    assert code == 1 and err.startswith("ERROR: ") and "wsl --install" in err
    scripts = []   # WSL works: one start answers both, the status line then the installed tools after the mark
    monkeypatch.setattr(plannotate_tool, "_run", lambda script, timeout=None: scripts.append(script) or
                        SimpleNamespace(stdout=f"ready 2.0.0\n{plannotate_tool.TOOLS_MARK}\nfastp\nsamtools\n", returncode=0))
    status = answer(capsys, "wsltools", "status")
    assert len(scripts) == 1 and status["wsl"] is True and status["plannotate"] == {"state": "ready", "version": "2.0.0"}
    assert status["terminal_tools"] == {t: t in ("fastp", "samtools") for t in runner.terminal_tools()}
    both = plannotate_tool.install_script()
    assert "dnatelier-plannotate" in both and 'plannotate" setupdb' in both and all(t in both for t in runner.terminal_tools()) and both.endswith("exit $r")
    only = plannotate_tool.install_script(plannotate=True, terminal=False)
    assert "fastp" not in only and "dnatelier-tools" not in only


def test_14_24_gibson_command_adds_overlaps_and_builds_the_product_the_panel_builds(tmp_path, capsys):
    a, b = dna(300, 21), dna(300, 22)
    for name, s in (("a", a), ("b", b)):
        Document.new_sequence(name, s, False).write_genbank(str(tmp_path / f"{name}.gb"), None)
    table = tmp_path / "f.csv"
    table.write_text("id,source,region,orientation\nfa,a.gb,,\nfb,b.gb,11..290,forward\n", encoding="utf-8")
    out = tmp_path / "out"
    res = answer(capsys, "gibson", "run", table, "--out", out)
    # hand-computed: two linear fragments with nothing in common are joined end to end into a circle (the window starts it at the first
    # fragment's own overlap, a few bases before the fragment: the same circle, turned)
    product = Document(str(out / "assembly.gb"))
    circle = product.sequence(0, None).upper()
    assert res["verdict"] in ("ok", "warn") and product.circular and len(circle) == 580 and (a + b[10:290]) in circle + circle
    prim = {p["name"]: p for p in res["primers"]}
    tail = lambda p: p["sequence"][:len(p["sequence"]) - p["annealing_length"]].upper()   # the 5' part of a primer that does not anneal
    assert a.endswith(tail(prim["fb-F"])) and b[10:290].startswith(mutation.reverse_complement(tail(prim["fa-R"])))   # fb-F carries the end of a; fa-R the start of b, reverse complemented
    assert len(res["junctions"]) == 2
    assert all(p["tail_nt"] == len(tail(p)) for p in res["primers"])    # (what the primer adds at its 5' end)
    # the Assembly panel's own functions give the same primers, checks and product
    import assembly
    from assembly import Frag, snapshot
    frags = [Frag("fa", snapshot(Document(str(tmp_path / "a.gb")))), Frag("fb", snapshot(Document(str(tmp_path / "b.gb")), "fb"), 10, 290)]
    assembly.auto_primers(frags, 0, True)
    d = assembly.analyse(frags, 0, True)
    assert [p["sequence"] for p in res["primers"]] == [p[1] for f in frags for p in (f.fwd, f.rev)]
    # the oligo list of the panel's report, Tm and all (no annealing part, no Tm: an oligo that is all tail anneals nowhere)
    assert [(p["name"], p["annealing_tm"]) for p in res["primers"]] == [(r[0], assembly.row_tm(r)) for r in d.rows]
    assert assembly.row_tm(("x", "ACGTACGTACGTACGTACGT", 0)) is None
    assert assembly.simulate(frags, d).sequence(0, None).upper() == product.sequence(0, None).upper() and [c[1] for c in d.checks] == [c["level"] for c in res["checks"]]
    # an assembly needs every fragment: a bad row stops the command, and the message names it
    table.write_text("id,source,region,orientation\nfa,a.gb,,\nfb,b.gb,0..5,\n", encoding="utf-8")
    code, _, err = run(capsys, "gibson", "check", table)
    assert code == 1 and err.startswith("ERROR: ") and "positions must satisfy" in err
    table.write_text("id,source\nfa,a.gb\nfa,b.gb\n", encoding="utf-8")
    assert "must be different" in run(capsys, "gibson", "check", table)[2]
    table.write_text("id,source\nfa,a.gb\nfb,b.gb\n", encoding="utf-8")
    assert "responsibility" in answer(capsys, "gibson", "check", table, "--min-overlap", "5")["warnings"][0]
    assert "already exists" in run(capsys, "gibson", "run", table, "--out", out)[2]


def test_14_25_ncbi_command_searches_and_fetches_through_the_import_dialogs_functions(tmp_path, capsys, monkeypatch):
    seen = fake_ncbi(monkeypatch, tmp_path)
    res = answer(capsys, "ncbi", "search", "pUC19", "--limit", "3")
    assert [(r["accession"], r["length"], r["topology"]) for r in res["records"]] == [("L09137.2", 60, "circular")] and "pUC19" in res["settings"]["ncbi"]["sends"]["value"]
    assert "retmax=3" in seen[0] and all("eutils.ncbi.nlm.nih.gov" in u for u in seen) and not any("api_key" in u for u in seen)    # only the words are sent
    out = tmp_path / "puc.gb"
    got = answer(capsys, "ncbi", "get", "L09137", "--out", out)    # an accession without its version finds the current one
    assert got["record"]["accession"] == "L09137.2" and Document(str(out)).length == 60 and out.read_text().startswith("LOCUS")
    import ncbi
    direct = ncbi.search("nuccore", "pUC19", "", 3)
    assert [(r.accession, r.length) for r in direct] == [("L09137.2", 60)]
    for argv, words in ((("get", "L09137", "--out", out), "already exists"), (("get", "L09137"), "needs --out"), (("get", "XYZ", "--out", tmp_path / "x.gb"), "is not the accession"),
                        (("search", "  "), "Type an accession")):
        code, text, err = run(capsys, "ncbi", *argv)
        assert code == 1 and text == "" and words in err and err.startswith("ERROR: ")
    asked = len(seen)
    for argv, words in ((("search", "pUC19", "--limit", "0"), "--limit must be at least 1"), (("get", "L09137", "--out", out), "already exists")):
        assert words in run(capsys, "ncbi", *argv)[2]
    assert len(seen) == asked    # (a mistake that can be seen here never reaches the network)
    # a large record: refused without --allow-large unless it is in the cache (ncbi.needs_consent, the rule Import from NCBI asks by)
    monkeypatch.setattr(ncbi, "WARN_BASES", 50)
    code, _, err = run(capsys, "ncbi", "get", "L09137", "--out", tmp_path / "big.gb")
    assert code == 1 and "--allow-large" in err and not (tmp_path / "big.gb").exists()
    cache = tmp_path / "cache.gb"
    cache.write_text((tmp_path / "puc.gb").read_text(encoding="utf-8"), encoding="utf-8")
    monkeypatch.setattr(ncbi, "path_of", lambda record: cache)
    record = ncbi.search("nuccore", "L09137", "", 1)[0]
    assert ncbi.needs_consent(record) is False
    assert answer(capsys, "ncbi", "get", "L09137", "--out", tmp_path / "cached.gb")["from_cache"] is True
    # a saved key the dialog would refuse (validate.api_key_problem) is not sent: a warning says so
    monkeypatch.setattr(ncbi, "saved_key", lambda: "not a key!")
    res = answer(capsys, "ncbi", "search", "pUC19")
    assert any("API key saved in DNAtelier is not used" in w for w in res["warnings"]) and not any("api_key" in u for u in seen)
    assert f"default {ncbi.MAX_RESULTS})" in cli.parser()._subparsers._group_actions[0].choices["ncbi"].format_help()


def test_14_32_hub_command_lists_and_copies_like_the_import(capsys, tmp_path, monkeypatch):
    """`hub list` / `hub get` give what Import > Track Hub reads (track_hub, the module the window calls): the hub's groups, short
    labels, colours and hidden tracks, through includes, views, super tracks and subtracks switched off; types DNAtelier does not
    read are listed with why, never dropped; a remote hub's files come through track_hub.open_url (replaced here: no network)."""
    import track_hub
    demo = ROOT / "demo" / "hub"
    res = answer(capsys, "hub", "list", demo)
    direct = track_hub.hub_tracks(track_hub.open_hub(demo), "pBAD30_eilR")
    assert [(t["name"], t["label"], t["group"], t["type"], t["hidden"], t["color"], t["read"]) for t in res["tracks"]] == \
        [(t.name, t.label, t.group, t.kind, t.hidden, t.color, not t.why) for t in direct] == \
        [("plus", "Coverage plus", "Coverage", "bigWig", False, "#c82828", True), ("minus", "Coverage minus", "Coverage", "bigWig", True, "#2828c8", True),
         ("sites", "Sites", "Demo hub", "bigBed", False, None, True)]
    got = answer(capsys, "hub", "get", demo, "--out", tmp_path / "copy")
    assert [Path(f["file"]).name for f in got["files"]] == ["plus.bw", "minus.bw", "sites.bb"] and got["failed"] == []
    assert all(Path(f["file"]).read_bytes() == (demo / "pBAD30_eilR" / Path(f["file"]).name).read_bytes() for f in got["files"])
    assert "not empty" in run(capsys, "hub", "get", demo, "--out", tmp_path / "copy")[2]
    assert "needs --out" in run(capsys, "hub", "get", demo)[2]
    # a hub of two genomes; g1's trackDb includes another file; a super track not shown, a composite with a view and a subtrack off,
    # a colour given by the composite, a bam track (not read), a track hidden by its own visibility
    h = tmp_path / "hub"
    (h / "g1").mkdir(parents=True)
    (h / "hub.txt").write_text("hub two\nshortLabel Two genomes\ngenomesFile genomes.txt\n")
    (h / "genomes.txt").write_text("genome g1\ntrackDb g1/trackDb.txt\n\ngenome g2\ntrackDb g1/trackDb.txt\n")
    (h / "g1" / "trackDb.txt").write_text(
        "track comp\ncompositeTrack on\nshortLabel Comp\ncolor 1,2,3\ntype bigWig\n\n"
        "  track view_a\n  parent comp\n  view A\n\n"
        "    track a1\n    parent view_a on\n    bigDataUrl a1.bw\n    shortLabel A one\n\n"
        "    track a2\n    parent view_a off\n    bigDataUrl ../a2.bw\n    shortLabel A two\n\n"
        "include more.txt\n")
    (h / "g1" / "more.txt").write_text(
        "track sup\nsuperTrack on\nshortLabel Super\n\ntrack s1\nparent sup\nbigDataUrl s1.bb\ntype bigBed 6\n\n"
        "track reads\nbigDataUrl r.bam\ntype bam\nshortLabel Reads\n\ntrack quiet\nbigDataUrl q.bw\ntype bigWig\nvisibility hide\n")
    for f in ("g1/a1.bw", "a2.bw", "g1/s1.bb", "g1/q.bw"):
        (h / f).write_bytes(b"data of " + f.encode())
    assert "several genomes" in run(capsys, "hub", "list", h)[2]
    res = answer(capsys, "hub", "list", h, "--genome", "g1")
    assert [(t["name"], t["label"], t["group"], t["type"], t["hidden"], t["color"], t["read"]) for t in res["tracks"]] == [
        ("a1", "A one", "Comp", "bigWig", False, "#010203", True), ("a2", "A two", "Comp", "bigWig", True, "#010203", True),
        ("s1", "s1", "Super", "bigBed", True, None, True), ("reads", "Reads", "Two genomes", "bam", False, None, False),
        ("quiet", "quiet", "Two genomes", "bigWig", True, None, True)]
    assert any("Reads" in w for w in res["warnings"]) and "DNAtelier reads bigWig and bigBed" in res["tracks"][3]["why"]
    assert res["warnings"] == track_hub.unread(track_hub.hub_tracks(track_hub.open_hub(h), "g1"))   # (what Import > Track Hub says too)
    # the same hub on a server: every file comes through track_hub.open_url
    asked = []

    def open_url(url, timeout=60):
        asked.append(url)
        return io.BytesIO((h / url.removeprefix("https://example.org/h/")).read_bytes())
    monkeypatch.setattr(track_hub, "open_url", open_url)
    got = answer(capsys, "hub", "get", "https://example.org/h/hub.txt", "--genome", "g1", "--out", tmp_path / "web")
    assert [(Path(f["file"]).name, Path(f["file"]).read_bytes()) for f in got["files"]] == [
        ("a1.bw", b"data of g1/a1.bw"), ("a2.bw", b"data of a2.bw"), ("s1.bb", b"data of g1/s1.bb"), ("q.bw", b"data of g1/q.bw")]
    assert "https://example.org/a2.bw" not in asked and "https://example.org/h/a2.bw" in asked   # (../ from g1/ is the hub's folder)
    assert "to its server" in got["settings"]["hub"]["sends"]["value"] and not (tmp_path / "web" / "r.bam").exists()
    # the hub's genome: a .2bit file (written here by a reference encoder: T C A G packed four to a byte, N and soft-masked runs)
    # read back as the FASTA the window opens; a genome the hub gives no twoBitPath for comes from UCSC's own address
    import struct
    import twobit

    def encode(seqs):
        index, body = b"", b""
        offset = 16 + sum(1 + len(n) + 4 for n in seqs)
        for name, bases in seqs.items():
            index += bytes([len(name)]) + name.encode() + struct.pack("<I", offset + len(body))
            runs = [(i, 1) for i, c in enumerate(bases) if c == "N"]
            packed = bytearray((len(bases) + 3) // 4)
            for i, c in enumerate(bases):
                packed[i // 4] |= ("TCAG".index(c.upper()) if c != "N" else 0) << (6 - 2 * (i % 4))
            body += struct.pack("<I", len(bases)) + struct.pack("<I", len(runs)) + b"".join(struct.pack("<I", r[0]) for r in runs) \
                + b"".join(struct.pack("<I", r[1]) for r in runs) + struct.pack("<II", 1, 2) + struct.pack("<I", 3) + struct.pack("<I", 0) + bytes(packed)
        return struct.pack("<IIII", twobit.SIGNATURE, 0, len(seqs), 0) + index + body
    genome = {"chrA": "ACGTNNACGTAC" * 8 + "T", "chrB": "GGGCCCAAATTT"}   # (96 + 1 bases, then 12)
    (h / "genome.2bit").write_bytes(encode(genome))
    (h / "genomes.txt").write_text("genome g1\ntrackDb g1/trackDb.txt\ntwoBitPath genome.2bit\n\ngenome g2\ntrackDb g1/trackDb.txt\n")
    assert twobit.sequences(h / "genome.2bit") == [("chrA", 97), ("chrB", 12)]
    got = answer(capsys, "hub", "get", h, "--genome", "g1", "--out", tmp_path / "with", "--with-genome")
    fasta = Path(got["genome"]["file"]).read_text().splitlines()
    assert fasta == [">chrA", genome["chrA"][:80], genome["chrA"][80:], ">chrB", genome["chrB"]], "N kept, the lines 80 bases long"
    assert got["genome"]["sequences"] == [{"name": "chrA", "length": 97}, {"name": "chrB", "length": 12}]
    assert got["genome"]["from"] == str(h / "genome.2bit")
    assert track_hub.genome_source(track_hub.open_hub(h), "g2") == "https://hgdownload.soe.ucsc.edu/goldenPath/g2/bigZips/g2.2bit"
    assert track_hub.genome_size(h / "genome.2bit") == (h / "genome.2bit").stat().st_size
    # a genome that is on a server: downloaded, written as FASTA, and the downloaded copy not kept
    monkeypatch.setattr(track_hub, "open_url", lambda url, timeout=60: io.BytesIO((h / "genome.2bit").read_bytes()))
    web = track_hub.copy_genome(track_hub.Hub("x", "x", "u", {"g2": "t"}), "g2", tmp_path / "ucsc")
    assert web[1] == [("chrA", 97), ("chrB", 12)] and sorted(p.name for p in (tmp_path / "ucsc").iterdir()) == ["g2.fa"]
    with pytest.raises(UserError, match="not a .2bit"):
        twobit.sequences(tmp_path / "ucsc" / "g2.fa")


def test_14_33_recap_command_gives_the_numbers_of_the_window_recap(capsys, tmp_path):
    """`recap` answers what Recap Tracks Here shows (track_recap, from the same loaded tracks): per track the items there with the
    share they cover, a signal's exact mean / min / max / sum (by hand), base by base with --per-base; --tsv is the window's table
    with a group's mean row; a project's highlighted regions are recapped when no place is given."""
    import exports
    import track_layout
    import track_recap
    tracks = ["--track", HUB / "plus.bw", "--track", HUB / "minus.bw", "--track", HUB / "sites.bb"]
    res = answer(capsys, "recap", PLASMID, "1001..2600", *tracks)
    ed, _ = cli_tools.track_editor(str(PLASMID), [HUB / "plus.bw", HUB / "minus.bw", HUB / "sites.bb"])
    assert res["regions"] == json.loads(json.dumps(track_recap.recap(ed, [("1001..2600", 1000, 2600)])))
    (region,) = res["regions"]
    plus, minus, sites = region["tracks"]
    # 1000 bases at 10 and 600 at 30: sum 28,000, mean 17.5; site_b (2500..2600, minus strand) covers 100 / 1600 of the region
    assert (plus["bases_with_value"], plus["mean"], plus["min"], plus["max"], plus["sum"]) == (1600, 17.5, 10.0, 30.0, 28000.0)
    assert (minus["mean"], minus["sum"]) == (5.0, 8000.0)
    assert sites["items"] == [{"name": "site_b", "type": "bed", "start": 2501, "end": 2600, "strand": "-", "covers": 0.0625}]
    assert {f["label"] for f in region["features"]} == {f.label for f in ed.features if any(s < 2600 and e > 1000 for s, e in f.spans)}
    per = answer(capsys, "recap", PLASMID, "1995..2004", "--track", HUB / "plus.bw", "--per-base")
    assert per["regions"][0]["tracks"][0]["values"] == [10.0] * 6 + [30.0] * 4
    # a region longer than track_recap.PER_BASE: no values base by base, and the warning the window's recap shows too
    long = answer(capsys, "recap", PLASMID, "1..2000", "--track", HUB / "plus.bw", "--per-base")
    said = track_recap.per_base_skipped([("1..2000", 0, 2000)], True)
    assert "values" not in long["regions"][0]["tracks"][0] and said == ["values base by base only for regions up to 1,000 bp: not for 1..2000"]
    assert set(said) <= set(long["warnings"]) and track_recap.per_base_skipped([("1..2000", 0, 2000)], False) == []
    # on the circle (5,936 bp), an item from 5,801 across the origin to 300 covers 300 of the first 500 bases
    (tmp_path / "w.bed").write_text("pBAD30_eilR\t5800\t6236\twrap\t0\t+\n")
    wrap = answer(capsys, "recap", PLASMID, "1..500", "--track", tmp_path / "w.bed")["regions"][0]["tracks"][0]["items"]
    assert [(i["name"], i["start"], i["end"], i["covers"]) for i in wrap] == [("wrap", 5801, 6236, 0.6)]
    # a project: the two coverages in a group, a highlight; recapped with no place given, as a table
    ed.track_layout.move(["plus.bw", "minus.bw"], "Coverage")
    ed.track_layout.add_regions([track_layout.Region(1000, 2600, "here")])
    exports.save_project(ed, tmp_path / "p.dnatelier")
    code, out, _ = run(capsys, "recap", tmp_path / "p.dnatelier", "--tsv")
    lines = [line.split("\t") for line in out.strip().splitlines()]
    assert code == 0 and lines[0] == list(track_recap.COLUMNS)
    assert [(r[0], r[3], r[6], r[7], r[10]) for r in lines[2:]] == [
        ("here", "sites.bb", "1", "", ""), ("here", "plus.bw", "1600", "17.5", "28000.0"), ("here", "minus.bw", "1600", "5.0", "8000.0"),
        ("here", "Coverage (mean of 2)", "1600.0", "11.25", "18000.0")]
    assert "no region" in run(capsys, "recap", PLASMID, *tracks)[2]
    # an unnamed region is named by its place, the window's recap as the command's: through the origin, by where it ends
    assert track_layout.named_pieces([track_layout.Region(4900, 5100)], 5000) == [("4901..100", 4900, 5000), ("4901..100", 0, 100)]


def test_14_34_print_command_draws_the_project_as_the_window_export(capsys, tmp_path):
    """`print` writes what Export This Region as Image writes (genome_view.write_region, a view of its own over the region): the
    project's tracks with their names as shown, its highlights, at the width asked; never over a file."""
    import exports
    import genome_view
    import track_layout
    from PySide6.QtGui import QImage
    cli.parser()   # (registers the commands: cli_tools reads cli's helpers)
    ed, _ = cli_tools.track_editor(str(PLASMID), [HUB / "plus.bw", HUB / "sites.bb"])
    ed.track_layout.restyle(["plus.bw"], label="Coverage plus")
    ed.track_layout.add_regions([track_layout.Region(1500, 2500, "Highlighted here")])
    exports.save_project(ed, tmp_path / "p.dnatelier")
    res = answer(capsys, "print", tmp_path / "p.dnatelier", "1001..4000", tmp_path / "r.svg")
    svg = (tmp_path / "r.svg").read_text(encoding="utf-8")
    assert (res["tracks_shown"], res["regions"], res["start"], res["end"]) == (2, 1, 1001, 4000)
    assert "Cov" in svg and "Highl" in svg and "sit" in svg   # (names wrap in the narrow names column, anywhere: where depends on the font)
    assert res["settings"]["print"]["width"] == {"value": genome_view.REGION_WIDTH, "source": "default"} and genome_view.REGION_WIDTH == 1600
    answer(capsys, "print", PLASMID, "1001..4000", tmp_path / "r.png", "--track", HUB / "plus.bw", "--width", "900")
    assert QImage(str(tmp_path / "r.png")).width() == 900
    assert genome_view.REGION_WIDTHS == (200, 20_000)   # (the window's export and the command both refuse past them, in write_region)
    assert "from 200 to 20,000" in run(capsys, "print", PLASMID, "1..100", tmp_path / "w.png", "--track", HUB / "plus.bw", "--width", "199")[2]
    assert "already exists" in run(capsys, "print", tmp_path / "p.dnatelier", "1..100", tmp_path / "r.svg")[2]
    assert "must end in" in run(capsys, "print", tmp_path / "p.dnatelier", "1..100", tmp_path / "r.jpg")[2]


def test_14_35_track_features_command_adds_what_copy_to_features_adds(capsys, tmp_path):
    """`track-features` adds a track's items as Copy to Features does (track_features): the name in the qualifier chosen, a note
    "from track X", each BED column past itemRgb as a note; an item already a feature (type, place, strand) is skipped, so a
    second run adds nothing; a track named *_CDS gives CDS features."""
    import track_features
    bed = tmp_path / "Sites_CDS.bed"
    bed.write_text("pBAD30_eilR\t100\t400\tsite_a\t0\t+\t100\t400\t255,0,0\theight=81\tRSPM=12\n"
                   "pBAD30_eilR\t2500\t2600\tsite_b\t0\t-\n")
    res = answer(capsys, "track-features", PLASMID, bed, "--out", tmp_path / "a.gb", "--name-in", "gene")
    assert (res["added"], res["skipped"], res["settings"]["track-features"]["type"]["value"]) == (2, 0, "CDS")
    doc = Document(str(tmp_path / "a.gb"))
    added = [f for f in doc.features() if ("note", "from track Sites_CDS.bed") in f.qualifiers]
    assert [(f.kind, f.location, f.qualifiers) for f in added] == [
        ("CDS", "101..400", [("gene", "site_a"), ("note", "from track Sites_CDS.bed"), ("note", "height=81"), ("note", "RSPM=12")]),
        ("CDS", "complement(2501..2600)", [("gene", "site_b"), ("note", "from track Sites_CDS.bed")])]
    assert track_features.default_type("RefSeq_2022_CDS.bed") == "CDS" and track_features.default_type("sites.bb") == "misc_feature"
    again = answer(capsys, "track-features", tmp_path / "a.gb", bed, "--out", tmp_path / "b.gb")
    assert (again["added"], again["skipped"]) == (0, 2)
    part = answer(capsys, "track-features", PLASMID, HUB / "sites.bb", "1..1000", "--out", tmp_path / "c.gb")
    assert part["added"] == 1 and "not an annotation track" in run(capsys, "track-features", PLASMID, HUB / "plus.bw", "--out", tmp_path / "d.gb")[2]
    # the features are those track_features.copy_to_features gives (what Copy to Features adds); a blank type is misc_feature
    ed, _ = cli_tools.track_editor(str(PLASMID))
    entry, _ = cli_tools.load_track(ed, bed)
    feats, skipped, kind = track_features.copy_to_features(ed, [entry], [(0, ed.length)], None, "gene")
    assert (kind, skipped, feats) == ("CDS", 0, [(f.kind, f.location, f.qualifiers) for f in added])
    assert track_features.copy_to_features(ed, [entry], [(0, ed.length)], " ")[2] == "misc_feature"
    # a project with a track of its own (sites.bb, 3 items): the file asked for is copied, never the project's first track,
    # also when the file asked for is not loaded (no sequence of it is this one)
    import exports
    ed, _ = cli_tools.track_editor(str(PLASMID), [HUB / "sites.bb"])
    exports.save_project(ed, tmp_path / "p.dnatelier")
    got = answer(capsys, "track-features", tmp_path / "p.dnatelier", bed, "--out", tmp_path / "e.gb")
    assert (got["added"], got["skipped"]) == (2, 0)
    (tmp_path / "other.bed").write_text("chrX\t1\t5\tx\t0\t+\nchrY\t1\t5\ty\t0\t+\n")
    err = run(capsys, "track-features", tmp_path / "p.dnatelier", tmp_path / "other.bed", "--out", tmp_path / "f.gb")[2]
    assert "not an annotation track" in err and "none of its sequences (chrX, chrY)" in err and not (tmp_path / "f.gb").exists()


def test_14_36_signal_regions_command_finds_the_stretches_of_regions_above_threshold(capsys, tmp_path):
    """`signal-regions` gives the stretches Regions Above Threshold finds (track_features.signal_regions): at least the threshold,
    those closer than --gap joined, those shorter than --min-length left out, each with its mean and highest (by hand); --out as BED."""
    import track_features
    res = answer(capsys, "signal-regions", HUB / "plus.bw", "--threshold", "20", "--out", tmp_path / "r.bed")
    # the defaults are the window's (track_features), and the place searched is said: the whole of the file's sequence
    assert (track_features.MIN_LENGTH, track_features.GAP) == (1, 0)
    assert {k: v["value"] for k, v in res["settings"]["signal-regions"].items()} == {"threshold": 20.0, "min_length": 1, "gap": 0, "region": "1..5936"}
    assert res["settings"]["signal-regions"]["region"]["source"] == "the whole of pBAD30_eilR"
    # 2000 bases at 30 then 1936 at 20: mean (60,000 + 38,720) / 3936
    assert res["regions"] == [{"start": 2001, "end": 5936, "length": 3936, "mean": float(f"{98720 / 3936:.6g}"), "max": 30.0}]
    assert (tmp_path / "r.bed").read_text() == f"pBAD30_eilR\t2000\t5936\tplus_1\t{98720 / 3936:.6g}\t.\n"
    bg = tmp_path / "s.bedGraph"   # 5 over [0,10), 1 over [10,15), 5 over [15,20), 9 over [100,103)
    bg.write_text("c\t0\t10\t5\nc\t10\t15\t1\nc\t15\t20\t5\nc\t100\t103\t9\n")
    spans = lambda r: [(x["start"], x["end"]) for x in r["regions"]]
    assert spans(answer(capsys, "signal-regions", bg, "--threshold", "5")) == [(1, 10), (16, 20), (101, 103)]
    joined = answer(capsys, "signal-regions", bg, "--threshold", "5", "--gap", "5", "--min-length", "4")
    assert spans(joined) == [(1, 20)] and joined["regions"][0]["mean"] == 4.0   # (the joined bases count: (10 x 5 + 5 x 1 + 5 x 5) / 20)
    assert spans(answer(capsys, "signal-regions", bg, "--threshold", "5", "--region", "12..103")) == [(16, 20), (101, 103)]
    assert "START..END" in run(capsys, "signal-regions", bg, "--threshold", "5", "--region", "0..5")[2]


def test_14_26_split_command_writes_one_file_per_record_and_file_hash_name_reads_one(tmp_path, capsys):
    a, b = dna(120, 21), dna(90, 22)
    for name, seq, circ in (("p one", a, True), ("p/two", b, False)):
        Document.new_sequence(name.replace(" ", "_").replace("/", "_"), seq, circ).write_genbank(str(tmp_path / f"{name[-3:]}.gb"), None)
    import multigb
    multi = tmp_path / "multi.gb"
    multi.write_text("".join((tmp_path / f"{n}.gb").read_text(encoding="utf-8").rstrip("\n") + "\n" for n in ("one", "two")), encoding="utf-8")
    assert [n for n, *_ in multigb.records(multi)] == ["p_one", "p_two"]
    err = run(capsys, "region", multi, 1, 10)[2]   # a bare name is refused with the names, and the way out
    assert err.startswith("ERROR: ") and "p_one, p_two" in err and "split" in err
    assert answer(capsys, "region", f"{multi}#p_two", 1, 10)["sequence"] == b[:10]
    assert "no record called" in run(capsys, "region", f"{multi}#nope", 1, 10)[2]
    res = answer(capsys, "split", multi, "--out", tmp_path / "parts")
    assert [(f["record"], f["file"], f["length"], f["circular"]) for f in res["files"]] == [("p_one", "p_one.gb", 120, True), ("p_two", "p_two.gb", 90, False)]
    import fileio   # the one naming of a record's file, the map's Export as GenBank's too: Windows' reserved names and case clashes handled
    assert [fileio.file_stem(n, set()) for n in ("p_one", "a b/c", "con", ".x.")] == ["p_one", "a_b_c", "_con", "x"]
    assert Document(str(tmp_path / "parts" / "p_two.gb")).sequence(0, 90) == b
    assert "not empty" in run(capsys, "split", multi, "--out", tmp_path / "parts")[2] and "one record" in run(capsys, "split", tmp_path / "one.gb")[2]
    # a multi-FASTA gives FASTA files; two records with one name are told apart, with a warning
    fa = tmp_path / "m.fasta"
    fa.write_text(f">x\n{a}\n>X\n{b}\n", encoding="utf-8")
    res = answer(capsys, "split", fa, "--out", tmp_path / "fparts")
    assert [f["file"] for f in res["files"]] == ["x.fasta", "X_2.fasta"] and res["warnings"] and Document.from_fasta(str(tmp_path / "fparts" / "X_2.fasta"), "X").sequence(0, 90) == b


def test_14_27_merge_command_joins_files_and_records_and_keeps_what_the_format_keeps(tmp_path, capsys):
    a, b = dna(120, 31), dna(90, 32)
    Document.new_sequence("pa", a, True).write_genbank(str(tmp_path / "a.gb"), None)
    Document.new_sequence("pb", b, False).write_genbank(str(tmp_path / "b.gb"), None)
    out = tmp_path / "all.gb"
    res = answer(capsys, "merge", tmp_path / "a.gb", tmp_path / "b.gb", tmp_path / "a.gb", "--out", out)
    import multigb
    assert [(r["name"], r["length"], r["circular"]) for r in res["records"]] == [("pa", 120, True), ("pb", 90, False), ("pa_2", 120, True)] and res["warnings"]
    assert [r["name"] for r in res["records"]] == multigb.new_names(["pa", "pb", "pa"])   # (Import as New Chromosome's names)
    assert answer(capsys, "region", f"{out}#pb", 1, 90)["sequence"] == b and answer(capsys, "region", f"{out}#pa_2", 1, 120)["sequence"] == a   # round trip
    assert "already exists" in run(capsys, "merge", tmp_path / "a.gb", tmp_path / "b.gb", "--out", out)[2]
    # --names sets them all (one each), tidied as the dialog tidies a name typed in (a space would break the LOCUS line); two the same are refused
    Document.new_sequence("pa", b, False).write_genbank(str(tmp_path / "other.gb"), None)
    named = answer(capsys, "merge", tmp_path / "a.gb", tmp_path / "other.gb", "--names", "x,y", "--out", tmp_path / "named.gb")
    assert [r["name"] for r in named["records"]] == ["x", "y"] and named["warnings"] == []
    spaced = answer(capsys, "merge", tmp_path / "a.gb", tmp_path / "other.gb", "--names", "my x,y", "--out", tmp_path / "spaced.gb")
    assert [r["name"] for r in spaced["records"]] == ["my_x", "y"] and len(spaced["warnings"]) == 1 and answer(capsys, "region", f"{tmp_path / 'spaced.gb'}#my_x", 1, 5)["sequence"] == a[:5]
    code, _, err = run(capsys, "merge", tmp_path / "a.gb", tmp_path / "other.gb", "--names", "x,x", "--out", tmp_path / "twice.gb")
    assert code == 1 and "Two sequences are named x" in err and not (tmp_path / "twice.gb").exists()
    # a .dna file's primers are kept as primer_bind features, as Import as New Chromosome writes them (editor.file_primer_features)
    from sample_files import DNA_FILE
    answer(capsys, "merge", DNA_FILE, tmp_path / "a.gb", "--out", tmp_path / "dna.gb")
    want = editor.file_primer_features(Document(str(DNA_FILE)))
    assert len(want) == 15 and sum(f.kind == "primer_bind" for f in multigb.read_record(tmp_path / "dna.gb", "pFG051_Chlor").features()) == len(want)
    assert "one name each" in run(capsys, "merge", tmp_path / "a.gb", tmp_path / "other.gb", "--names", "x", "--out", tmp_path / "bad.gb")[2]
    assert "two or more" in run(capsys, "merge", tmp_path / "a.gb", "--out", tmp_path / "x.gb")[2]
    # a record picked with FILE#NAME; a .fasta name writes only the bases and says so
    fa = answer(capsys, "merge", f"{out}#pb", tmp_path / "a.gb", "--out", tmp_path / "two.fasta")
    assert [r["name"] for r in fa["records"]] == ["pb", "pa"] and any("FASTA keeps only the bases" in w for w in fa["warnings"])
    assert (tmp_path / "two.fasta").read_text(encoding="utf-8").count(">") == 2 and answer(capsys, "region", f"{tmp_path / 'two.fasta'}#pa", 1, 5)["sequence"] == a[:5]


def test_14_28_circular_tools_give_the_same_answers_on_a_plasmid_turned_round_the_origin(tmp_path, capsys):
    """A circle turned by k bases is the same molecule. With a restriction site, a guide, a repeat and a CDS each made to cross the origin in
    turn, sites, guides, repeats, DNA and protein search, feature, region, pcr and kld find the same things as on the unturned plasmid."""
    guide = "GACTCGTACGTAGCATCGAT"
    rep, cds = dna(30, 41), "ATGGCTAAAGACGCTCATCATCACTTTGAAGCGGGTAATTGGCATTTAACCTAGGGTTAA"[:57] + "TAA"
    n = 900
    gb, seq = planted(tmp_path, (299, "GAATTC"), (99, guide + "TGG"), (49, rep), (599, rep), (699, cds), n=n)
    doc = Document(str(gb))
    doc.add_features([("CDS", "700..759", [("label", "wrapCDS")])])
    doc.write_genbank(str(gb), None)
    pcr_table, kld_table, codon_table = tmp_path / "p.csv", tmp_path / "k.csv", tmp_path / "c.csv"
    codon_table.write_text("id,feature" + chr(10) + "c,wrapCDS" + chr(10), encoding="utf-8")
    usage = ROOT / "app" / "agent" / "examples" / "codon_usage_ecoli.csv"
    pcr_table.write_text("id,target" + chr(10) + "w,wrapCDS" + chr(10), encoding="utf-8")
    kld_table.write_text("id,mutation" + chr(10) + "m,wrapCDS:p.Ala2Gly" + chr(10), encoding="utf-8")

    def signature(path, k):
        back = lambda p: (p - 1 + k) % n + 1   # (a position on the turned plasmid, on the original)
        sites = sorted(back(h["start"]) for e in answer(capsys, "sites", path, "--enzymes", "EcoRI")["enzymes"] for h in e["sites"])
        guides = [(g["guide"], g["strand"]) for g in answer(capsys, "guides", path, "--no-genome", "--top", 5000)["guides"] if g["guide"] == guide]
        reps = [(r["kind"], r["length"]) for r in answer(capsys, "repeats", path, "--min-len", 25)["repeats"]]
        found = sorted(back(h["start"]) for h in answer(capsys, "search", path, "GAATTC")["hits"])
        prot = [back(h["start"]) for h in answer(capsys, "search", path, "MAKDAHHHF", "--protein")["hits"] if h["kind"] == "protein"]
        feat = answer(capsys, "feature", path, "wrapCDS")
        row = json.loads(run(capsys, "pcr", "check", path, pcr_table)[1])["rows"][0]["pairs"][0]
        kld = json.loads(run(capsys, "kld", "check", path, kld_table)[1])["rows"][0]
        codon = json.loads(run(capsys, "codon", "check", path, codon_table, "--usage", usage)[1])["rows"][0]
        return (sites, guides, reps, found, prot, feat["length"], feat["protein"]["sequence"], row["product_size"], row["fwd"]["sequence"], kld["hgvs_protein"], kld["effect"],
                codon["codons_changed"], codon["sequence"])

    base = signature(gb, 0)
    assert 300 in base[0] and base[1] == [(guide, 1)] and [r[0] for r in base[2]] == ["direct"] and 30 <= base[2][0][1] <= 32 and base[4] == [700] and base[9] == "p.(Ala2Gly)"
    for k in (302, 110, 64, 614, 720):   # the site, the guide, each copy of the repeat, the CDS: the origin falls inside it
        turned = Document(str(gb))
        turned.rotate(k)
        path = tmp_path / f"turned{k}.gb"
        turned.write_genbank(str(path), None)
        assert signature(path, k) == base, k
    # a region through the origin, in both commands that take one
    turned = tmp_path / "turned720.gb"
    start = (700 - 1 - 720) % n + 1
    assert answer(capsys, "region", turned, start, start + 59 - n)["sequence"] == cds
    assert answer(capsys, "inspect", turned)["features"][0]["crosses_origin"] is True
    wrapped = [c for c in answer(capsys, "checkup", turned, "--no-predict", "--no-library")["cds"] if c["cds"] == "wrapCDS"][0]   # (the checkup says where a CDS across the origin is)
    assert (wrapped["start"], wrapped["end"], wrapped["crosses_origin"]) == (start, start + 59 - n, True)
    # a residue split by the origin is read across it: the same protein change as on the unturned plasmid, on the two bases either side
    kld_table.write_text("id,mutation" + chr(10) + "m,wrapCDS:p.His8Ala" + chr(10), encoding="utf-8")
    whole = json.loads(run(capsys, "kld", "check", gb, kld_table)[1])["rows"][0]
    for k in (721, 722):   # the origin after the first base of the codon, then after the second
        split = Document(str(gb))
        split.rotate(k)
        split.write_genbank(str(tmp_path / "split.gb"), None)
        row = json.loads(run(capsys, "kld", "check", tmp_path / "split.gb", kld_table)[1])["rows"][0]
        assert (row["hgvs_protein"], row["effect"]) == (whole["hgvs_protein"], whole["effect"]) == ("p.(His8Ala)", "missense"), k
    # the recoded plasmid keeps the protein, the gene's place and every base outside it
    answer(capsys, "codon", "run", turned, codon_table, "--usage", usage, "--out", tmp_path / "recoded")
    before, after = Document(str(turned)), Document(str(tmp_path / "recoded" / "c.gb"))
    cds_places = set(range(880, 901)) | set(range(1, 40))
    changed = [i + 1 for i in range(n) if before.sequence(i, i + 1) != after.sequence(i, i + 1)]
    assert changed and set(changed) <= cds_places
    assert answer(capsys, "feature", tmp_path / "recoded" / "c.gb", "wrapCDS")["protein"]["sequence"] == answer(capsys, "feature", turned, "wrapCDS")["protein"]["sequence"]


def test_14_29_a_limit_that_is_reached_is_always_a_warning(tmp_path, capsys, monkeypatch):
    """A list cut short, a search stopped or a query not read in full is never silent: each says so in `warnings`, in every command."""
    import ncbi
    import search
    gb, seq = planted(tmp_path, (20, "GAATTC"), (60, "GAATTC"), (120, dna(30, 9)), (220, dna(30, 9)), (160, dna(30, 10)), (260, dna(30, 10)))
    assert any("Only the best 1 of the" in w for w in answer(capsys, "guides", gb, "--no-genome", "--top", 1)["warnings"])
    (tmp_path / "n").mkdir()
    holes, _ = planted(tmp_path / "n", (150, "NNNN"), n=400)   # (bases that are N: no guide over them)
    assert any("4 bases are N" in w for w in answer(capsys, "guides", holes, "--no-genome")["warnings"])
    monkeypatch.setattr(search, "MAX_HITS", 1)
    assert any("stopped at" in w for w in answer(capsys, "search", gb, "GAATTC")["warnings"])
    monkeypatch.setattr(repeats, "MAX_REPEATS", 1)
    assert any("only the longest 1 of" in w for w in answer(capsys, "repeats", gb, "--min-len", "20")["warnings"])
    monkeypatch.setattr(local_align, "MAX_HITS", 1)
    assert any("Only 1 pieces are listed" in w for w in answer(capsys, "align", gb, seq[10:40] + seq[100:130])["warnings"])
    asked = fake_ncbi(monkeypatch, tmp_path)
    plain = ncbi.fetch
    monkeypatch.setattr(ncbi, "fetch", lambda url, timeout=60: plain(url).replace('"idlist"', '"count": "40", "idlist"') if "esearch" in url else plain(url))
    words = answer(capsys, "ncbi", "search", "pUC19", "--limit", 1)["warnings"]
    assert any("40 matches; only the first 1 are shown" in w for w in words) and asked


def test_14_30_variants_command_sees_changes_on_both_sides_of_the_origin_and_apply_writes_them(tmp_path, capsys):
    """Reads of a circular plasmid that run over the origin are mapped as two pieces (one clipped at each end of the reference): SNPs at bases 1, 5 and
    the last base are found with their full depth and written by --apply, the clips at the ends are not reported as breaks, and a deletion across the origin
    is called as one deletion through the origin."""
    from bam_files import read, write_bam
    n = 600
    gb, ref = planted(tmp_path, n=n)
    other = lambda p: "A" if ref[p - 1] != "A" else "C"

    def reads_of(sample, first=0):
        """Reads of 100 bases every 10 along the circle `sample` (whose base 0 is reference base `first`); one over its end is two pieces."""
        m, out = len(sample), []
        for i, s in enumerate(range(0, len(sample), 10)):
            seq, a = (sample + sample)[s:s + 100], min(100, m - s)
            if s + 100 <= m:
                out.append(read(f"r{i}", first + s, [(100, "M")], seq))
            else:
                out += [read(f"r{i}", first + s, [(a, "M"), (100 - a, "S")], seq), read(f"r{i}", first, [(a, "S"), (100 - a, "M")], seq, flag=2048)]
        return out

    snps = {1: other(1), 5: other(5), n: other(n)}
    sample = "".join(snps.get(p, c) for p, c in enumerate(ref, 1))
    bam = tmp_path / "s.bam"
    write_bam(bam, [("p", n)], reads_of(sample))
    fixed = tmp_path / "fixed.gb"
    res = answer(capsys, "variants", gb, bam, "--min-depth", 3, "--apply", fixed)
    assert [(v["position"], v["kind"], v["alternative"], v["reads"], v["depth"], v["level"]) for v in res["variants"]] == \
           [(p, "snp", snps[p], 10, 10, "consensus") for p in (1, 5, n)]
    corrected = Document(str(fixed))
    assert corrected.sequence(0, None) == sample and corrected.circular
    # 80 bases deleted across the origin (reference bases 561..600 and 1..40): one deletion, not two breaks and a gap, and --apply writes it
    deleted = ref[40:560]
    write_bam(bam.with_name("d.bam"), [("p", n)], reads_of(deleted, first=40))
    cut = tmp_path / "cut.gb"
    found = answer(capsys, "variants", gb, bam.with_name("d.bam"), "--min-depth", 3, "--apply", cut)["variants"]
    assert [(v["position"], v["kind"], len(v["reference"]), v["level"]) for v in found] == [(561, "del", 80, "consensus")] and "through the origin" in found[0]["change"]
    assert Document(str(cut)).sequence(0, None) == deleted
    # reads hard-clipped at the origin hold no bases to compare with the circle: reported at the start, with that said (never dropped)
    hard = [r if not r["flag"] else read(r["name"], 0, [(r["cigar"][0][0], "H"), r["cigar"][1]], r["seq"][r["cigar"][0][0]:], flag=2048) for r in reads_of(ref)]
    write_bam(bam.with_name("h.bam"), [("p", n)], hard)
    notes = answer(capsys, "variants", gb, bam.with_name("h.bam"), "--min-depth", 3)["variants"]
    assert [(v["position"], v["kind"]) for v in notes] == [(1, "clip")] and "could not be checked" in notes[0]["change"]


def test_14_45_inspect_on_a_file_of_several_records_answers_each_in_turn_as_the_map_list_orders_them(tmp_path, capsys):
    import records_list
    fa = tmp_path / "genome.fa"
    fa.write_text(">chr10\nACGTACGTAC\n>chr2\nACGTAC\n>chrUn_KI270302v1\nAC\n", encoding="utf-8")
    got = answer(capsys, "inspect", fa)
    rows = [("chr10", 10), ("chr2", 6), ("chrUn_KI270302v1", 2)]
    lines = [x for x in records_list.arranged(rows, "file", other_open=True, collapse_above=3) if x[0] == "rec"]
    assert [(r["name"], r["length"], r["placed"], r["order"]) for r in got["records"]] == [(x[1], x[2], x[3], i + 1) for i, x in enumerate(lines)]
    assert got["records"][0]["features"] == [] and [r["placed"] for r in got["records"]] == [True, True, False], "the window's grouping, features empty for a FASTA"
    one = answer(capsys, "inspect", f"{fa}#chr2")   # FILE#NAME: the usual flat answer for one record
    assert one["name"] == "chr2" and one["length"] == 6 and "records" not in one
    gb = tmp_path / "two.gb"   # a multi-record GenBank: each record in the shape of a single `inspect`
    Document.new_sequence("p_one", dna(60, 3), True).write_genbank(str(tmp_path / "one.gb"), None)
    Document.new_sequence("p_two", dna(40, 4), False).write_genbank(str(tmp_path / "two1.gb"), None)
    gb.write_text("".join((tmp_path / n).read_text(encoding="utf-8").rstrip("\n") + "\n" for n in ("one.gb", "two1.gb")), encoding="utf-8")
    both = answer(capsys, "inspect", gb)["records"]
    assert [(r["name"], r["length"], r["circular"]) for r in both] == [("p_one", 60, True), ("p_two", 40, False)] and "features" in both[0]


# ---- structure and match: the 3D structure window and Match to UniProt, against canned replies of the services --------------------------

CODONS = {"M": "ATG", "A": "GCT", "E": "GAA", "K": "AAA", "F": "TTT", "G": "GGT", "L": "CTG", "S": "TCT", "T": "ACC", "W": "TGG", "R": "CGT", "D": "GAT", "V": "GTT"}


def coding(protein):
    """DNA that translates to `protein` (a "*" in it is a stop) and then stops."""
    return "".join("TAA" if a == "*" else CODONS[a] for a in protein) + "TAA"


def protein_plasmid(tmp_path, proteins, organism="Escherichia coli", linked=(), name="prot.gb"):
    """(path, Document) of a circular plasmid with one forward CDS per (label, protein), 30 bp apart, and a source feature naming `organism`;
    the labels in `linked` carry a UniProt db_xref already."""
    seq, features = "", []
    for label, protein in proteins:
        seq += dna(30, len(seq))
        qualifiers = [("label", label)] + ([("db_xref", "UniProtKB/Swiss-Prot:P00000")] if label in linked else [])
        features.append(("CDS", f"{len(seq) + 1}..{len(seq) + len(protein) * 3 + 3}", qualifiers))
        seq += coding(protein)
    doc = Document.new_sequence("prot", seq + dna(30, 99), True)
    doc.add_features([("source", f"1..{doc.length}", [("organism", organism)])] + features)
    doc.write_genbank(str(tmp_path / name), None)
    return tmp_path / name, Document(str(tmp_path / name))


def pdb_text(b):
    """Three alpha carbons with the B-factor `b` (pLDDT in a prediction)."""
    return "".join(f"ATOM  {i:5d}  CA  ALA A{i:4d}      11.000  12.000  13.000  1.00{b:6.2f}           C  \n" for i in range(1, 4))


def hsp(identity, start, end, evalue, bits):
    """One alignment of a BLAST hit, as EMBL-EBI's JSON answer holds it (`identity`: percent of the aligned positions)."""
    return {"hsp_num": 1, "hsp_bit_score": bits, "hsp_expect": evalue, "hsp_identity": identity, "hsp_query_from": start, "hsp_query_to": end, "hsp_align_len": end - start + 1}


# (accession, UniProt's protein name, organism, [alignments]) of a BLAST hit: unsorted on purpose (the order of the answer is not trusted)
GENERIC_HITS = [("Q00002", "Beta-lactamase SHV-1", "Klebsiella pneumoniae", [hsp(83.3, 1, 36, 2e-8, 40.0)]),
                ("P00001", "beta-lactamase_TEM", "Escherichia coli", [hsp(94.4, 1, 36, 4e-20, 80.5)]),
                ("O00003", "Uncharacterized protein", "Bacillus subtilis", [hsp(83.3, 1, 12, 1e-3, 22.0), hsp(75.0, 20, 31, 5e-3, 20.0)])]


GENERIC_ENTRY = ("MAEKFGLSTWRDVKLSEAGFMKRTLWSDVAEGKLMR", [("Domain", "Test domain", 3, 12)], [("PF00001", "Test Pfam domain", "domain", "IPR000001", [(5, 20)])])


class Services:
    """Canned UniProt, PDB, AlphaFold DB and ESM Atlas in place of `structure.fetch`, the one network call of both commands; `calls` lists
    the addresses asked. `entries`: {protein: [(accession, organism, reviewed)]}: the active UniProtKB entries of the protein's UniParc
    record (an empty list: a record with no active entry); a protein that is not in it is unknown to UniParc. None: every protein has
    the one reviewed entry P0TEST1. `protein`: what the PDB entry 1ABC holds. `entry_of`: {accession: (the entry's sequence, its UniProt features
    [(type, description, start, end)], its InterPro results [(accession, name, type, integrated, [(start, end)])])} for the domains; an accession
    that is not in it has the generic entry GENERIC_ENTRY, `None` an accession UniProt does not know. `down`: every call fails."""

    def __init__(self, monkeypatch, entries=None, protein="", down=False, entry_of=None, similar=None):
        import domains
        import structure
        import uniprot_match
        self.entries, self.protein, self.down, self.calls, self.entry_of = entries, protein, down, [], entry_of or {}
        self.similar, self.sent, self.requests = similar, [], {}
        self.by_md5 = {uniprot_match.checksum(p): e for p, e in (entries or {}).items()}
        monkeypatch.setattr(structure, "fetch", self)
        monkeypatch.setattr(uniprot_match.time, "sleep", lambda s: None)
        for f in [*structure.cache_dir().iterdir(), *domains.cache_dir().iterdir()]:   # (an answer kept by an earlier run would answer without the network)
            f.unlink()

    def record(self, upi):
        """The entries of a UniParc record (its identifier is UPI and the first 8 characters of the checksum)."""
        if self.entries is None:
            return [("P0TEST1", "Escherichia coli", True)]
        return next(e for md5, e in self.by_md5.items() if md5[:8] == upi[3:])

    def __call__(self, url, data=None, headers=None, timeout=30):
        import structure
        self.calls.append(url)
        if self.down:
            raise structure.StructureError("rest.uniprot.org answered 503 Service Unavailable.")
        if "rest.uniprot.org/uniparc" in url:
            md5 = re.search(r"checksum:([0-9A-F]{32})", url).group(1)
            known = self.entries is None or md5 in self.by_md5
            return json.dumps({"results": [{"uniParcId": f"UPI{md5[:8]}"}] if known else []}).encode()
        if re.search(r"rest\.uniprot\.org/uniprotkb/\w+\.json", url):   # one entry, for its domains
            acc = re.search(r"uniprotkb/(\w+)\.json", url).group(1)
            reference, features, _ = self.entry_of.get(acc, GENERIC_ENTRY) or (None, None, None)
            if reference is None:
                raise structure.StructureError("rest.uniprot.org answered 400 Bad Request.")
            return json.dumps({"primaryAccession": acc, "uniProtkbId": f"{acc}_TEST", "sequence": {"value": reference, "length": len(reference)},
                               "features": [{"type": t, "description": d, "location": {"start": {"value": s, "modifier": "EXACT"}, "end": {"value": e, "modifier": "EXACT"}}}
                                            for t, d, s, e in features]}).encode()
        if "ebi.ac.uk/interpro/api/entry/pfam/protein/uniprot/" in url:
            acc = url.split("/uniprot/")[1].split("?")[0]
            results = (self.entry_of.get(acc, GENERIC_ENTRY) or (0, 0, []))[2]
            return json.dumps({"count": len(results), "results": [
                {"metadata": {"accession": a, "name": n, "type": t, "integrated": i, "source_database": "pfam"},
                 "proteins": [{"accession": acc.lower(), "entry_protein_locations": [{"fragments": [{"start": s, "end": e, "dc-status": "CONTINUOUS"} for s, e in frags]}]}]}
                for a, n, t, i, frags in results]}).encode() if results else b""   # (InterPro answers nothing, not an empty list, for a protein with no Pfam entry)
        if "rest.uniprot.org/uniprotkb" in url:
            rows = [e for e in self.record(re.search(r"uniparc:(UPI\w+)", url).group(1)) if e[2] or "reviewed:true" not in url]
            return json.dumps({"results": [self.row(*e) for e in rows]}).encode()
        if "alphafold.ebi.ac.uk/api" in url:
            return json.dumps([{"modelEntityId": f"AF-{url.rsplit('/', 1)[1]}-F1", "globalMetricValue": 91.5, "uniprotDescription": "Test protein",
                                "pdbUrl": "https://alphafold.ebi.ac.uk/files/model.pdb"}]).encode()
        if url.endswith("model.pdb"):
            return pdb_text(91.5).encode()
        if "search.rcsb.org" in url:
            return json.dumps({"result_set": [{"identifier": "1ABC_1", "score": 1.0}], "total_count": 1}).encode()
        if "data.rcsb.org/graphql" in url:
            entity = {"entity_poly": {"pdbx_seq_one_letter_code_can": self.protein}, "rcsb_entity_source_organism": [{"ncbi_scientific_name": "Crambe hispanica"}],
                      "rcsb_polymer_entity_container_identifiers": {"auth_asym_ids": ["A"]}}
            entry = {"rcsb_id": "1ABC", "struct": {"title": "Crambin"}, "exptl": [{"method": "X-RAY DIFFRACTION"}], "rcsb_entry_info": {"resolution_combined": [1.5]}}
            return json.dumps({"data": {"entries": [{**entry, "polymer_entities": [entity]}], "polymer_entities": []}}
                              if "entity_poly" in json.loads(data)["query"] else {"data": {"entries": [entry], "polymer_entities": [{"rcsb_id": "1ABC_1", **entity}]}}).encode()
        if "files.rcsb.org" in url:
            return pdb_text(12.0).encode()
        if "esmatlas" in url:
            return pdb_text(0.5).encode()
        if "www.ebi.ac.uk/Tools/services/rest/ncbiblast/" in url:
            return self.blast(url, data)
        raise AssertionError(url)

    def blast(self, url, data):
        """Canned EMBL-EBI BLAST (`similar`: {protein: [hit as GENERIC_HITS]}, a protein not in it has no hits; None: GENERIC_HITS for every protein): a
        submission gives a job id, the first question answers RUNNING and the next FINISHED, and the results are the JSON of the hits of the protein sent.
        `sent`: the fields of every submission."""
        from urllib.parse import parse_qsl
        path = url.split("/ncbiblast/", 1)[1]
        if path == "run":
            fields = dict(parse_qsl(data.decode()))
            if data is None or fields["database"] != "uniprotkb_swissprot" or fields["program"] != "blastp":
                raise AssertionError(url)
            self.sent.append(fields)
            job = f"ncbiblast-R{len(self.requests)}"
            self.requests[job] = {"protein": fields["sequence"], "asked": 0}
            return job.encode()
        kind, job = path.split("/")[:2]
        request = self.requests[job]
        if kind == "status":
            request["asked"] += 1
            return b"RUNNING" if request["asked"] == 1 else b"FINISHED"
        hits = GENERIC_HITS if self.similar is None else self.similar.get(request["protein"], [])
        return json.dumps({"query_len": len(request["protein"]), "hits": [
            {"hit_num": i, "hit_acc": acc, "hit_id": f"{acc}_TEST", "hit_desc": f"{name} OS={organism} OX=1 GN=bla PE=1 SV=1", "hit_uni_de": name, "hit_os": organism,
             "hit_uni_os": organism, "hit_uni_gn": "bla", "hit_len": 286, "hit_hsps": hsps} for i, (acc, name, organism, hsps) in enumerate(hits, 1)]}).encode()

    @staticmethod
    def row(accession, organism, reviewed):
        names = {"recommendedName": {"fullName": {"value": "Test protein"}}} if reviewed else {"submissionNames": [{"fullName": {"value": "Test protein"}}]}
        return {"entryType": "UniProtKB reviewed (Swiss-Prot)" if reviewed else "UniProtKB unreviewed (TrEMBL)", "primaryAccession": accession,
                "uniProtkbId": f"{accession}_TEST", "organism": {"scientificName": organism}, "proteinDescription": names,
                "genes": [{"geneName": {"value": "tst"}}], "sequence": {"length": 6}}


def test_14_48_match_command_gives_the_entries_and_choices_of_match_to_uniprot(tmp_path, capsys, monkeypatch):
    """`match` runs the lookup the Protein view's button runs (uniprot_match, on canned UniParc and UniProtKB replies): one entry, the reviewed entry among
    several, the file's organism as tie-break, a list left to choose when still ambiguous, no match, an obsolete record, a CDS that already has a UniProt
    cross-reference, an internal stop; --pick resolves a list, --write saves a new file and never overwrites; only checksums are sent."""
    import structure
    import uniprot_match as um
    proteins = {"solo": "MAEKFG", "reviewed": "MLSTWR", "tie": "MDVKLS", "amb": "MWRDVT", "none": "MTSLKE", "old": "MRRDDV", "linked": "MGGLLS", "stopped": "M*K"}
    entries = {proteins["solo"]: [("Q1", "Klebsiella pneumoniae", False)],
               proteins["reviewed"]: [("Q2", "Salmonella typhi", False), ("P2", "Bacillus subtilis", True)],
               proteins["tie"]: [("P3", "Salmonella typhi", True), ("P4", "Escherichia coli (strain K12)", True), ("Q4", "Escherichia coli", False)],
               proteins["amb"]: [("Q5", "Klebsiella pneumoniae", False), ("P5", "Bacillus subtilis", True), ("P6", "Salmonella typhi", True)],
               proteins["old"]: []}
    gb, doc = protein_plasmid(tmp_path, list(proteins.items()), linked=("linked",))
    net = Services(monkeypatch, entries)
    got = answer(capsys, "match", gb, "--all")
    by = {r["cds"]: r for r in got["cds"]}
    assert [(k, r["status"]) for k, r in by.items()] == [("solo", "matched"), ("reviewed", "matched"), ("tie", "matched"), ("amb", "choose"), ("none", "no_exact_match"),
                                                          ("old", "obsolete"), ("linked", "skipped"), ("stopped", "skipped")]
    assert [(by[k]["accession"], by[k]["reviewed"]) for k in ("solo", "reviewed", "tie")] == [("Q1", False), ("P2", True), ("P4", True)]
    assert [c["accession"] for c in by["amb"]["candidates"]] == ["P5", "P6"], "reviewed entries only, Bacillus before Salmonella (by accession)"
    assert "P0000" in by["linked"]["reason"] and "internal stop" in by["stopped"]["reason"] and "known to UniParc" in by["old"]["reason"]
    assert any("amb" in w and "--pick" in w for w in got["warnings"]) and got["summary"] == um.summary([um.Match("matched")] * 3 + [um.Match("choose"), um.Match("none"), um.Match("obsolete"),
                                                                                                    um.Match("skipped"), um.Match("linked")])
    # the same answers as the lookup the window runs
    items = um.targets(doc, [f for f in doc.features() if f.kind == "CDS"])
    direct = um.run(items, um.source_organism(doc))
    assert [(m.status, m.entry.accession if m.entry else None) for m in direct] == [("matched", "Q1"), ("matched", "P2"), ("matched", "P4"), ("choose", None), ("none", None),
                                                                                    ("obsolete", None), ("linked", None), ("skipped", None)]
    assert all(u.startswith("https://rest.uniprot.org/") for u in net.calls) and not any(p in u for u in net.calls for p in proteins.values() if len(p) > 3), "only checksums are sent"
    assert "MD5" in got["settings"]["match"]["sends"]["value"] and "not the sequence" in got["settings"]["match"]["sends"]["value"]
    before = Path(gb).read_bytes()
    # --pick resolves the list; a pick that is not listed, or that is not needed, is said
    picked = answer(capsys, "match", gb, "--cds", "amb", "--pick", "p6")
    assert picked["cds"][0]["status"] == "matched" and picked["cds"][0]["accession"] == "P6" and picked["cds"][0]["db_xref"] == "UniProtKB/Swiss-Prot:P6"
    refused(capsys, "P5, P6", "match", gb, "--cds", "amb", "--pick", "Q5")
    assert any("--pick ignored" in w for w in answer(capsys, "match", gb, "--cds", "solo", "--pick", "Q1")["warnings"])
    # --write: a new file with the matched accessions; the old cross-reference and the input are untouched, and nothing is overwritten
    new = tmp_path / "matched.gb"
    written = answer(capsys, "match", gb, "--all", "--write", new)
    assert written["written"] == {"file": str(new), "stored": 3}
    stored = {f.label: structure.accession_of(f.qualifiers) for f in Document(str(new)).features() if f.kind == "CDS"}
    assert stored == {"solo": "Q1", "reviewed": "P2", "tie": "P4", "amb": "", "none": "", "old": "", "linked": "P00000", "stopped": ""}
    assert [q[1] for f in Document(str(new)).features() if f.label == "reviewed" for q in f.qualifiers if q[0] == "db_xref"] == ["UniProtKB/Swiss-Prot:P2"]
    assert Path(gb).read_bytes() == before
    asked = len(net.calls)
    code, out, err = run(capsys, "match", gb, "--all", "--write", new)
    assert code == 1 and "already exists" in err and len(net.calls) == asked, "refused before the network is used"
    nothing = tmp_path / "nothing.gb"
    only = answer(capsys, "match", gb, "--cds", "none", "--write", nothing)
    assert not nothing.exists() and any("no file was written" in w for w in only["warnings"])
    # mistakes are one line, and a service that fails stores nothing
    for argv, words in (((gb,), "--cds NAME"), ((gb, "--cds", "solo", "--all"), "--cds NAME"), ((gb, "--all", "--pick", "Q1"), "give --cds too"),
                        ((gb, "--cds", "nope"), "No feature called"), ((gb, "--cds", "#0"), "not a CDS")):
        refused(capsys, words, "match", *argv)
    Services(monkeypatch, entries, down=True)
    broken = tmp_path / "broken.gb"
    code, out, err = run(capsys, "match", gb, "--all", "--write", broken)
    assert code == 1 and "UniProt could not be searched" in err and "Nothing was stored" in err and not broken.exists()


def test_14_49_structure_command_gets_the_structure_the_window_gets_and_shares_its_cache(tmp_path, capsys, monkeypatch):
    """`structure` gets what the 3D structure window gets (structure.get / for_code, on canned AlphaFold DB, PDB and ESM Atlas replies): the PDB file in a folder
    and the window's info fields; a cache shared with the window (the second run asks nothing), a UniProt accession from the file or given, a PDB code,
    the ESMFold size limit, and what is sent."""
    import structure
    small = "MAEKFGLSTWRDVKLSEAGFMKRTLWSDVAEGKLMR"
    gb, doc = protein_plasmid(tmp_path, [("small", small), ("tagged", small), ("big", "M" + "A" * 400)])
    chain = small                       # (the Protein view's chain: the amino acids up to the first stop)
    net = Services(monkeypatch, protein=small)
    # ESMFold: the prediction, its pLDDT on 0-100, the file in the folder, and the same structure as the window's call
    got = answer(capsys, "structure", gb, "--cds", "small", "--source", "esmfold", "--out", tmp_path / "o1")
    assert (got["source"], got["from_cache"], got["amino_acids"], got["mean_plddt"]) == ("ESMFold", False, len(small), 50.0) and got["info"]["Mean pLDDT"] == "50.0"
    assert (tmp_path / "o1" / "small.pdb").read_text() == structure.get(chain, "ESMFold").pdb and got["file"] == str(tmp_path / "o1" / "small.pdb")
    assert got["bytes"] == (tmp_path / "o1" / "small.pdb").stat().st_size and "esmatlas" in got["settings"]["structure"]["sends"]["value"]
    asked = len(net.calls)
    again = answer(capsys, "structure", gb, "--cds", "small", "--source", "esmfold", "--out", tmp_path / "o2")
    assert again["from_cache"] is True and len(net.calls) == asked, "the cache the window fills answers without the network"
    # auto: for each source in turn the cache, then the source: AlphaFold DB by accession, then the PDB, then ESMFold
    net = Services(monkeypatch, protein=small)
    af = answer(capsys, "structure", gb, "--cds", "small", "--accession", "p12345", "--out", tmp_path / "o4")
    assert af["source"] == "AlphaFold DB" and af["info"]["UniProt"] == "P12345" and af["info"]["Link"] == "https://alphafold.ebi.ac.uk/entry/P12345" and af["mean_plddt"] == 91.5
    assert af["settings"]["structure"]["accession"] == {"value": "p12345", "source": "command line"} and net.calls[0].endswith("/P12345"), "the accession is the first thing asked"
    assert (tmp_path / "o4" / "small.pdb").read_text() == structure.get(chain, "AlphaFold DB", "p12345").pdb
    asked = len(net.calls)
    assert answer(capsys, "structure", gb, "--cds", "small", "--accession", "P12345", "--out", tmp_path / "o3")["from_cache"] is True and len(net.calls) == asked
    # the accession a UniProt db_xref holds on the CDS is used, as the Protein view hands it to the window
    doc.edit_features([(f.index, (f.kind, f.location, f.qualifiers + [("db_xref", "UniProtKB/Swiss-Prot:P69905")])) for f in doc.features() if f.label == "tagged"])
    doc.write_genbank(str(tmp_path / "tagged.gb"), None)
    net = Services(monkeypatch, protein=small)
    tagged = answer(capsys, "structure", tmp_path / "tagged.gb", "--cds", "tagged", "--out", tmp_path / "o5")
    assert tagged["info"]["UniProt"] == "P69905" and tagged["settings"]["structure"]["accession"] == {"value": "P69905", "source": "the CDS's db_xref"}
    # no accession: auto goes on to the PDB (the best entry of 90 % identity or more), whose entry is described as the window describes it
    net = Services(monkeypatch, protein=small)
    pdb = answer(capsys, "structure", gb, "--cds", "small", "--out", tmp_path / "o6")
    assert (pdb["source"], pdb["info"]["Entry"], pdb["info"]["Method"], pdb["info"]["Link"]) == ("PDB", "1ABC", "X-ray diffraction", "https://www.rcsb.org/structure/1ABC")
    assert "mean_plddt" not in pdb and "search.rcsb.org" in net.calls[0] and "RCSB PDB" in pdb["settings"]["structure"]["sends"]["value"]
    # a PDB code: that entry, with its identity and coverage against the protein; kept in the cache as the window keeps an entry it was shown
    net = Services(monkeypatch, protein=small)
    code1 = answer(capsys, "structure", gb, "--cds", "small", "--pdb", "1abc", "--out", tmp_path / "o7")
    assert (code1["info"]["Entry"], code1["info"]["Identity"], code1["info"]["Chain covers"], code1["info"]["Chains"]) == ("1ABC", "100%", "100% of the protein", "A")
    assert "only the PDB code" in code1["settings"]["structure"]["sends"]["value"]
    asked = len(net.calls)
    assert answer(capsys, "structure", gb, "--cds", "small", "--pdb", "1ABC", "--out", tmp_path / "o8")["from_cache"] is True and len(net.calls) == asked
    # the ESMFold limit is named, and a protein over it is never sent
    net = Services(monkeypatch)
    code, out, err = run(capsys, "structure", gb, "--cds", "big", "--source", "esmfold", "--out", tmp_path / "o9")
    assert code == 1 and out == "" and f"{structure.ESM_MAX} amino acids" in err and err.count("\n") == 1 and not net.calls and not (tmp_path / "o9" / "big.pdb").exists()
    # mistakes are one line each and reach no service
    for argv, words in (((gb, "--cds", "nope", "--out", tmp_path / "x"), "No feature called"), ((gb, "--cds", "#0", "--out", tmp_path / "x"), "not a CDS"),
                        ((gb, "--cds", "small", "--pdb", "1ABC", "--source", "pdb", "--out", tmp_path / "x"), "do not combine"),
                        ((gb, "--cds", "small", "--source", "alphafold", "--out", tmp_path / "x"), "needs a UniProt accession"),
                        ((gb, "--cds", "small", "--pdb", "ZZ", "--out", tmp_path / "x"), "not a PDB code"),
                        ((gb, "--cds", "small", "--source", "esmfold", "--out", tmp_path / "o1"), "already exists")):
        refused(capsys, words, "structure", *argv)
    assert not net.calls
    # every source down: one line, with what each said
    Services(monkeypatch, down=True)
    code, out, err = run(capsys, "structure", gb, "--cds", "small", "--out", tmp_path / "down")
    assert code == 1 and err.startswith("ERROR: No structure found.") and "ESMFold" in err and err.count("\n") == 1 and not (tmp_path / "down").exists()
    assert set(cli.parser()._subparsers._group_actions[0].choices["structure"]._option_string_actions["--source"].choices) == set(cli_tools.STRUCTURE_SOURCES)


def reverse_circle(tmp_path, protein, name="rev.gb", turn=40):
    """(path, the bases of each amino acid as a set of 0-based positions, per amino acid in order) of a circular plasmid with ONE CDS on the reverse strand
    that runs over the origin: the CDS lies at 30..(30 + 3 * len + 3) of a linear sequence, which is turned `turn` bases after its start (so the origin lies inside it)."""
    L = dna(30, 1) + mutation.reverse_complement(coding(protein)) + dna(30, 2)
    n, s0 = len(L), 30
    e0 = s0 + 3 * len(protein) + 3
    r = s0 + turn
    seq = L[r:] + L[:r]
    start = (s0 - r) % n   # 0-based start of the CDS in the turned sequence: its end lies past the origin
    doc = Document.new_sequence("rev", seq, True)
    doc.add_features([("CDS", f"complement(join({start + 1}..{n},1..{e0 - r}))", [("label", "rev")])])
    doc.write_genbank(str(tmp_path / name), None)
    # aa k (0-based) reads on L[e0 - 3 - 3k: e0 - 3k]: the first amino acid is at the high end of the CDS on the reverse strand, the stop codon at its low end
    return tmp_path / name, [{(p - r) % n for p in range(e0 - 3 - 3 * k, e0 - 3 * k)} for k in range(len(protein))], n


def runs_text(cells, n):
    """The GenBank location of a set of 0-based positions on a circle of n, by plain counting: runs of neighbours, joined across the origin."""
    cells = sorted(cells)
    runs = []
    for p in cells:
        if runs and runs[-1][1] == p:
            runs[-1][1] = p + 1
        else:
            runs.append([p, p + 1])
    if len(runs) > 1 and runs[0][0] == 0 and runs[-1][1] == n:   # one stretch over the origin: the end part first, then the start
        runs = [runs[-1]] + runs[:-1]
    text = ",".join(f"{a + 1}..{b}" for a, b in runs)
    return f"join({text})" if len(runs) > 1 else text


def test_14_50_domains_command_gives_the_domains_the_protein_view_gets_and_writes_them_as_features(tmp_path, capsys, monkeypatch):
    """`domains` fetches what Domains… fetches (domains.find, on canned UniProt and InterPro replies): the kept types only, Pfam families left out, the
    bars the Protein view draws (lanes) placed on the codons of a reverse-strand CDS over the origin, an entry that is not exactly the protein mapped
    residue by residue with a warning, the exact match first when the CDS has no accession, a cache of 30 days, and `--write`: a new file whose features
    are the domains again when it is opened, none written twice; only accessions and checksums are sent."""
    import domains
    import structure
    protein = "MAEKFGLSTWRDVKLSEAGFMKRTLWSDVAEGKLMR"
    gb, cells, n = reverse_circle(tmp_path, protein)
    entry = (protein, [("Signal", "", 1, 4), ("Domain", "Protein kinase", 3, 8), ("Region", "Disordered", 1, 30), ("Chain", "Test chain", 5, 30), ("Motif", "TADI", 30, 30),
                       ("Transmembrane", "Helical", 20, 30)],
             [("PF00001", "Test Pfam domain", "domain", "IPR000001", [(5, 20)]), ("PF99999", "Whole-protein family", "family", "IPR999999", [(1, 36)])])
    net = Services(monkeypatch, entry_of={"P12345": entry})
    got = answer(capsys, "domains", gb, "--cds", "rev", "--accession", "p12345")
    names = [(d["source"], d["type"], d["accession"], d["start"], d["end"]) for d in got["domains"]]
    assert sorted(names, key=lambda t: (t[3], -t[4])) == names, "in the order the Protein view lays them out"
    assert [(d["source"], d["type"], d["start"], d["end"]) for d in got["domains"]] == [
        ("UniProt", "signal peptide", 1, 4), ("UniProt", "domain", 3, 8), ("Pfam", "domain", 5, 20), ("UniProt", "transmembrane", 20, 30), ("UniProt", "motif", 30, 30)], \
        "region, chain and the family are left out"
    by = {(d["type"], d["accession"]): d for d in got["domains"]}
    assert by["domain", "P12345"]["name"] == "Protein kinase" and by["signal peptide", "P12345"]["name"] == "Signal peptide" and by["transmembrane", "P12345"]["name"] == "Transmembrane"
    assert by["domain", "PF00001"]["interpro"] == "IPR000001" and by["domain", "PF00001"]["name"] == "Test Pfam domain" and by["domain", "P12345"]["interpro"] is None
    assert [d["lane"] for d in got["domains"]] == [1, 2, 1, 2, 1], "overlapping domains are in different lanes: the Protein view's"
    # where each lies on the DNA: counted base by base on the reverse strand, over the origin
    for d in got["domains"]:
        assert d["location"] == f"complement({runs_text(set().union(*cells[d['start'] - 1:d['end']]), n)})", d
    assert any(d["location"].startswith("complement(join(") and f"..{n}," in d["location"] for d in got["domains"]), "one of them runs over the origin"
    assert got["amino_acids"] == len(protein) and got["identity"] == 1 and got["entry"] == "P12345_TEST" and got["from_cache"] is False and got["in_file"] == []
    # the same answers as the function the window calls, and what was sent
    found = domains.find(protein, "P12345", ["UniProt", "Pfam"])
    assert [(d.source, d.accession, d.start, d.end) for d in found.domains] == [(d["source"], d["accession"], d["start"], d["end"]) for d in got["domains"]]
    assert all(u.startswith(("https://rest.uniprot.org/", "https://www.ebi.ac.uk/interpro/")) and protein not in u for u in net.calls)
    assert len(net.calls) == 2 and "P12345" in got["settings"]["domains"]["sends"]["value"] and "not the sequence" in got["settings"]["domains"]["sends"]["value"]
    # the answers are kept: the second run asks nothing, an answer older than 30 days is asked again
    again = answer(capsys, "domains", gb, "--cds", "rev", "--accession", "P12345")
    assert again["from_cache"] is True and len(net.calls) == 2 and again["domains"] == got["domains"]
    real_now = domains.now
    monkeypatch.setattr(domains, "now", lambda: real_now() + 31 * 86400)
    answer(capsys, "domains", gb, "--cds", "rev", "--accession", "P12345")
    assert len(net.calls) == 4
    monkeypatch.setattr(domains, "now", real_now)
    # a source left out for the run only
    net = Services(monkeypatch, entry_of={"P12345": entry})
    uni = answer(capsys, "domains", gb, "--cds", "rev", "--accession", "P12345", "--no-pfam")
    assert {d["source"] for d in uni["domains"]} == {"UniProt"} and uni["settings"]["domains"]["pfam"] == {"value": False, "source": "command line"} and len(net.calls) == 1
    code, out, err = run(capsys, "domains", gb, "--cds", "rev", "--accession", "P12345", "--no-pfam", "--no-uniprot")
    assert code == 1 and "switched off" in err and err.count("\n") == 1
    # --write: a new file; the features are the domains when it is opened, and a second run finds them there and writes nothing
    new = tmp_path / "domains.gb"
    written = answer(capsys, "domains", gb, "--cds", "rev", "--accession", "P12345", "--write", new)
    assert written["written"] == {"file": str(new), "features": 5, "accession_stored": False}
    back = Document(str(new))
    marked = [f for f in back.features() if any(k == domains.DOMAIN_KEY for k, _ in f.qualifiers)]
    assert len(marked) == 5 and all(f.strand == -1 and f.kind == "misc_feature" for f in marked)
    (cds,) = [f for f in back.features() if f.kind == "CDS"]
    places = domains.places_of(back, cds)
    read = [domains.feature_domain(f, places, back.length, "rev") for f in marked]
    assert sorted((d.source, d.accession, d.start, d.end, d.written) for d in read) == sorted((d["source"], d["accession"], d["start"], d["end"], True) for d in got["domains"])
    second = answer(capsys, "domains", new, "--cds", "rev", "--accession", "P12345", "--write", tmp_path / "twice.gb")
    assert second["domains"] == [] and len(second["in_file"]) == 5 and any("already" in w for w in second["warnings"]) and not (tmp_path / "twice.gb").exists()
    # with no accession the exact match runs first, and the accession it finds goes into the file with the domains
    net = Services(monkeypatch, entry_of={"P0TEST1": entry})
    auto = answer(capsys, "domains", gb, "--cds", "rev", "--write", tmp_path / "auto.gb")
    assert auto["accession"] == "P0TEST1" and auto["settings"]["domains"]["accession"]["source"] == "exact match by checksum" and len(auto["domains"]) == 5
    assert auto["written"]["accession_stored"] is True and structure.accession_of([f for f in Document(str(tmp_path / "auto.gb")).features() if f.kind == "CDS"][0].qualifiers) == "P0TEST1"
    assert net.calls[0].startswith("https://rest.uniprot.org/uniparc/") and protein not in "".join(net.calls) and "MD5" in auto["settings"]["domains"]["sends"]["value"]
    # ... an ambiguous match gives no domains until an accession is given
    net = Services(monkeypatch, {protein: [("P1", "Bacillus subtilis", True), ("P2", "Salmonella typhi", True)]})
    amb = answer(capsys, "domains", gb, "--cds", "rev")
    assert amb["domains"] == [] and amb["accession"] is None and any("--accession" in w and "no domains" in w for w in amb["warnings"]) and len(net.calls) == 2
    # an entry that is not exactly the protein: mapped where the sequences line up, with its identity said
    other = protein[:2] + "WW" + protein[2:]   # two residues more after the second: every position after it moves up by two
    net = Services(monkeypatch, entry_of={"Q55555": (other, [("Domain", "Shifted", 5, 10), ("Domain", "Inside the insertion", 3, 4)], [])})
    shifted = answer(capsys, "domains", gb, "--cds", "rev", "--accession", "Q55555")
    assert [(d["name"], d["start"], d["end"]) for d in shifted["domains"]] == [("Shifted", 3, 8)] and shifted["identity"] == 1
    assert any("not exactly this protein" in w for w in shifted["warnings"]) and any("outside this protein" in w for w in shifted["warnings"])
    # mistakes are one line, and a service that fails writes nothing
    with_gene = Document(str(gb))
    with_gene.add_features([("gene", "1..30", [("label", "geneOnly")])])
    with_gene.write_genbank(str(tmp_path / "gene.gb"), None)
    for argv, words in (((gb, "--cds", "nope"), "No feature called"), ((tmp_path / "gene.gb", "--cds", "geneOnly"), "not a CDS"), ((gb, "--cds", "rev", "--accession", "P1"), "6 to 10 letters"),
                        ((gb, "--cds", "rev", "--accession", "P12345", "--write", new), "already exists")):
        refused(capsys, words, "domains", *argv)
    net = Services(monkeypatch, entry_of={"Z99999": None})
    code, out, err = run(capsys, "domains", gb, "--cds", "rev", "--accession", "Z99999", "--write", tmp_path / "unknown.gb")
    assert code == 1 and "could not be fetched" in err and "Nothing was written" in err and not (tmp_path / "unknown.gb").exists()
    Services(monkeypatch, down=True)
    code, out, err = run(capsys, "domains", gb, "--cds", "rev", "--accession", "P12345", "--write", tmp_path / "down.gb")
    assert code == 1 and "could not be fetched" in err and not (tmp_path / "down.gb").exists()


def test_14_51_match_similar_command_gives_the_hits_of_find_similar_proteins_and_writes_the_pick_as_an_inference(tmp_path, capsys, monkeypatch):
    """`match --similar` runs the search the Protein view's Find Similar Proteins… runs (blast, on canned EMBL-EBI BLAST replies): the hits best first with their
    figures, the protein sequence and the contact address sent and nothing else, a pick written to a new file as `/inference` (never a db_xref, never twice,
    next to an exact match's db_xref), no hits, a CDS that cannot be searched, a service that fails; and the mistakes that are one line."""
    import blast
    import structure
    import tool_settings
    import uniprot_match as um
    one, two = "MAEKFGLSTWRDVKLSEAGFMKRTLWSDVAEGKLMR", "MTSLKEWRDVAK"
    gb, doc = protein_plasmid(tmp_path, [("one", one), ("orphan", two), ("stopped", "M*K"), ("linked", one)], linked=("linked",))
    net = Services(monkeypatch, similar={one: GENERIC_HITS})   # (the other protein has no hits)
    mail = "someone@example.org"
    got = answer(capsys, "match", gb, "--cds", "one", "--similar", "--email", mail)
    best, second, third = got["similar"]
    assert [h["accession"] for h in got["similar"]] == ["P00001", "Q00002", "O00003"], "best e-value first, whatever order BLAST answered in"
    assert (best["name"], best["organism"], best["identity_percent"], best["coverage_percent"], best["evalue"], best["inference"], best["url"]) == (
        "Beta-lactamase TEM", "Escherichia coli", 94.4, 100.0, 4e-20, "similar to AA sequence:UniProtKB:P00001", "https://www.uniprot.org/uniprotkb/P00001/entry")
    assert second["name"] == "Beta-lactamase SHV-1"
    assert (third["name"], third["identity_percent"], third["coverage_percent"]) == ("Uncharacterized protein", 83.3, 66.7), "the best alignment's identity; the two alignments' union as coverage"
    assert got["cds"] == "one" and got["amino_acids"] == len(one) and "P00001" in got["summary"] and "94 % identity over 100 %" in got["summary"]
    assert got["settings"]["match"]["sends"]["value"] == blast.SENDS and "sequence itself" in blast.SENDS and "email" in blast.SENDS
    # what is sent: the protein, the contact address and the search's own parameters; nothing else, and only EMBL-EBI is asked
    assert net.sent == [{"email": mail, "program": "blastp", "stype": "protein", "database": "uniprotkb_swissprot", "sequence": one, "alignments": "10", "scores": "10", "exp": blast.EXPECT}]
    assert all(u.startswith("https://www.ebi.ac.uk/Tools/services/rest/ncbiblast/") for u in net.calls) and not any(one in u or mail in u for u in net.calls), "(a submission is a POST: nothing in an address)"
    assert blast.contact() == "", "an address given on the command line is never saved"
    # the same hits as the search the window runs
    assert [h.accession for h in blast.search(one, mail)] == ["P00001", "Q00002", "O00003"]
    # --pick with --write: a new file with the note on the CDS and nothing else changed; the input is untouched
    before = Path(gb).read_bytes()
    new = tmp_path / "similar.gb"
    written = answer(capsys, "match", gb, "--cds", "one", "--similar", "--email", mail, "--pick", "q00002", "--write", new)
    assert written["written"] == {"file": str(new), "stored": 1, "inference": "similar to AA sequence:UniProtKB:Q00002"}

    def notes(path, label):
        return [q for f in Document(str(path)).features() if f.label == label for q in f.qualifiers if q[0] in ("inference", "db_xref")]
    assert notes(new, "one") == [("inference", "similar to AA sequence:UniProtKB:Q00002")], "an inference, never a UniProt db_xref"
    assert notes(new, "orphan") == [] and Path(gb).read_bytes() == before
    # a second pick replaces the first (one similar protein is kept); an existing UniProt db_xref stays beside it, and a later exact match adds its own
    again = answer(capsys, "match", new, "--cds", "one", "--similar", "--email", mail, "--pick", "O00003", "--write", tmp_path / "again.gb")
    assert again["written"]["inference"].endswith("O00003") and notes(tmp_path / "again.gb", "one") == [("inference", "similar to AA sequence:UniProtKB:O00003")]
    kept = answer(capsys, "match", gb, "--cds", "linked", "--similar", "--email", mail, "--pick", "P00001", "--write", tmp_path / "kept.gb")
    assert notes(tmp_path / "kept.gb", "linked") == [("db_xref", "UniProtKB/Swiss-Prot:P00000"), ("inference", "similar to AA sequence:UniProtKB:P00001")] and kept["written"]["stored"] == 1
    Services(monkeypatch)
    exact = answer(capsys, "match", tmp_path / "again.gb", "--cds", "one", "--write", tmp_path / "exact.gb")
    assert exact["cds"][0]["status"] == "matched" and notes(tmp_path / "exact.gb", "one") == [("inference", "similar to AA sequence:UniProtKB:O00003"), ("db_xref", "UniProtKB/Swiss-Prot:P0TEST1")]
    assert structure.accession_of([q for f in Document(str(tmp_path / "again.gb")).features() if f.label == "one" for q in f.qualifiers]) == "", "a similarity is not an accession"
    # the address saved in Settings is used when none is given
    net = Services(monkeypatch, similar={one: GENERIC_HITS})
    code, out, err = run(capsys, "match", gb, "--cds", "one", "--similar")
    assert code == 1 and err.startswith("ERROR: ") and "contact email" in err and "--email" in err and err.count("\n") == 1 and not net.calls, "refused before the network is used"
    tool_settings.set_value(blast.TOOL, "email", mail)
    try:
        assert answer(capsys, "match", gb, "--cds", "one", "--similar")["similar"][0]["accession"] == "P00001" and net.sent[0]["email"] == mail
    finally:
        tool_settings.set_value(blast.TOOL, "email", "")
    # no hits: said, not an error, and nothing is written for --pick
    net = Services(monkeypatch, similar={one: GENERIC_HITS})
    none = answer(capsys, "match", gb, "--cds", "orphan", "--similar", "--email", mail)
    assert none["similar"] == [] and none["summary"] == "no similar protein in Swiss-Prot" and any("no protein in Swiss-Prot similar" in w for w in none["warnings"])
    code, out, err = run(capsys, "match", gb, "--cds", "orphan", "--similar", "--email", mail, "--pick", "P00001", "--write", tmp_path / "nohit.gb")
    assert code == 1 and "is not one of the 0 hits" in err and not (tmp_path / "nohit.gb").exists()
    # mistakes are one line; those that need no search are refused before the network is used
    asked = len(net.calls)
    for argv, words in (((gb, "--all", "--similar"), "one CDS"), ((gb, "--similar"), "--cds NAME"), ((gb, "--cds", "one", "--similar", "--write", tmp_path / "x.gb"), "--pick ACCESSION"),
                        ((gb, "--cds", "stopped", "--similar", "--email", mail), "internal stop"), ((gb, "--cds", "nope", "--similar"), "No feature called"),
                        ((gb, "--cds", "one", "--similar", "--email", "nobody", "--pick", "P00001"), "contact email address"),
                        ((gb, "--cds", "one", "--similar", "--email", mail, "--pick", "P00001", "--write", new), "already exists")):
        refused(capsys, words, "match", *argv)
    assert len(net.calls) == asked
    code, out, err = run(capsys, "match", gb, "--cds", "one", "--similar", "--email", mail, "--pick", "Z99999")
    assert code == 1 and "Z99999 is not one of the 3 hits: P00001, Q00002, O00003" in err and err.count("\n") == 1
    # a busy service stores nothing
    Services(monkeypatch, down=True)
    broken = tmp_path / "broken.gb"
    code, out, err = run(capsys, "match", gb, "--cds", "one", "--similar", "--email", mail, "--pick", "P00001", "--write", broken)
    assert code == 1 and "BLAST service could not be searched" in err and "busy" in err and "Nothing was stored" in err and not broken.exists() and um.checksum(one) not in err
