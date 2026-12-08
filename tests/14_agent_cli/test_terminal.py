"""The Terminal tab's logic (runner.py): pipelines from tools.toml turned into bash, paths between
Windows and WSL, where `open` sends a file, and the QC summary read from the tools' output."""

import json
import re
import shutil
import subprocess
import sys
import pytest
import msa  # noqa: E402
import runner  # noqa: E402


def bash_syntax_ok(text):
    done = subprocess.run([shutil.which("bash"), "-n", "-c", text], capture_output=True, text=True)
    return done.returncode == 0, done.stderr


def pipeline_files(tmp_path):
    """The reads file (its name has a space) and the files a pipeline is built from."""
    reads = tmp_path / "my reads_R1.fq"
    return reads, {"reads1": str(reads), "reads2": "", "long": "", "ref": str(tmp_path / "ref.fa"),
                   "seqs": str(tmp_path / "s.fa"), "out": str(tmp_path / "out.bam")}


def test_14_37_pipelines_build_valid_bash(tmp_path):
    reads, files = pipeline_files(tmp_path)
    align = runner.pipelines()["align"]
    command, used = runner.build(align, runner.options_for(align, "Illumina paired-end"), files, 6, tmp_path / "run")
    assert used == ["fastp", "bwa", "samtools"]                        # only the tools this preset calls are checked
    assert command.startswith("( need fastp bwa samtools && cd ")
    assert "-w 6 -q 20 -l 50" in command and "bwa mem -t 6" in command  # nested placeholders filled
    assert "'" + runner.shell_path(reads) + "'" in command              # a path with a space is quoted
    assert '${R2:+-I "$R2"}' in command                                 # bash's own braces left alone
    nano = runner.options_for(align, "Nanopore")
    assert nano["cleanup"] == "filtlong" and nano["min_len"] == 50      # a preset's values, defaults for the rest
    assert runner.inputs_for(align, "Nanopore") == ["reads1", "reference"]
    # the diagram comes from tools.toml alone: choices named, tools with their subcommand, cleanup off shown as skipped
    assert runner.diagram(align, dict(nano, cleanup="none"), ["reads1", "reference"]) == [
        ("input", "Reads"), ("input", "Reference"), ("skipped", "Read cleanup: none"), ("step", "Aligner: minimap2_ont"),
        ("step", "samtools sort"), ("step", "samtools index"), ("step", "samtools flagstat"), ("output", "Open in DNAtelier")]
    asm = runner.pipelines()["assemble"]
    assert [t for k, t in runner.diagram(asm, runner.options_for(asm, "Hybrid (Illumina + Nanopore)"), ["long"]) if k == "step"] == [
        "Read cleanup: auto", "unicycler (Unicycler mode: normal)", "quast"]   # quast once: '-o quast' is not a second step
    # every preset of every pipeline: no placeholder left (that bash accepts it is test_14_39)
    for key, pipeline in runner.pipelines().items():
        for preset in pipeline["presets"]:
            command, _ = runner.build(pipeline, runner.options_for(pipeline, preset), files, 2, tmp_path)
            assert not re.search(r"(?<!\$)\{\w+\}", command), (key, preset, command)
    assert "install" in runner.install(["mafft", "clustalo"]) and "create -y -n dnatelier-tools" in runner.install(["mafft"])
    assert runner.default_output(align, "pUC 19", str(reads), None) == str(tmp_path / "pUC_19_my reads.bam")
    assert runner.run_folder(tmp_path / "x.bam").name == "x_run"


def test_14_38_open_paths_and_summary(tmp_path, monkeypatch):
    monkeypatch.setattr(runner, "use_wsl", lambda: True)
    if sys.platform == "win32":   # (a drive-letter path is resolved by the Windows path rules only)
        assert runner.shell_path("D:\\data\\x.fq").endswith("/mnt/d/data/x.fq")
    assert runner.windows_path("/mnt/d/data/x.fq") == "D:\\data\\x.fq"
    assert runner.windows_path("\\\\wsl$\\Ubuntu\\home\\a.bam") == "\\\\wsl$\\Ubuntu\\home\\a.bam"   # wslpath -w output kept
    monkeypatch.undo()
    aligned, plain = tmp_path / "a.fa", tmp_path / "p.fa"
    aligned.write_text(">a\nAC-GT\n>b\nACCGT\n")
    plain.write_text(">a\nACGT\n>b\nACCGT\n")
    assert [runner.open_kind(p) for p in (tmp_path / "x.bam", tmp_path / "v.vcf.gz", aligned, plain, tmp_path / "r.gb",
                                           tmp_path / "fastp.html")] == ["track", "track", "msa", "document", "document", "browser"]
    assert runner.open_kind(plain, msa=True) == "msa"
    # a file that is neither read here nor a report is never started: its folder is shown (a tool can name any file)
    assert [runner.open_kind(tmp_path / n) for n in ("run.exe", "x.bat", "notes", "plot.PNG")] == ["folder", "folder", "folder", "browser"]
    # the session's markers carry a key of this run, so a line a tool prints cannot pass for one
    assert runner.marked(runner.marker("DONE") + " 0") == ("DONE", "0") and runner.marker("DONE") in runner.wrap("ls")
    assert runner.marked(runner.marker("OPENMSA") + " C:\\a b.fa") == ("OPENMSA", "C:\\a b.fa")
    assert [runner.marked(line) for line in ("__DONE__ 0", "__OPEN__ C:\\x.exe", "__DONE_00000000__ 0", "x " + runner.marker("DONE") + " 0")] == [None] * 4
    assert not msa.is_alignment(b">a\nAC-GT\n".splitlines())                         # one record is not an alignment
    assert msa.is_alignment(b">a\nAC-GT\n>b\nACC\n".splitlines())                   # gaps make it one, whatever the widths (the short rows are padded)
    assert not msa.is_alignment(b">a-1\nACGT\n>b\nACGT\n".splitlines())              # a dash in a name is not a gap
    (tmp_path / "fastp.json").write_text(json.dumps({"summary": {"before_filtering": {"total_reads": 1000},
                                                                 "after_filtering": {"total_reads": 920, "q30_rate": 0.941}}}))
    (tmp_path / "flagstat.txt").write_text("1000 + 0 in total (QC-passed reads + QC-failed reads)\n"
                                           "987 + 0 mapped (98.70% : N/A)\n")
    (tmp_path / "quast").mkdir()
    (tmp_path / "quast" / "report.tsv").write_text("Assembly\tassembly\n# contigs\t3\nTotal length\t4641652\nN50\t4600000\n")
    (tmp_path / "quast" / "report.html").write_text("<html></html>")
    (tmp_path / "quast" / "icarus_viewers").mkdir()
    (tmp_path / "quast" / "icarus_viewers" / "contig_size_viewer.html").write_text("")   # not a report
    assert runner.summary(tmp_path) == ["fastp: 1,000 reads in, 920 kept (92%), Q30 94%",
                                        "samtools flagstat: 987 reads mapped (98.70%)",
                                        "QUAST: 3 contigs, 4,641,652 bp, N50 4,600,000 bp"]
    assert runner.reports(tmp_path) == [str(tmp_path / "quast" / "report.html")]
    assert runner.summary(tmp_path / "quast") == []                   # nothing known there: no lines
    # a report cut short (the tool was stopped) and a number QUAST could not give: said in the line, the run still ends
    (tmp_path / "fastp.json").write_text('{"summary": {"before_filtering": {"total_re')
    (tmp_path / "quast" / "report.tsv").write_text("Assembly\tassembly\n# contigs\t0\nTotal length\t-\nN50\t-\n")
    assert runner.summary(tmp_path) == ["fastp.json could not be read (cut short, or not what its tool usually writes).",
                                        "samtools flagstat: 987 reads mapped (98.70%)", "QUAST: 0 contigs, ? bp, N50 ? bp"]


@pytest.mark.skipif(shutil.which("bash") is None, reason="needs bash to check the syntax with")
def test_14_39_bash_accepts_every_pipeline_preset_and_the_helper_scripts(tmp_path):
    """The command of every preset of every pipeline, and the setup, wrap, stop and install scripts joined, pass `bash -n` (the
    syntax check; nothing is run). Needs bash: where there is none (Windows without Git Bash or WSL) it is reported as skipped."""
    _, files = pipeline_files(tmp_path)
    for key, pipeline in runner.pipelines().items():
        for preset in pipeline["presets"]:
            command, _ = runner.build(pipeline, runner.options_for(pipeline, preset), files, 2, tmp_path)
            ok, err = bash_syntax_ok(command)
            assert ok, (key, preset, err)
    ok, err = bash_syntax_ok(runner.session_setup(tmp_path) + runner.wrap("echo 'it''s' | wc -c") + runner.stop_children(42, 43)
                             + chr(10) + runner.install(["mafft"]))
    assert ok, err
