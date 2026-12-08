"""Makes the README pictures (docs/images/*.png) from the real program and the real sequences in demo/, so they can be made
again after any change to the interface:

    python scripts/make_screenshots.py            every picture
    python scripts/make_screenshots.py map cas9   only these

Run it with real fonts (QT_QPA_PLATFORM unset: windows open briefly on screen). The settings go to a temporary data folder,
never yours. The "tracks" picture maps simulated reads with bwa and samtools (in WSL on Windows, as Tools > Map Reads does).
"""
import os
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DEMO, OUT = ROOT / "demo", ROOT / "docs" / "images"
sys.path.insert(0, str(ROOT / "app"))
os.environ.setdefault("DNATELIER_DATA_DIR", tempfile.mkdtemp(prefix="dnatelier_screens_"))   # before the app reads any setting
os.environ.setdefault("QT_ENABLE_HIGHDPI_SCALING", "0")   # the pictures as on a 100 % screen, whatever this one is:
os.environ.setdefault("QT_FONT_DPI", "96")                # the sizes and crops below are in pixels

from PySide6.QtWidgets import QApplication  # noqa: E402

from dnatelier_core import Document  # noqa: E402

app = QApplication.instance() or QApplication(sys.argv[:1])
app.setApplicationName("DNAtelier")

import main as M  # noqa: E402
import structure  # noqa: E402
import theme  # noqa: E402
from workspace import pane, split  # noqa: E402

SIZE = (1600, 940)


def settle(seconds=0.6):
    """Let the window lay itself out and paint (and background work finish)."""
    end = time.time() + seconds
    while time.time() < end:
        app.processEvents()
        time.sleep(0.02)


def window(path, layout=None, tool=None, size=None):
    """`tool`: a view that gets a view tab of its own, shown full size (the first tab keeps `layout`, or the defaults).
    `size`: a smaller window, for a picture the README shows wide: its letters then survive being scaled down."""
    win = M.new_window()
    win.window().resize(*(size or SIZE))
    assert win.load(str(path)), path
    if tool is not None:
        tabs = [{"layout": layout if layout is not None else M.DEFAULT_LAYOUT[0]["layout"]}, {"layout": pane(tool)}]
        win._build_workspace(tabs, current=1)
    elif layout is not None:
        win._build_workspace([{"layout": layout}])
    settle()
    return win


def save(win, name):
    settle()
    path = OUT / f"{name}.png"
    win.window().grab().save(str(path))
    win.window().close()
    print(f"{path.relative_to(ROOT)}")


# ------------------------------------------------------------------------------------------------------ the pictures

def editor():
    """The default layout on a real plasmid: sequence, map and feature table."""
    save(window(DEMO / "pBAD30_eilR.gb"), "editor")


def multi_genome():
    """Vibrio cholerae: two chromosomes in one GenBank file; the Map lists them, a click switches."""
    win = window(DEMO / "vibrio_cholerae_N16961.gb", tool="Map")
    save(win, "multi_genome")


# Made-up features of chr1 for the picture, with names that say so (the bases of the demo file are invented too): (kind, name, start, end, strand)
FAKE_FEATURES = [
    ("promoter", "FAKE-promoter1", 923401, 923923, 1), ("gene", "BOGUS1", 923924, 944575, 1), ("mRNA", "BOGUS1-mRNA", 923924, 944575, 1),
    ("exon", "BOGUS1-exon1", 923924, 924422, 1), ("CDS", "BOGUS1-protein", 924001, 924399, 1), ("polyA_signal", "FAKE-polyA1", 944500, 944575, 1),
    ("gene", "NOTAGENE2", 944204, 959309, -1), ("repeat_region", "DEMO-LINE-repeat", 960000, 966000, 1),
    ("regulatory", "FAKE-enhancer", 1011000, 1011900, 1), ("gene", "DEMO3", 11785724, 11806455, -1), ("tRNA", "tRNA-Bogus", 25272394, 25272466, -1),
    ("rep_origin", "FAKE-ori", 60120000, 60125000, 1), ("gene", "NOTREAL4", 114704465, 114716894, -1), ("misc_feature", "DEMO-marker", 155234453, 155236000, 1),
    ("gene", "BOGUS5", 156082574, 156140081, 1), ("repeat_region", "FAKE-satellite", 125000000, 143000000, 1),
    ("gene", "NOTAGENE6", 196652044, 196747504, 1), ("misc_feature", "DEMO-landmark", 241497000, 241519000, 1)]


def human_genome():
    """The standard window (Sequence, Map, Features) on a human-genome-sized file: the Map's list of the chromosomes at their real lengths and
    the map of chr1 with made-up features of several types (every name says it is fake). The file is written first if needed (scripts/make_demo_genome.py: 3.1 GB, never committed);
    the features are added in memory, never saved."""
    sys.path.insert(0, str(ROOT / "scripts"))
    import make_demo_genome
    # The standard tabs, with the Map given more room (about twice the width and the height of the default) for the list and the genes.
    layout = split("h", [4800, 5200], pane("Sequence"), split("v", [6000, 4000], pane("Map"), pane("Features")))
    win = window(make_demo_genome.ensure(), layout=layout, size=(READABLE[0], 700))
    ed = win.editor
    ed.add_features([(kind, f"complement({a}..{b})" if strand < 0 else f"{a}..{b}", [("label", name)] + ([("gene", name)] if kind == "gene" else []))
                     for kind, name, a, b, strand in FAKE_FEATURES])
    ed.select(0, 0)
    ed.doc.modified = False
    ed.modified_changed.emit()
    save(win, "view_chromosomes")


def gibson():
    """The Assembly tab, Gibson: pBAD30 rebuilt from its own backbone and its eilR insert, a card per junction."""
    import assembly as A
    win = window(DEMO / "pBAD30_eilR.gb")
    win.show_assembly()
    panel = win.assembly
    panel.method.setCurrentIndex(0)          # Gibson / HiFi
    panel.count.setValue(2)
    doc = win.editor.doc
    for i, (start, end) in enumerate([(0, 5118), (5118, doc.length)]):   # the pBAD30 backbone, then the eilR insert
        panel._set_source(i, A.snapshot(doc), "pBAD30_eilR.gb", None)
        panel._use(i, start, end)
    panel.circular.setChecked(True)
    panel.add_homology()                     # design the overlaps and their primers
    settle(1.2)
    save(win, "assembly_gibson")


def primers():
    """The PCR tab on pBAD30, full size, with the plasmid's own Verif pBAD30_F / _R primers."""
    win = window(DEMO / "pBAD30_eilR.gb", tool="PCR")
    pcr = [p.view for p in win.workspace.panes() if p.view_name == "PCR"][0]
    fwd = next(i for i, s in enumerate(pcr.fwd_sites) if "Verif" in s.label)
    rev = next(i for i, s in enumerate(pcr.rev_sites) if "Verif" in s.label)
    pcr.fwd.setCurrentIndex(fwd)
    pcr.rev.setCurrentIndex(rev)
    settle(1.0)
    save(win, "primers_pcr")


def cas9():
    """The Spacer Finder on pFG051: every SpCas9 guide with its cut, score and other matching sites."""
    win = window(DEMO / "pFG051_Chlor.gb", tool="Spacer Finder")
    gene = next(f for f in win.editor.features if "Transposase" in (f.label or ""))
    start, end = min(a for a, _ in gene.spans), max(b for _, b in gene.spans)
    finder = [p.view for p in win.workspace.panes() if p.view_name == "Spacer Finder"][0]

    def guides_in_the_gene():
        win.editor.select(start, end)   # the finder searches the selection
        finder.reload()
        settle(12.0)                    # every guide is also checked against the 4.6 Mb background genome

    guides_in_the_gene()
    finder.table.setCurrentCell(0, 0)
    finder.add()                        # the first guide becomes a feature, drawn on the sequence above
    guides_in_the_gene()                # adding it selected the guide: search the whole gene again
    save(win, "cas9_guides")


def local_align():
    """Local Align: the araC gene of pBAD30 found on the E. coli chromosome, the hits drawn as a track."""
    plasmid = Document(str(DEMO / "pBAD30_eilR.gb"))
    araC = next(f for f in plasmid.features() if f.label == "araC")
    query = "".join(plasmid.sequence(a, b) for a, b in araC.spans)
    win = window(DEMO / "BW25113_2026.gb", tool="Local Align")
    dialog = [p.view for p in win.workspace.panes() if p.view_name == "Local Align"][0]
    dialog.query.setPlainText(f">araC (pBAD30_eilR)\n{query}")
    dialog.run()
    settle(4.0)
    save(win, "local_align")


def reads_bam():
    """A fake BAM of pFG051 written like the unit tests write theirs (no bwa, no WSL): 150-bp reads at about 60x, 40 % of them
    from a clone that lacks 120 bases near 1,900, and a base changed in a third of the reads at one position."""
    import random
    sys.path[:0] = [str(ROOT / "tests"), str(ROOT / "tests" / "12_reads_variants")]
    import bam_files
    import test_bam_reads as T
    import runner
    bam = Path(os.environ["DNATELIER_DATA_DIR"]) / "clone.bam"
    doc = Document(str(DEMO / "pFG051_Chlor.gb"))
    ref, rng, n = doc.sequence().upper(), random.Random(55), doc.length
    gap0, gap1, snp, reads = 1850, 1970, 700, []
    for i in range(n * 60 // 150):
        pos, left = rng.randrange(0, n - 150), 150
        deleted = rng.random() < 0.4
        if deleted and gap0 <= pos < gap1:
            pos = gap1
        if deleted and pos < gap0 < pos + left:      # the read runs into the missing stretch: M, D, M
            ops = [(gap0 - pos, "M"), (gap1 - gap0, "D"), (left - (gap0 - pos), "M")]
        else:
            ops = [(left, "M")]
        subs = {snp: "A" if ref[snp] != "A" else "G"} if rng.random() < 0.33 else {}
        reads.append(T.build_read(f"r{i}", pos, ops, ref, subs=subs, qual=[35] * 150, flag=16 * rng.randrange(2)))
    bam_files.write_bam(bam, [(runner.safe_name(doc.name), n)], reads)
    return bam


def genome_tracks():
    """The Alignment view: simulated Illumina reads mapped on pFG051, their coverage and the mismatches they carry."""
    bam = reads_bam()
    win = window(DEMO / "pFG051_Chlor.gb", split("v", [6500, 3500], pane("Alignment"), pane("Sequence")))
    win.load_track(str(bam), quiet=True)
    settle(4.0)
    save(win, "reads_coverage")



# ------------------------------------------------------------------------------- the README blocks (pieces and collages)

def piece(widget, width, height, at=(0, 0)):
    """A width x height piece of `widget`, taken at `at` without scaling, so the letters stay readable."""
    return widget.grab().copy(at[0], at[1], width, height)


def collage(name, rows, gap=12):
    """`rows`: [[(pixmap, caption)]] laid out in order, same height per row, each piece framed by dark grey bands with its
    caption in large white letters above it (the README shows the picture at about half size: the caption must survive that)."""
    from PySide6.QtCore import QRect, Qt
    from PySide6.QtGui import QColor, QFont, QImage, QPainter
    label = 44
    width = max(sum(p.width() for p, _ in row) + gap * (len(row) + 1) for row in rows)
    height = sum(max(p.height() for p, _ in row) + label for row in rows) + gap * (len(rows) + 1)
    canvas = QImage(width, height, QImage.Format_RGB32)
    canvas.fill(QColor("#3c4048"))
    paint = QPainter(canvas)
    paint.setFont(QFont(paint.font().family(), 15, QFont.Bold))
    paint.setPen(QColor("#ffffff"))
    y = gap
    for row in rows:
        tall = max(p.height() for p, _ in row)
        x = gap
        for pix, caption in row:
            paint.drawText(QRect(x + 4, y, pix.width() - 4, label), Qt.AlignVCenter | Qt.AlignLeft, caption)
            paint.drawPixmap(x, y + label, pix)
            x += pix.width() + gap
        y += tall + label + gap
    paint.end()
    canvas.save(str(OUT / f"{name}.png"))
    print(f"{(OUT / (name + '.png')).relative_to(ROOT)}")


def view_of(win, name):
    return [p.view for p in win.workspace.panes() if p.view_name == name][0]


def clone_bam():
    """The simulated reads of pFG051 (see reads_bam), made once per run."""
    global _BAM
    try:
        return _BAM
    except NameError:
        _BAM = reads_bam()
        return _BAM


CELL = (760, 330)


READABLE = (1180, 720)   # a picture the README shows about 900 px wide: a smaller window keeps the letters legible


def hero():
    """The picture at the top of the README: the main window on pBAD30-eilR, a plasmid small enough to read."""
    save(window(DEMO / "pBAD30_eilR.gb", size=READABLE), "hero")


def _gene_of(win, name="Transposase"):
    """The window's own CDS of that name, selected: every view then follows it."""
    gene = next(f for f in win.editor.features if name in (f.label or ""))
    start, end = min(a for a, _ in gene.spans), max(b for _, b in gene.spans)
    win.editor.select(start, end, feature=gene)
    return gene, start, end


def view_main():
    """One gene selected, in the three views a file opens with: its bases, its place on the map, and the features table."""
    win = window(DEMO / "pFG051_Chlor.gb", size=READABLE)
    _, start, end = _gene_of(win)
    sequence = view_of(win, "Sequence")
    sequence.ensure_visible(end)      # past the selection, then back to its start: it lands at the top of the view, not the bottom
    sequence.ensure_visible(start)
    settle(2.0)
    save(win, "view_main")


def view_reads():
    """The same gene in the Alignment view: the reads mapped over it, their coverage and the variants they carry."""
    win = window(DEMO / "pFG051_Chlor.gb", pane("Alignment"), size=READABLE)
    win.load_track(str(clone_bam()), quiet=True)
    _gene_of(win)
    settle(4.0)
    save(win, "view_reads")


def view_protein():
    """The same gene in the Protein view: the protein it codes for, residue by residue, beside the 3D model of it."""
    win = window(DEMO / "pFG051_Chlor.gb", pane("Protein"), size=READABLE)
    _gene_of(win)
    settle(2.0)
    view = view_of(win, "Protein")
    chain = view._chain()
    view._got_structure(chain, structure.get(chain, source="PDB"))   # the PDB's model of this protein (needs the network): the 3D view opens beside the letters
    settle(3.0)
    save(win, "view_protein")


def quality():
    """Block 5: a genome of several chromosomes open in the window, with the file tabs of the other files open beside it."""
    import file_tabs
    file_tabs.set_open_in_tabs(True)
    win = window(DEMO / "pBAD30_eilR.gb")
    win.open_path(str(DEMO / "pFG051_Chlor.gb"))
    win.open_path(str(DEMO / "BW25113_2026.gb"))
    win.open_path(str(DEMO / "vibrio_cholerae_N16961.gb"))
    settle(2.0)
    save(win, "quality")


def power_tools():
    """Block 6: four tools of the window that a user reaches for later - the Terminal's pipelines, Plasmid Checkup, Local Align
    and the Primer Database."""
    win = window(DEMO / "pFG051_Chlor.gb", tool="Terminal")
    settle(1.5)
    terminal = piece(view_of(win, "Terminal"), *CELL)
    win.window().close()

    win = window(DEMO / "pBAD30_eilR.gb", tool="Plasmid Checkup")
    view_of(win, "Plasmid Checkup").refresh()
    settle(3.0)
    checkup = piece(view_of(win, "Plasmid Checkup"), *CELL)
    win.window().close()

    plasmid = Document(str(DEMO / "pBAD30_eilR.gb"))
    araC = next(f for f in plasmid.features() if f.label == "araC")
    query = "".join(plasmid.sequence(a, b) for a, b in araC.spans)
    win = window(DEMO / "BW25113_2026.gb", tool="Local Align")
    dialog = view_of(win, "Local Align")
    dialog.query.setPlainText(">araC (pBAD30_eilR)\n" + query)
    dialog.run()
    settle(4.0)
    align = piece(dialog, *CELL)
    win.window().close()

    win = window(DEMO / "pFG051_Chlor.gb", tool="Primers")
    settle(1.5)
    primer_db = piece(view_of(win, "Primers"), *CELL)
    win.window().close()
    collage("power_tools", [[(terminal, "Terminal: map reads, assemble, align"), (checkup, "Plasmid Checkup")],
                            [(align, "Local Align against a genome"), (primer_db, "Primers, with their checks")]])


def console(lines, width, height):
    """A terminal panel drawn with `lines` [(kind, text)]: kind "prompt", "command" or "out"."""
    from PySide6.QtCore import QRect, Qt
    from PySide6.QtGui import QColor, QFont, QFontMetrics, QPixmap
    from PySide6.QtGui import QPainter
    pix = QPixmap(width, height)
    pix.fill(QColor("#1d2330"))
    paint = QPainter(pix)
    font = QFont("Consolas" if sys.platform == "win32" else "monospace", 10)
    paint.setFont(font)
    step = QFontMetrics(font).height() + 3
    colour = {"prompt": "#8fd98f", "command": "#ffffff", "out": "#9aa7bd", "note": "#e2c08d"}
    y = 12
    for kind, text in lines:
        paint.setPen(QColor(colour[kind]))
        paint.drawText(QRect(14, y, width - 24, step), Qt.AlignVCenter | Qt.AlignLeft, text)
        y += step
    paint.end()
    return pix


def agent():
    """Block 4: ten KLD designs made from the command line, and one of them opened in the window: the same primers either way."""
    import json
    import subprocess
    folder = Path(os.environ["DNATELIER_DATA_DIR"]) / "ala_scan"
    table = folder.parent / "ala_scan.csv"
    residues = [("E3A", "Glu3"), ("Q5A", "Gln5"), ("N6A", "Asn6"), ("D7A", "Asp7"), ("P8A", "Pro8"),
                ("L9A", "Leu9"), ("L10A", "Leu10"), ("P11A", "Pro11"), ("G12A", "Gly12"), ("Y13A", "Tyr13")]
    rows = ["id,mutation"] + [f"{i},araC:p.{r}Ala" for i, r in residues]
    table.write_text("\n".join(rows) + "\n", encoding="utf-8")
    def cli(*args):
        """One command of the real command line, its JSON answer."""
        done = subprocess.run([sys.executable, "-m", "app.cli", *args], cwd=ROOT, capture_output=True, text=True)
        return json.loads(done.stdout)

    checked = cli("kld", "check", str(DEMO / "tutorial_plasmid.gb"), str(table))
    answer = cli("kld", "run", str(DEMO / "tutorial_plasmid.gb"), str(table), "--out", str(folder))
    first = answer["rows"][0]
    lines = [("note", "The same functions the window runs, with no window: an agent reads the recipe and does the work."),
             ("out", ""),
             ("prompt", "$ "), ("command", "DNAtelier-cli skills show kld"),
             ("out", "  the recipe: the table's columns, check then run, every setting and its default"),
             ("prompt", "$ "), ("command", "DNAtelier-cli kld check tutorial_plasmid.gb ala_scan.csv"),
             ("out", "  " + json.dumps(checked["summary"]) + "   (nothing written)"),
             ("prompt", "$ "), ("command", "DNAtelier-cli kld run tutorial_plasmid.gb ala_scan.csv --out ala_scan"),
             ("out", json.dumps(answer["summary"])),
             ("out", f'  {first["id"]}  {first["mutation"]}  {first["hgvs_dna"]}  {first["effect"]}'),
             ("out", f'    KLD-F {first["primers"][0]["sequence"]}  {first["primers"][0]["annealing_tm"]:.1f} C'),
             ("out", f'    KLD-R {first["primers"][1]["sequence"]}  {first["primers"][1]["annealing_tm"]:.1f} C'),
             ("out", ""),
             ("out", "  " + "  ".join(sorted(p.name for p in folder.glob("*.gb"))[:5])),
             ("out", "  " + "  ".join(sorted(p.name for p in folder.glob("*.gb"))[5:]) + "   primers.csv  report.jsonl")]
    panel = console(lines, CELL[0] * 2 + 12, 250)

    def at_the_mutation(path, label, a, b, mark):
        """The bases the design changes, both files scrolled to the same base so the two pictures line up."""
        win = window(path)
        if mark:
            win.editor.select(a, b)
        settle(0.5)
        sequence = view_of(win, "Sequence")
        sequence.ensure_visible(min(a + 2500, win.editor.length - 1))   # well past the region, then back to just above it,
        settle(0.3)                                                    # so it lands at the top of the view in both files
        sequence.ensure_visible(max(a - 60, 0))
        settle(1.5)
        shot = piece(sequence, *CELL)
        win.window().close()
        return (shot, label)

    design = Document(str(folder / f'{first["id"]}.gb'))
    spans = [s for f in design.features() if (f.label or "").startswith("KLD-") for s in f.spans]
    a, b = min(x for x, _ in spans), max(y for _, y in spans)
    before = at_the_mutation(DEMO / "tutorial_plasmid.gb", "Before: the plasmid as it was", a, b, False)
    after = at_the_mutation(folder / f'{first["id"]}.gb', f'After: {first["id"]}, the changed codon and the two primers', a, b, True)
    collage("agent", [[(panel, "What the agent runs: the recipe, a check, then the designs")], [before, after]])


def local_files():
    """Block 1: the files on the disk, in the program's own Open box, and one of them open in the window. No account, no upload."""
    from PySide6.QtWidgets import QFileDialog
    win = window(DEMO / "pBAD30_eilR.gb")
    box = QFileDialog(win.window(), "Open", str(DEMO))
    box.setOption(QFileDialog.DontUseNativeDialog, True)
    box.setNameFilter("Sequences (*.gb *.dna *.fasta *.embl *.ape *.dnatelier)")
    box.resize(*CELL)
    box.show()
    settle(1.5)
    files = piece(box, *CELL)
    box.close()
    opened = piece(view_of(win, "Map"), *CELL)
    win.window().close()
    collage("local_files", [[(files, "Your folder, read where it is"), (opened, "The same file, open in the window")]])


PICTURES = {"hero": hero, "agent": agent, "local_files": local_files, "quality": quality,
            "view_main": view_main, "view_reads": view_reads, "view_protein": view_protein, "power_tools": power_tools,
            "editor": editor, "map": multi_genome, "gibson": gibson, "primers": primers, "cas9": cas9,
            "align": local_align, "tracks": genome_tracks, "chromosomes": human_genome}


if __name__ == "__main__":
    theme.apply("light", remember=False)
    OUT.mkdir(parents=True, exist_ok=True)
    for name in sys.argv[1:] or PICTURES:
        PICTURES[name]()
