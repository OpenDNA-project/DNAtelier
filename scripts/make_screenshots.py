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

from PySide6.QtWidgets import QApplication  # noqa: E402

from dnatelier_core import Document  # noqa: E402

app = QApplication.instance() or QApplication(sys.argv[:1])
app.setApplicationName("DNAtelier")

import main as M  # noqa: E402
import theme  # noqa: E402
from workspace import pane, split  # noqa: E402

SIZE = (1600, 940)


def settle(seconds=0.6):
    """Let the window lay itself out and paint (and background work finish)."""
    end = time.time() + seconds
    while time.time() < end:
        app.processEvents()
        time.sleep(0.02)


def window(path, layout=None, tool=None):
    """`tool`: a view that gets a view tab of its own, shown full size (the first tab keeps `layout`, or the defaults)."""
    win = M.new_window()
    win.window().resize(*SIZE)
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


def collage(name, rows, gap=10):
    """`rows`: [[(pixmap, caption)]] laid out in order, same height per row, on the window background."""
    from PySide6.QtCore import QRect, Qt
    from PySide6.QtGui import QColor, QFont, QImage, QPainter
    label = 26
    width = max(sum(p.width() for p, _ in row) + gap * (len(row) - 1) for row in rows)
    height = sum(max(p.height() for p, _ in row) + label for row in rows) + gap * (len(rows) - 1)
    canvas = QImage(width, height, QImage.Format_RGB32)
    canvas.fill(QColor("#ffffff"))
    paint = QPainter(canvas)
    paint.setFont(QFont(paint.font().family(), 10, QFont.Bold))
    y = 0
    for row in rows:
        tall = max(p.height() for p, _ in row)
        x = 0
        for pix, caption in row:
            paint.setPen(QColor("#555555"))
            paint.drawText(QRect(x, y, pix.width(), label), Qt.AlignVCenter | Qt.AlignLeft, caption)
            paint.drawPixmap(x, y + label, pix)
            paint.setPen(QColor("#d0d0d0"))
            paint.drawRect(x, y + label, pix.width() - 1, pix.height() - 1)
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


def hero():
    """The collage at the top of the README: four of the program's own views at their real size, side by side."""
    win = window(DEMO / "pBAD30_eilR.gb")
    sequence = piece(view_of(win, "Sequence"), *CELL)
    win.window().close()

    win = window(DEMO / "pBAD30_eilR.gb")
    gibson_design(win)
    junctions = piece(win.assembly, *CELL, at=(0, 55))
    win.window().close()

    win = window(DEMO / "pFG051_Chlor.gb", pane("Alignment"))
    win.load_track(str(clone_bam()), quiet=True)
    settle(4.0)
    reads = piece(view_of(win, "Alignment"), *CELL, at=(245, 40))
    win.window().close()

    win = cas9_window()
    guides = piece(view_of(win, "Spacer Finder"), *CELL, at=(0, 60))
    win.window().close()
    collage("hero", [[(sequence, "Sequence, map and features"), (junctions, "Assembly: every junction checked")],
                     [(reads, "Reads, coverage and variants"), (guides, "Cas9 guides, checked against a genome")]])


def gibson_design(win):
    """The Gibson design of `gibson()`, on the window's own file: pBAD30 rebuilt from its backbone and its eilR insert."""
    import assembly as A
    win.show_assembly()
    panel = win.assembly
    panel.method.setCurrentIndex(0)
    panel.count.setValue(2)
    doc = win.editor.doc
    for i, (start, end) in enumerate([(0, 5118), (5118, doc.length)]):
        panel._set_source(i, A.snapshot(doc), "pBAD30_eilR.gb", None)
        panel._use(i, start, end)
    panel.circular.setChecked(True)
    panel.add_homology()
    settle(1.2)
    return panel


def cas9_window():
    """A window on pFG051 with the Spacer Finder loaded on the transposase gene, every guide also checked against the
    E. coli genome (the Background genome box)."""
    import reference_picker
    win = window(DEMO / "pFG051_Chlor.gb", tool="Spacer Finder")
    reference_picker.use(DEMO / "BW25113_2026.gb")   # after the file is open: opening one clears the box
    view_of(win, "Spacer Finder").update_genome_label()
    gene = next(f for f in win.editor.features if "Transposase" in (f.label or ""))
    start, end = min(a for a, _ in gene.spans), max(b for _, b in gene.spans)
    finder = view_of(win, "Spacer Finder")
    win.editor.select(start, end)
    finder.reload()
    settle(12.0)
    finder.table.setCurrentCell(0, 0)
    finder.add()
    win.editor.select(start, end)
    finder.reload()
    settle(12.0)
    return win


def one_window():
    """Block 2: the same sequence seen at once as bases, as mapped reads and as primers with their checks."""
    win = window(DEMO / "pFG051_Chlor.gb",
                 split("v", [5200, 3800], pane("Alignment"), split("h", [5000, 5000], pane("Sequence"), pane("Primers"))))
    win.load_track(str(clone_bam()), quiet=True)
    settle(4.0)
    save(win, "one_window")


def data_kinds():
    """Block 3: one CDS, selected once, shown as reads, as bases and as its protein."""
    win = window(DEMO / "pFG051_Chlor.gb",
                 split("v", [4200, 5800], pane("Alignment"), split("h", [5200, 4800], pane("Sequence"), pane("Protein"))))
    win.load_track(str(clone_bam()), quiet=True)
    gene = next(f for f in win.editor.features if "Transposase" in (f.label or ""))
    start, end = min(a for a, _ in gene.spans), max(b for _, b in gene.spans)
    win.editor.select(start, end, feature=gene)
    sequence = view_of(win, "Sequence")
    sequence.ensure_visible(end)      # past the selection, then back to its start: it lands at the top of the view, not the bottom
    sequence.ensure_visible(start)
    settle(4.0)
    save(win, "data_kinds")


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
    panel = console(lines, *CELL)
    win = window(folder / f'{first["id"]}.gb')
    kld = [f for f in win.editor.doc.features() if (f.label or "").startswith("KLD-")]
    start = min(a for f in kld for a, _ in f.spans)
    end = max(b for f in kld for _, b in f.spans)
    win.editor.select(start, end)
    settle(0.5)
    view_of(win, "Sequence").ensure_visible(min(end + 160, win.editor.length - 1))
    settle(1.5)
    sequence = view_of(win, "Sequence")   # ensure_visible brings the primers to the bottom of the view: that is the piece to take
    opened = piece(sequence, *CELL, at=(0, max(sequence.height() - CELL[1], 0)))
    win.window().close()
    collage("agent", [[(panel, "The command line, as an agent uses it"),
                       (opened, "One of the ten designs, opened in the window")]])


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


PICTURES = {"hero": hero, "agent": agent, "local_files": local_files, "one_window": one_window,
            "data_kinds": data_kinds, "quality": quality, "power_tools": power_tools,
            "editor": editor, "map": multi_genome, "gibson": gibson, "primers": primers, "cas9": cas9,
            "align": local_align, "tracks": genome_tracks}


if __name__ == "__main__":
    theme.apply("light", remember=False)
    OUT.mkdir(parents=True, exist_ok=True)
    for name in sys.argv[1:] or PICTURES:
        PICTURES[name]()
