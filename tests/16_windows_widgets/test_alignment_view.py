"""The Alignment view's binned tracks (coverage, signals, GC %, dense tracks) are drawn over the bases their values were read for,
wherever in a base the view begins: a pan leaves the view starting partway through a base."""
import os
from html import escape

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest
from PySide6.QtCore import QPoint
from PySide6.QtWidgets import QApplication

import cli
import cli_tools
import genome_view
import hover
from sample_files import DEMO


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


def test_16_17_coverage_stops_and_starts_again_on_the_edges_of_a_deletion_when_the_view_begins_partway_through_a_base(app, monkeypatch):
    monkeypatch.setattr(cli_tools, "C", cli)
    ed, _ = cli_tools.track_editor(str(DEMO / "tutorial_clone.gb"), [str(DEMO / "tutorial_reads.bam")])
    a = ed.alignments[0]
    vs, ve = 4800.6, 4838.3   # the view of the report: a 28-bp stretch no read covers, the view starting 0.6 bp into a base
    counts = a.bam.pileup(a.seqid, int(vs), int(ve) + 1, 0, 0)
    empty = [int(vs) + i for i, c in enumerate(counts) if not sum(c[:5])]
    gap_start, gap_end = empty[0], empty[-1] + 1
    assert (gap_start, gap_end - gap_start) == (4808, 28)

    view = genome_view.GenomeView(ed)
    view.resize(1600, 700)
    view.show()
    view.set_view(vs, ve)
    c = view.canvas
    c.panel.vstart, c.panel.vend = vs, ve   # (set_view may round the window to the width)
    c.grab()   # (the first paint sizes the rows to what they hold: the second is laid out as layout_rows says)
    c.invalidate()
    image = c.grab().toImage()
    top, h = next((t, hh) for name, t, hh in c.layout_rows()[0] if name == a.name)
    background = image.pixelColor(int(c.x(gap_start + 14)), top + h - 2)

    def filled(x):
        return image.pixelColor(round(x), top + h - 2) != background

    cw = c.x(1) - c.x(0)
    assert cw > 30
    for x, inside in ((c.x(gap_start) - 4, True), (c.x(gap_start) + 4, False), (c.x(gap_end) - 4, False), (c.x(gap_end) + 4, True)):
        assert filled(x) == inside, (x, inside)
    view.close()


def test_16_18_hovering_a_clipped_read_shows_its_details_with_the_clipped_bases(app, monkeypatch):
    monkeypatch.setattr(cli_tools, "C", cli)
    ed, _ = cli_tools.track_editor(str(DEMO / "tutorial_clone.gb"), [str(DEMO / "tutorial_reads.bam")])
    view = genome_view.GenomeView(ed)
    view.resize(1600, 700)
    view.show()
    view.set_view(4790, 4850)   # the reads that stop at the 28-bp stretch no read covers: clipped there
    c = view.canvas
    c.grab()
    c.invalidate()
    c.grab()
    clipped = next((r, act) for r, act in c.hits if act[0] == "read" and "clipped" in act[3])
    rect, act = clipped
    tip = c.hover_target(rect.center().toPoint())
    assert isinstance(tip, hover.Text) and tip == escape(act[3])   # the view's own tooltip (Qt's is swallowed by HoverTips)
    assert c.hover_target(QPoint(c.left + 2, 5)) is None, "nothing over the ruler"
    view.close()