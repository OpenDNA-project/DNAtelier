"""The Protein view's tracks under the letters."""
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest
from PySide6.QtWidgets import QApplication

import domains
from protein import BLOCK, MARGIN, PER_LINE, index_at, layout, offset_of
from protein_tracks import GAP, ROW, TrackText


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


def test_16_27_a_second_row_of_domains_gives_the_lines_room_for_it_with_the_same_tracks(app):
    text = TrackText(offset_of, index_at, lambda: None, PER_LINE, BLOCK, MARGIN)
    text.protein = "A" * 60
    text.setPlainText(layout(text.protein))
    bar = lambda lane: domains.Bar(domains.Domain("d", "UniProt", "P1", "domain", 1, 5), lane, 0, 4, [(0, 15)], 1)
    room = lambda: text.document().firstBlock().blockFormat().bottomMargin()
    text.domains = [bar(0)]
    text.set_tracks(["Selection", "Domains"])
    one = room()
    text.domains = [bar(0), bar(1)]   # (the view sets the bars first, then the same list of tracks)
    text.set_tracks(["Selection", "Domains"])
    assert room() - one == ROW + GAP
