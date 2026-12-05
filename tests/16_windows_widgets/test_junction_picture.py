"""The picture the junction inspector draws: the two fragments one under the other, both strands, with the joint shaded in a band.

What matters here is what lands in the band column, because that is the claim the picture makes about which bases the two
fragments have in common. An overlap sits in both of them; a sticky end is staggered, and only one strand of each side
reaches across. It needs no window, but it reads the theme's colours, so it runs with the widget tests."""

import os
import random
import re

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest
from PySide6.QtWidgets import QApplication

from dnatelier_core import Document
import assembly as A
from assembly_panel import junction_picture
from editor import complement

WIDTH = lambda n: 7 * n          # a fixed-width font of 7 px a character: the dialog measures its own
NAME = lambda i: f"Fragment {i + 1}"


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


def dna(n, seed):
    r = random.Random(seed)
    while True:
        s = "".join(r.choice("ACGT") for _ in range(n))
        if not any(site in s for site in ("GGTCTC", "GAGACC", "CGTCTC", "GAGACG")):
            return s


def rows_of(html):
    """The picture's rows as (before the band, inside it, after it), tags and spacing taken out."""
    plain = lambda cell: re.sub(r"<[^>]+>", "", cell).replace("&nbsp;", " ").strip()
    return [tuple(plain(c) for c in re.findall(r"<td[^>]*>(.*?)</td>", row, re.S))
            for row in re.findall(r"<tr>(.*?)</tr>", html, re.S)]


def band_width(html):
    """The pixel width the picture gives the shaded column."""
    return int(re.search(r'<td[^>]*width="(\d+)"[^>]*bgcolor', html).group(1))


def test_16_07_an_overlap_the_two_fragments_share_fills_the_band_on_all_four_strands(app):
    src = Document.new_sequence("plasmid", dna(1000, 7))
    frags = [A.Frag("left", src, start=0, end=500), A.Frag("right", src, start=470, end=1000)]
    d = A.analyse(frags, 0, False)
    overlap = d.joints[0].seq
    assert len(overlap) == 30, "the 30 bases the two stretches already have in common"
    html = junction_picture(frags, d, 0, WIDTH, NAME)
    assert band_width(html) == WIDTH(30), "the band is exactly as wide as the bases it covers"
    middles = [mid for _, mid, _ in rows_of(html)]
    assert len(middles) == 4, "two strands of each fragment, and no primer made either end"
    assert middles == [overlap, complement(overlap)] * 2, (
        "both fragments carry the whole overlap, the bottom strand written under the top one")


def test_16_08_a_sticky_end_puts_the_overhang_on_the_one_strand_of_each_side_that_reaches_across(app):
    left = Document.new_sequence("left", dna(400, 11))
    right = Document.new_sequence("right", dna(400, 12))
    frags = [A.Frag("left", left), A.Frag("right", right)]
    A.auto_primers(frags, 1, False)   # Golden Gate: the overhang is cut, not shared
    d = A.analyse(frags, 1, False)
    over = d.joints[0].seq
    assert d.joints[0].kind == "overhang" and len(over) == 4
    html = junction_picture(frags, d, 0, WIDTH, NAME)
    assert band_width(html) == WIDTH(4), "the band is the overhang, no wider"
    middles = [mid for _, mid, _ in rows_of(html)]
    assert middles[0] == "" and middles[1] == complement(over), (
        "the left fragment's top strand stops before the overhang; its bottom strand carries it")
    assert middles[-2] == over and middles[-1] == "", (
        "the right fragment's top strand carries the overhang; its bottom strand starts after it")
