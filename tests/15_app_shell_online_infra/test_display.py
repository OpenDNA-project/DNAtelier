"""What the window shows, as opposed to what the file holds.

These tests used to sit in test_documents.py beside "saving never damages a file", which made neither easy to find. They
are about the view: which features are laid out when a display switch changes, how many of each kind there are, whether
label text stays readable on any colour, and the order a table sorts its rows in. None of them reads or writes a sequence
file for its own sake.
"""

import os
import tempfile
from pathlib import Path

os.environ.setdefault("DNATELIER_DATA_DIR", tempfile.mkdtemp(prefix="dnatelier_test_"))
ROOT = Path(__file__).resolve().parents[2]

from dnatelier_core import Document
import exports
from editor import Editor


def grouped_genbank(path):
    """1,200 bp with six genes (each a gene + CDS sharing a /locus_tag), a misc_feature in gene F and one in no gene."""
    feats = []
    for i, name in enumerate("ABCDEF"):
        s = 1 + i * 180
        loc = f"{s}..{s + 149}" if i % 2 == 0 else f"complement({s}..{s + 149})"
        feats.append(f"     gene            {loc}\n                     /locus_tag=\"T_{name}\"\n                     /gene=\"gen{name}\"")
        feats.append(f"     CDS             {loc}\n                     /locus_tag=\"T_{name}\"\n                     /label=cds{name}")
    feats.append("     misc_feature    901..920\n                     /locus_tag=\"T_F\"\n                     /label=tagF")
    feats.append("     misc_feature    1101..1150\n                     /label=lonely")
    seq = ("ATGAAACGCATTAGCACCACC" * 60)[:1200]
    origin = "\n".join(f"{i + 1:>9} " + " ".join(seq[j:j + 10] for j in range(i, min(i + 60, 1200), 10))
                       for i in range(0, 1200, 60))
    path.write_text("LOCUS       groups      1200 bp    DNA     linear   UNK 01-JAN-1980\nFEATURES             Location/Qualifiers\n"
                    + "\n".join(feats) + "\nORIGIN\n" + origin + "\n//\n")
    return path


def test_15_01_display_switches_and_kind_counts(tmp_path):
    """A display switch (CDS only, hide a type) lays the features out
    again without reading them all from the core again, and keeps the Local Align hits; the count of each type follows
    the edits; a feature on another record (no base here) opens, is listed and found, draws nothing, cuts nothing, and saves
    word for word."""
    ed = Editor(Document(str(grouped_genbank(tmp_path / "g.gb"))), tmp_path / "g.gb")
    assert ed.kind_counts == {"gene": 6, "CDS": 6, "misc_feature": 2}
    ed.query_hits = ["a hit"]
    reads = []
    real = ed.doc.features
    ed.doc = type("Spy", (), {"__getattr__": lambda s, k: getattr(real.__self__, k),
                              "features": lambda s: reads.append(1) or real()})()
    ed.set_display(hidden_kinds={"misc_feature"})
    assert not reads and ed.query_hits == ["a hit"]
    assert not any(f.kind == "misc_feature" for f in ed.shown)
    assert ed.cds_only and not any(f.kind == "gene" for f in ed.shown), "CDS only: a gene that is exactly its CDS is not drawn"
    ed.set_display(cds_only=not ed.cds_only)
    assert not ed.cds_only and sum(f.kind == "gene" for f in ed.shown) == 6, "switched off: the 6 genes are drawn again"
    ed.set_display(hidden_kinds=())
    assert not reads and any(f.kind == "misc_feature" for f in ed.shown)
    ed.doc = real.__self__
    ed.add_features([("repeat_region", "1001..1010", [("label", "r")])])
    assert ed.kind_counts["repeat_region"] == 1 and ed.kind_counts["gene"] == 6
    # a feature on another record (no base here) opens, is listed and found, draws nothing, cuts nothing, and saves word for word
    remote = tmp_path / "remote.gb"
    remote.write_text("LOCUS       t                        200 bp    DNA     circular UNK 01-JAN-1980\nFEATURES             Location/Qualifiers\n"
                      "     gene            J00194.1:100..202\n                     /label=\"far\"\n"
                      "     gene            1..10\n                     /label=\"near\"\nORIGIN\n        1 " + "acgt" * 50 + "\n//\n")
    ed = Editor(Document(str(remote)), remote)
    far = next(f for f in ed.features if f.label == "far")
    assert far.spans == [] and [f.label for f in ed.shown] == ["near"]
    assert [f.label for f in ed.features_cut_at(0)] == [] and [f.label for f in ed.features_cut_at(5)] == ["near"] and not ed.features_cut_at(30)
    assert ed.lookup("far") == (0, 0, far.index) and ed.find("far", -1) == (0, 0, far.index)
    ed.select_feature(far.index)
    assert all("far" not in text for text in (exports.bed_text(ed), exports.gff3_text(ed), exports.tbl_text(ed)))
    ed.doc.write_genbank(str(tmp_path / "remote2.gb"))
    assert [f.location for f in Document(str(tmp_path / "remote2.gb")).features()] == ["J00194.1:100..202", "1..10"]


# ---- drawing ------------------------------------------------------------------------------------------------------------------

def test_15_02_label_text_is_black_or_white_by_contrast_and_always_readable():
    from itertools import product
    from PySide6.QtGui import QColor
    from editor import contrast, text_color_on
    assert round(contrast(QColor("black"), QColor("white")), 6) == 21.0   # the definition's own value
    worst = 21.0
    for r, g, b in product(range(0, 256, 15), repeat=3):   # the colour cube on an 18 x 18 x 18 grid
        c = QColor(r, g, b)
        pick, other = (QColor("black"), QColor("white")) if text_color_on(c).lightness() == 0 else (QColor("white"), QColor("black"))
        assert contrast(pick, c) >= contrast(other, c)   # the better of the two
        worst = min(worst, contrast(pick, c))
    assert worst >= 4.5   # WCAG AA for text, for every colour
    assert text_color_on(QColor("#ffeb3b")).lightness() == 0 and text_color_on(QColor("#0d47a1")).lightness() == 255   # a light yellow, a dark blue
    assert text_color_on(QColor(0, 160, 224)).lightness() == 0   # a mid blue: a brightness threshold gave it white letters at 3.0 to 1


def test_15_03_table_sort_key_puts_numbers_in_order_before_words():
    from data_table import sort_key
    cells = ["1,200 bp", "95 bp", "10 bp", "–", "NC_000913", "2013-09-26", "94 % (protein)", "5,859–5,902 ←", "5,704–5,808 →", "Zeta", "alpha", ""]
    ordered = sorted(cells, key=sort_key)
    assert ordered[:7] == ["10 bp", "94 % (protein)", "95 bp", "1,200 bp", "2013-09-26", "5,704–5,808 →", "5,859–5,902 ←"]   # by the first number, not the text
    assert ordered[7:] == ["", "alpha", "NC_000913", "Zeta", "–"]   # then the words, without case: empty first, a dash placeholder last
    assert sort_key("1,200 bp") > sort_key("95 bp") > sort_key("10 bp")   # thousands commas are read
    assert sort_key("1,2")[1] == 1.0 and sort_key("1,2345")[1] == 1.0 and sort_key("12,345.6 kb")[1] == 12345.6   # a comma is one only before three digits
    assert sort_key("1,2") < sort_key("3") < sort_key("12")   # (was read as 12)
    assert sort_key("2013-09-26") < sort_key("2013-10-01")   # equal first number: the text decides, and an ISO date sorts as a date
    assert sort_key("-5 bp") < sort_key("3 bp")
