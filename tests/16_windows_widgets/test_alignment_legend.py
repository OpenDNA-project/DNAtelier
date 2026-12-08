"""The legend of the Alignment view (its "?" button): what it holds and which colouring group it opens."""
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest
from PySide6.QtWidgets import QApplication, QLabel

import alignment_legend
import genome_view
import tool_settings
from alignment_legend import Fold, Sample


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


def test_16_16_the_alignment_legend_draws_each_mark_with_the_current_thresholds_and_opens_the_group_in_use(app):
    tool_settings.set_value("Alignments", "variant_pct", 25)
    tool_settings.set_value("Alignments", "consensus_pct", 90)
    tool_settings.set_value("Alignments", "color_by", "Pair orientation & insert size")
    body = alignment_legend.build(genome_view)
    text = " ".join(w.text() for w in body.findChildren(QLabel))
    assert "over 25 % of the reads differ" in text and "over 90 % of the reads differ" in text, "the thresholds are the settings'"
    assert "clipped end" in text and "reads break here" in text, "the clipped end and the break mark are told together"
    assert len(body.findChildren(Sample)) >= 20, "every line has its drawing"
    folds = {f.button.text(): f.body.isHidden() for f in body.findChildren(Fold)}
    assert folds == {"Read colours by pair orientation and insert size": False, "Read colours by strand": True}
    tool_settings.set_value("Alignments", "color_by", "Strand")
    body = alignment_legend.build(genome_view)   # (kept: a widget with no owner is deleted with its last reference)
    folds = {f.button.text(): f.body.isHidden() for f in body.findChildren(Fold)}
    assert folds == {"Read colours by pair orientation and insert size": True, "Read colours by strand": False}
