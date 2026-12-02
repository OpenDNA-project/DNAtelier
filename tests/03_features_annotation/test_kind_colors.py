"""The standard colour of each annotation type is declared once (colors.py); settings.ini holds only what the user changed, and the
colour picker remembers its recent custom colours there."""

import os
import tempfile

os.environ.setdefault("DNATELIER_DATA_DIR", tempfile.mkdtemp(prefix="dnatelier_test_"))

import colors
import editor
import tool_settings


def test_03_21_a_changed_type_colour_is_saved_alone_and_resetting_it_brings_the_default_back():
    try:
        assert editor.type_color("CDS").name() == colors.KIND_DEFAULTS["CDS"], "nothing changed: the declared default"
        assert colors.kind("no_such_type") == colors.DEFAULT_COLOR
        colors.set_kind("CDS", "#123456")
        assert editor.type_color("CDS").name() == "#123456"
        assert tool_settings.store().contains(f"{colors.TOOL}/kind_CDS")
        colors.set_kind("CDS", colors.KIND_DEFAULTS["CDS"])   # back to the default: nothing is kept for it
        assert not tool_settings.store().contains(f"{colors.TOOL}/kind_CDS")
        assert colors.kind("CDS") == colors.KIND_DEFAULTS["CDS"]
        tool_settings.store().setValue(f"{colors.TOOL}/kind_gene", "not a colour")   # a hand-edited file
        tool_settings._cache.pop(colors.TOOL, None)
        assert colors.kind("gene") == colors.KIND_DEFAULTS["gene"]
        # the recent custom colours: newest first, once each, at most RECENT
        colors.set_recent([])
        for i in range(colors.RECENT + 3):
            colors.remember(f"#0000{i:02x}")
        colors.remember("#000005")
        got = colors.recent()
        assert got[0] == "#000005" and len(got) == colors.RECENT and len(set(got)) == len(got)
        assert len(colors.SWATCHES) == 50 and len(set(colors.SWATCHES)) == 50
    finally:
        tool_settings.unset(colors.TOOL, "kind_CDS")
        tool_settings.unset(colors.TOOL, "kind_gene")
        colors.set_recent([])
