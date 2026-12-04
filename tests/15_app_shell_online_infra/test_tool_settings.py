"""Tool settings (app/tool_settings.py): a command line value lasts one run, a saved value beyond its limits is read within them, and
settings that limit each other are brought back in range."""

import pytest
from user_error import UserError


def test_15_30_tool_settings_override_limits_and_checks():
    """A run's value is never saved and the outer one comes back; a saved value beyond its limits is read within them; settings
    that limit each other are brought back in range on read (and on OK, saying what changed), a missing genome file is refused."""
    import checkup
    import primer_db
    import tool_settings
    from primer_db import BINDING, PCR
    key = (checkup.TOOL, "min_promoter")
    with tool_settings.override({key: 41}):
        with tool_settings.override({key: 42}):
            assert tool_settings.value(*key) == 42
        assert tool_settings.value(*key) == 41
    assert key not in tool_settings._overrides and tool_settings.value(*key) != 41
    saved = tool_settings.store()
    try:
        # --- beyond the limits (a hand-edited file), and settings that contradict each other ---
        for k, v in (("seed", 99), ("exact_3p", 40), ("mismatches", 7)):
            saved.setValue(f"{BINDING}/{k}", v)
        tool_settings._cache.clear()
        assert primer_db.binding() == (30, 30, 0), "seed at its maximum; exact 3' bases at most the seed; no room left for a mismatch"
        values = {"seed": 15, "exact_3p": 20, "mismatches": 5, "genome_check": True, "genome": ""}
        note = tool_settings.CHECKS[BINDING](values)
        assert (values["exact_3p"], values["mismatches"]) == (15, 0) and "exact 3′ bases lowered to 15" in note
        assert tool_settings.CHECKS[BINDING]({"seed": 15, "exact_3p": 3, "mismatches": 2, "genome_check": False, "genome": ""}) == ""
        with pytest.raises(UserError, match="no file"):
            tool_settings.CHECKS[BINDING]({**values, "genome": "no_such_genome.fa"})
    finally:
        for tool in (PCR, BINDING):
            saved.remove(tool)
        tool_settings._cache.clear()
