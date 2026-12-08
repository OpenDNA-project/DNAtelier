"""The guide, the changelog and the code must say the same thing: annexes against the registries they describe, views and commands against
the guide's headings, and the rule that a visible change edits the guide (see .claude/CLAUDE.md)."""
import re
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
GUIDE = (ROOT / "docs" / "guide" / "DNAtelier-guide.md").read_text(encoding="utf-8")
# "chapter 6", "chapter 7"...: the chapters the guide really has, for the footer of the quick-guide windows.
GUIDE_SECTIONS = {f"chapter {n}" for n in re.findall(r"^# Chapter (\d+):", GUIDE, re.M)}


def annex(letter):
    """The text of one annex of the guide, from its heading to the next annex."""
    start = GUIDE.index(f"# Annex {letter}:")
    end = GUIDE.find("\n# Annex ", start + 1)
    return GUIDE[start:end if end > 0 else len(GUIDE)]


def span_of(cell):
    """('1.0 to 2000') -> (1.0, 2000.0): the annex writes some whole numbers with a decimal, some without."""
    low, _, high = cell.partition(" to ")
    return (float(low), float(high)) if high else None


# Settings whose default and limits are read from the computer (the number of cores it has), so no number can be written
# in the annex: it says what they follow instead.
FROM_THE_MACHINE = {"CPU cores DNAtelier may use"}


def test_15_35_annex_d_lists_every_setting_with_its_default_and_range():
    """A setting added, or a default or limit changed, without the annex following would send a reader to a value the program no longer has."""
    import main
    import tool_settings
    assert main.new_window   # (importing main registers every setting)
    rows = {}
    for line in annex("D").splitlines():
        if line.startswith("| ") and line.count("|") >= 4:
            cells = [c.strip().replace("\\|", "|") for c in re.split(r"(?<!\\)\|", line.strip("|"))]   # (a pipe inside a cell is written \|)
            rows.setdefault(cells[0], []).append(cells)
    problems, seen = [], 0
    for tool, params in tool_settings.TOOLS.items():
        for p in params:
            if not p.shown:
                continue
            seen += 1
            default = ("on" if p.default else "off") if isinstance(p.default, bool) else str(p.default)
            wanted = {f"`{default}`"}
            if isinstance(p.choices, dict):
                wanted.add(f"`{p.choices.get(p.default, default)}`")
            mine = rows.get(p.label)
            if not mine:
                problems.append(f"{tool}: '{p.label}' has no row")
                continue
            if p.label in FROM_THE_MACHINE:   # its default and its range are this computer's, so the annex says what they follow
                if not any("this computer" in c[1] and "this computer" in c[2] for c in mine):
                    problems.append(f"{tool}: '{p.label}' depends on the computer, the annex gives a fixed value")
                continue
            if not any(c[1] in wanted for c in mine):
                problems.append(f"{tool}: '{p.label}' default is {default}, the annex says {[c[1] for c in mine]}")
            elif p.minimum is not None and p.maximum is not None and not isinstance(p.default, bool):
                if not any(c[1] in wanted and span_of(c[2]) == (float(p.minimum), float(p.maximum)) for c in mine):
                    problems.append(f"{tool}: '{p.label}' range is {p.minimum} to {p.maximum}, the annex says {[c[2] for c in mine]}")
    assert seen >= 50
    assert not problems, "\n".join(problems)


def test_15_36_every_view_tool_and_command_has_a_place_in_the_guide():
    """A view, tool or command added without a section would be a feature no reader can find."""
    import cli
    import workspace
    headings = "\n".join(re.findall(r"^#{1,3} (.+)$", GUIDE, re.M)).lower()
    names = [n for _, group in workspace.grouped_views() for n in group if n]
    assert len(names) >= 15
    assert [n for n in names if n.lower() not in headings] == []
    commands = cli.parser()._subparsers._group_actions[0].choices
    assert [c for c in commands if not re.search(rf"(DNAtelier-cli |`){re.escape(c)}[ `]", GUIDE)] == []


UI_WORDS = re.compile(r"\b(view|tool|tab|panel|window|menu|dialog|button)\b", re.I)


def needs_guide_edit(new_lines, changed_files):
    """The changelog lines (`Added:` / `Changed:` / `Removed:`, or a UI/UX item) that speak of what a user sees while the guide is not among the changed files."""
    if any(f.replace("\\", "/") == "docs/guide/DNAtelier-guide.md" for f in changed_files):
        return []
    return [l for l in new_lines if UI_WORDS.search(l)]


def test_15_37_a_changelog_line_about_something_visible_needs_a_guide_edit():
    """The rule of .claude/CLAUDE.md as a check: a new feature line that names a view, a tool or a window without a change in the guide is a feature shipped without its documentation.
    The rule itself runs on the branch's real diff when git has a base to compare with."""
    line = "- Added: a new Alignment view that colours reads"
    assert needs_guide_edit([line], ["app/x.py", "CHANGELOG.md"]) == [line]
    assert needs_guide_edit([line], ["docs/guide/DNAtelier-guide.md"]) == []
    assert needs_guide_edit(["- Fixed: a crash when the file is empty"], ["CHANGELOG.md"]) == []
    base = next((b for b in ("origin/main", "main") if subprocess.run(["git", "rev-parse", "--verify", "-q", b], cwd=ROOT, capture_output=True).returncode == 0), None)
    if base is None:
        pytest.skip("no base branch to compare with")
    diff = lambda *a: subprocess.run(["git", *a], cwd=ROOT, capture_output=True, text=True).stdout
    added = [l[1:].strip() for l in diff("diff", f"{base}...HEAD", "-U0", "--", "CHANGELOG.md").splitlines() if l.startswith("+") and not l.startswith("+++")]
    changed = diff("diff", f"{base}...HEAD", "--name-only").split()
    assert needs_guide_edit(added, changed) == [], "a new changelog line about a view or tool, and no edit of docs/guide/DNAtelier-guide.md on this branch"


def test_15_38_the_rule_and_the_pull_request_checkbox_are_written_down():
    """The sync rule and the checkbox are the only part of the system that a person or an agent reads: without them the checks above are the only guard."""
    claude = (ROOT / ".claude" / "CLAUDE.md").read_text(encoding="utf-8")
    assert "## The guide and the tutorial follow the code" in claude and "same commit" in claude.split("## The guide and the tutorial follow the code")[1].split("\n## ")[0]
    assert "guide and tutorial updated" in (ROOT / ".github" / "pull_request_template.md").read_text(encoding="utf-8").lower()

def test_15_39_every_view_tool_and_database_has_a_quick_guide_whose_anchor_is_in_the_guide():
    """The "?" of a pane reads view_help.ENTRIES: a view added without an entry would raise there, and an entry pointing at an
    anchor the guide lost would open the guide at nothing."""
    import view_help
    import workspace
    import db_tabs
    wanted = set(workspace.VIEWS) | set(workspace.TAB_TOOLS) | set(db_tabs.TITLES.values())
    assert wanted - set(view_help.ENTRIES) == set()
    assert set(view_help.ENTRIES) - wanted == set()
    for view, entry in view_help.ENTRIES.items():
        assert f'<a id="{entry.anchor}"></a>' in GUIDE, f"{view}: no {entry.anchor} in the guide"
        assert entry.section in GUIDE_SECTIONS, f"{view}: {entry.section} is not a chapter of the guide"
        assert entry.one_line.endswith("."), view
        assert entry.see and entry.do and entry.good, view
        assert all(len(keys) <= 30 for keys, _ in entry.controls), view
    # The views that are mostly a table all say how to sort and filter it: those controls are the same everywhere (data_table.py),
    # so they come from one list and must not be written again in the lines above it.
    for view in ("Features", "Primers", "Spacer Finder", "Local Align", "Detect ORFs", "Digest", "Detect Features",
                 "Plasmid Checkup", "Features Database", "Primer Database"):
        entry = view_help.ENTRIES[view]
        assert view_help.SORT_AND_FILTER[0] in entry.controls and view_help.SORT_AND_FILTER[1] in entry.controls, view
        assert not [line for line in entry.see + entry.do + entry.good if "column title to sort" in line], view
