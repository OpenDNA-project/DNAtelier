# `tests/test_project.py`

[← all test files](README.md) · source: [`tests/test_project.py`](../../tests/test_project.py)

## `test_release_metadata_and_exe_recipe_are_consistent`

**Result:** ✅ passed in 0.86 s · [line 23](../../tests/test_project.py#L23) · **Area:** Release packaging · **Checked against:** property/invariant · **Strength:** 🟡 adequate

**Why it matters:** Without it, a release could ship with mismatched version numbers (breaking the updater) or a Windows exe missing data files the app needs (parts library, tool settings, 3D viewer), which only shows up for users of the frozen build; or a missing or malformed changelog would reach the start page and the release description.

Checks project.py's version equals core/Cargo.toml and core/pyproject.toml and is major.minor.patch; URLs derive from REPO; name, author, update switch and file-type extensions are sane; every Path(__file__).with_name(...) data file is bundled by packaging/openDNA.spec and the spec's files exist; the icon is a valid multi-size .ico. Also checks CHANGELOG.md: the first section is Unreleased, a section exists for project.VERSION, every other section is '## x.y.z (date)' with Features, Bugfixes, UI/UX labels in that order, each with '- ' lines, and at most 3 Features lines.

| # | Input | Expected output |
|---|---|---|
| 1 | project.VERSION, Cargo.toml version, pyproject.toml version | all equal and match \d+.\d+.\d+ |
| 2 | REPO and derived URLs | owner/name; REPO_URL = https://github.com/REPO; ISSUES_URL, RELEASES_URL, LATEST_RELEASE_API built from it; all https, no spaces |
| 3 | NAME, AUTHOR, UPDATES_ENABLED | NAME == 'openDNA'; AUTHOR not blank; UPDATES_ENABLED is bool |
| 4 | FILE_TYPES | non-empty; each key starts with '.', lower case, no spaces, label non-blank |
| 5 | Scan app/*.py for Path(__file__).with_name("x") | finds at least parts, sponsors.json, tools.toml, vendor; each name appears quoted in the spec; spec bundles vendor/3Dmol-min.js and its LICENSE |
| 6 | Paths named in the spec as APP/... or ROOT/...; fixed list of data files | all exist |
| 7 | packaging/openDNA.ico header and directory | type 1 icon; each entry square, 32 bpp, inside the file; sizes include 16, 32, 48, 256 |
| 8 | CHANGELOG.md headings and section bodies | first heading Unreleased; project.VERSION has a section; others '## x.y.z (YYYY-MM-DD)'; labels from Features/Bugfixes/UI/UX in order, each with '- ' lines; Features at most 3 lines |

**Review notes:**

- Not a test of DNA editing; it is a release-hygiene check. Relevant for packaging but could be marked as such.
- The bundling check is text matching on the spec ('"name"' appears anywhere), so a name mentioned but not actually bundled would pass.
- Only catches data files reached through the exact with_name("...") pattern.
- The changelog check is about shape only: it cannot know that a line is true or that a user-visible change was written down.

**Fixed by the audit of November 2026:**

- 13 Nov 2026: gap closed. The proposed checks were added, pass on the current code and fail under the mutation that slipped through before. Was: 'every data file the app reads is bundled by the spec' is a substring test ('"name"' in SPEC): a name in a comment, a hiddenimports list or an excludes list satisfies it, so a frozen exe missing tools.toml would ship.

## `test_the_function_index_lists_every_function_as_it_stands`

**Result:** ❌ failed in 0.43 s · [line 109](../../tests/test_project.py#L109) · **Area:** Repository and release metadata · **Checked against:** round-trip/self-consistency · **Strength:** 🟡 adequate

> AssertionError: run scripts/function_index.py and commit docs/FUNCTIONS.md<br>assert 1 == 0<br> +  where 1 = <function main at 0x0000021397EA9940>(['--check'])<br> +    where <function main at 0x0000021397EA9940> = <module 'function_index' from 'D:\\GitHub_Projects\\openDNA\\scripts\\function_index.py'>.main

**Why it matters:** Without it, docs/FUNCTIONS.md - the page an agent reads before writing a helper - would quietly describe an older program, and agents would write second copies of functions that already exist, which is how the window, the command line and the tests drift apart.

Checks that the generated function index is the code as it stands: regenerating it from app/ and core/src/lib.rs produces exactly the committed page, the page says it is generated, every public function of primer_panel.py appears in it with its signature, and the one primer ruleset (score, intrinsic_checks) is findable there.

| # | Input | Expected output |
|---|---|---|
| 1 | function_index.main(['--check']) | 0: the page on disk equals what the code produces now |
| 2 | the page's text | contains 'do not edit' |
| 3 | every signature function_index.python_functions() finds in primer_panel.py | each appears in the page, in backticks |
| 4 | 'score(checks)' and 'intrinsic_checks(sequence, core=None)' | both in the page |

**Review notes:**

- Proves the page matches the generator, not that the generator describes every function well: a function with no docstring is listed as "(no description)" and still passes.

## `test_old_data_folder_is_copied_once`

**Result:** ✅ passed in 0.03 s · [line 123](../../tests/test_project.py#L123) · **Area:** Data folder migration · **Checked against:** hand-computed · **Strength:** 🟡 adequate

**Why it matters:** Without it, users upgrading from the program's old name could lose their primers and settings, or a later start could overwrite their new data with the old copy.

Checks copy_old_data copies the old-name data folder to the new location when the new one does not exist, leaves the old folder in place, never copies over an existing new folder, and returns False when there is no old folder.

| # | Input | Expected output |
|---|---|---|
| 1 | Old folder with primers.tsv and logs/, no new folder | returns True; new primers.tsv has the same text and logs/ exists; old primers.tsv still there |
| 2 | New primers.tsv changed, call again | returns False; new file still 'changed' |
| 3 | Target with no old sibling folder | returns False |

**Review notes:**

- Lives in test_project.py (release metadata) though it is about primer_db's data migration.
- The copy-error path (half copy returns False) is not tested.

## `test_welcome_slots_hold_four_and_expire`

**Result:** ✅ passed in 0.03 s · [line 137](../../tests/test_project.py#L137) · **Area:** Welcome page · **Checked against:** hand-computed · **Strength:** 🟡 adequate

**Why it matters:** Without it, the naming vote on the welcome page could ship with a broken link, a missing picture or a fifth slot silently dropped, or stay up after its end date; or the page could open at every start (or never) instead of once a day.

Checks sponsors.load returns four filled slots with an https link, a button, a 'sends' text and existing pictures, empties slots after their 'until' date, and keeps the old behaviour (padded to three, never expiring, SPONSORED heading) for a file without those keys; then that the page is due at startup once a day by default and at every start when the user asks.

| # | Input | Expected output |
|---|---|---|
| 1 | load on 2026-12-31 (the last day) | 4 slots, each with name, https url without spaces, button, sends, and image files that exist |
| 2 | load on 2027-01-01 | [{}, {}, {}, {}] |
| 3 | A file with one slot {name: A} and no heading | ([{name: A}, {}, {}], '', 'SPONSORED') |
| 4 | due() with no saved state; then last_shown = today; then every_start = True | True (every_start False); False; True |

**Review notes:**

- Does not check the card drawing or the click on the picture (no widget tests); the page was only rendered once offscreen by hand.
- Does not detect a placeholder form link (FORM_ID) left in sponsors.json.

## `test_buttons_have_readable_roles_and_title_case_labels`

**Result:** ❌ failed in 0.67 s · [line 161](../../tests/test_project.py#L161) · **Area:** Interface · **Checked against:** hand-computed · **Strength:** 🟡 adequate

> AssertionError: [('codon_tools.py', 'Draw again')]<br>assert not [('codon_tools.py', 'Draw again')]

**Why it matters:** Without it, a blue or red button could get letters too faint to read, a status line could drift from the app's one style, and new buttons, menu items or window titles could drift back to mixed-case labels.

Checks button_style.title_case on hand-written labels (small words, verbs with up, extensions, qualifiers, file and tool names), status_html for each level, that every colour role of a button has white letters at 4.5 to 1 or better on its fill, hover and pressed colours in both themes, and that every label written as a literal in app/ (buttons, menu items and menus, window titles, message and file dialog titles) is already in Title Case.

| # | Input | Expected output |
|---|---|---|
| 1 | title_case('save pair to primer database…') | 'Save Pair to Primer Database…' |
| 2 | title_case('use for off-target checks') | 'Use for Off-target Checks' |
| 3 | title_case('Install pLannotate…') | unchanged (inner capital kept) |
| 4 | title_case('+ file'); title_case('Of the') | '+ File'; 'Of the' |
| 5 | title_case('move up'); title_case('save as…'); title_case('check with IDT') | 'Move Up'; 'Save as…'; 'Check with IDT' |
| 6 | title_case('export as GenBank (.gb)…'); title_case('update /translation now') | 'Export as GenBank (.gb)…'; 'Update /translation Now' |
| 7 | title_case('open hub.txt for table2asn') | 'Open hub.txt for table2asn' |
| 8 | status_html('3 < 4'); status_html('Every junction fits', 'ok'); status_html('No product', 'bad') | '3 &lt; 4'; green span with '✓ '; red span starting '✗ ' |
| 9 | contrast of primary/danger _text on base, _hover, _pressed, light and dark | >= 4.5 each |
| 10 | every label in app/*.py, parsed with ast: the first text of QPushButton/addButton/addAction/QAction/addMenu/setWindowTitle (both branches of a conditional), main.py's action(menu, label), and the title of QMessageBox/QInputDialog/QFileDialog calls | equal to its title_case |

**Review notes:**

- A label built in an f-string, held in a name, or set with setText() is not seen.
- Does not check where the buttons sit or set_ready's tooltips (no widget tests); the layouts were checked on the guide screenshots.

## `test_no_code_derives_the_hull_of_a_feature_from_its_spans_outside_units`

**Result:** ✅ passed in 0.05 s · [line 217](../../tests/test_project.py#L217) · **Area:** Project checks · **Checked against:** property/invariant · **Strength:** 🔴 weak

**Why it matters:** A tool could compute where a feature starts and ends with its own min/max over the parts and get a feature through the origin wrong, as each tool once did separately.

Scans the app modules (not units.py) for a min() or max() over the spans of a feature and fails when it finds one: units.extent is the only place that does it.

| # | Input | Expected output |
|---|---|---|
| 1 | every app/*.py line other than in units.py, searched with the pattern min\|max(... for ... in x.spans) | no match |

**Review notes:**

- A text pattern: a hull written another way (a loop, sorted()[0]) passes; it guards the habit, not the result.
- A one-line min/max with a bracket inside the generator is not matched.
