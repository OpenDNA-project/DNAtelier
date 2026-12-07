# Working on DNAtelier

## Python: use the repo-local `.venv`

The tests need PySide6 **and** `dnatelier_core`, the compiled Rust core. Only the `.venv` at the repo
root has both (Python 3.12, created with `uv`). On this machine it is:

```
D:\GitHub_Projects\DNAtelier\.venv\Scripts\python.exe
```

Call that interpreter by its full path (from the repo root: `.venv\Scripts\python.exe`). A bare
`python` on PATH is the plain uv-managed 3.12 with none of the project's packages, so imports fail
in ways that look like broken code rather than a missing environment.

```bash
# tests (what CI runs)
.venv\Scripts\python.exe -m pytest -q tests

# one category folder, one file, or one test
.venv\Scripts\python.exe -m pytest -q tests/09_assembly_cloning
.venv\Scripts\python.exe -m pytest -q tests/09_assembly_cloning/test_assembly.py

# lint (also in CI)
.venv\Scripts\python.exe -m pyflakes app tests

# the Rust side (from core/, as CI does); PYO3_PYTHON must name the venv's interpreter
cd core && PYO3_PYTHON="D:\GitHub_Projects\DNAtelier\.venv\Scripts\python.exe" cargo test
```

The suite is about 300 tests (Python and Rust). Only the tests of category 16 (`tests/16_windows_widgets/`) build a window or widget, offscreen
(`QT_QPA_PLATFORM=offscreen`), each in a process of its own (`tests/16_windows_widgets/conftest.py`: showing a window next to the windows the other
tests leave open crashes Qt); every other test stays below the window. A test that needs a widget goes in category 16, and a rule or
calculation a widget uses is tested without the widget in its own category. The Python tests take about a minute.

### Where a test goes, and what it is called

Tests are in numbered categories. A Python test lives in `tests/CC_category/test_<topic>.py` and is named `test_CC_NN_what_it_does`;
a Rust test stays beside its code in `core/src/*.rs` and is named `tCC_NN_what_it_does`. `CC` is the category, `NN` counts the tests of
that category, Python and Rust together, with no gap and no repeat. The categories (their folder names are in `CATEGORIES` in
`scripts/test_report.py`): 01 file formats and I/O, 02 editing and history, 03 features and annotation, 04 genetic code and codons,
05 proteins, 06 primers, 07 search and alignment, 08 restriction enzymes, 09 assembly and cloning, 10 CRISPR, 11 synthesis,
12 reads and variants, 13 plasmid checkup, 14 agent command line, 15 app shell, online services and release, 16 windows and widgets.
A new test takes the next number of its category; deleting one renumbers the ones after it (rename the functions, the report entries and
anything that cites them). Test file names are unique across the folders. Helpers shared by several files are in `tests/`
(`sample_files.py`, `made_sequences.py`, `genbank_check.py`, `bam_files.py`, `conftest.py`, which also puts `app/` on the import path): never import one test
file from another. Extend the test whose role fits rather than adding a new one.

`scripts/test_changed.py` runs test files in parallel and needs `pytest-xdist`, which is installed
in `.venv`.

### Recreating the environment

```bash
uv venv --python 3.12 .venv
uv pip install --python .venv\Scripts\python.exe -r requirements.txt pytest pytest-timeout pytest-xdist pyflakes biopython pyyaml ViennaRNA primer3-py
```

Then rebuild the core (below). Do not run `uv init` in the repo: it creates a stub `pyproject.toml`
pinned to a newer Python.

### Rebuilding `dnatelier_core`

It is compiled from `core/` into the environment, so after any change under `core/src` it must be
rebuilt or Python keeps importing the old module and the change appears to do nothing:

```bash
.venv\Scripts\python.exe -m maturin develop -m core/Cargo.toml --release
```

`maturin develop` insists on a virtualenv: set `VIRTUAL_ENV` to the `.venv` path first (that is all
`DNAtelier-test.bat` does before calling it). CI builds a wheel instead — see
`.github/workflows/ci.yml`.

`D:\GitHub_Projects\DNAtelier-test.bat` — one directory **above** the repo, so not version-controlled —
is the dev launcher: it rebuilds the core and opens the app on `demo/BW25113_2026.gb`. It locates the
repo and `.venv` relative to itself; keep it and this file in agreement.

## The changelog: every feature and fix adds a line

`CHANGELOG.md` is the one place that says what changed in each version. The start page shows the running version's section at every opening
("Full changelog..." opens the whole file), and the same section is the release description on GitHub (the text the updater shows).

Whenever you add a feature or fix a bug a user can see, in the same change add one line under `## Unreleased` (top of the file), under the right label:

- **Features**: `Added:`, `Changed:` or `Removed:` plus the line. One item per feature, as many items as needed; an item is at most 3 lines long (do not pack several features into one item).
- **Bugfixes**: one line per fix, what no longer goes wrong.
- **UI/UX**: one line per change of the interface (layout, menus, labels, colours).

Succinct, in the user's words, no file or function names. Not for refactors, tests, CI or docs. A label with no line is left empty.
At release, rename `## Unreleased` to `## x.y.z (YYYY-MM-DD)`, drop its empty labels, add a fresh empty `## Unreleased`, and paste the
version's section (without the `##` line) into the GitHub draft above **Downloads.**. `tests/15_app_shell_online_infra/test_project.py` checks the shape.

## The guide and the tutorial follow the code

A change a user can see (a view, a tool, a menu entry, a shortcut, a setting, a command of `DNAtelier-cli`) edits, in the same commit:
the section of `docs/guide/DNAtelier-guide.md` it touches (then `scripts/make_guide_toc.py` and `scripts/make_guide_html.py`), the step of
chapter 0 (the tutorial) it touches, and its changelog line. Annexes A, C, D and F are checked against the code by
`tests/15_app_shell_online_infra/test_guide_sync.py`: a failure there names the row to fix. A pull request says in its checklist
whether the guide and tutorial were updated or the change is not relevant; `/code-review` reads this rule.

## The test report: keep it in step with the tests

`tests/report.html` is the owner's way of checking that every test is relevant, and it is the only record of what each test
does. It lists each test (Python and Rust) by category with why it matters, its inputs, the output it expects, what that answer is
checked against, a strength rating, review notes and the result of the last run. The page and the written descriptions are in that one
file: the descriptions are the JSON block `<script type="application/json" id="data">` at its end, one entry per test id.
`scripts/test_report.py` keeps the rest of the block in step with the code and the latest run.

Whenever you add, rename, merge, delete or substantially change a test (Python `def test_*` or Rust `#[test]`), in the same change:

1. Edit its entry in the data block of `report.html` (`id` is `tests/CC_category/<file>.py::<name>` or `core/src/<file>.rs::tests::<name>`).
   Fields: `area`; `role` (one sentence: what would break unnoticed for a user without this test);
   `purpose`; `cases` (list of `{"input", "expected"}`, concrete values, in the order the test runs
   them); `oracle` (one of `hand-computed`, `independent implementation`, `in-test reference model`,
   `property/invariant`, `round-trip/self-consistency`, `regression value`, `smoke`); `strength`
   (`strong`, `adequate`, `weak`; be honest); `issues` (review notes, may be empty).
   Remove the entries of deleted tests. When a note names a test that has since been renamed or merged, update the note.
2. Run both suites and refresh the page, then commit it with the change:

```bash
.venv\Scripts\python.exe scripts/test_report.py --run
```

The script runs `pytest` and `cargo test` (the latter with the venv's interpreter as `PYO3_PYTHON`), rewrites `report.html` in place and
prints the counts. It also lists the tests that have no description, the entries whose test no longer exists, and any numbering
mistake: all three must be empty, and it exits 1 otherwise or when a test fails. Never commit `junit.xml` or `cargo.txt`: the script keeps
its outputs in a temporary folder.

## A Qt failure that is the version, not the code

The assembly panel's popup menus (choosing a fragment's source, right-click on a fragment) work on PySide6 6.12 (what `.venv` has);
the same kind of menu failed on 6.8.3 with
`RuntimeError: Internal C++ object (QMenu) already deleted` — a garbage-collection difference in Qt,
not a bug in the app. `requirements.txt` only asks for `>=6.8`, so a fresh install can land on a
version that fails. Check the PySide6 version before chasing that error in the code.

## Whole-project cleanup passes (/simplify, /code-review)

Mistakes made on the last one, and what to do instead:

- **Split the files across subagents by line count, and tell each to read every file in full.** Given
  a long list, agents read two or three files, reported "already tight" and skipped the rest. Keep a
  group to about 3000 lines and ask for the list of files actually read.
- **Rebuild the core, then run everything on the final tree.** After any `core/src` change run
  `maturin develop` (see above) before pytest, or Python tests the old Rust. Run pytest, pyflakes and
  `cargo test` after the last agent finishes, not while others are still editing.
- **Look for edit typos.** An agent left `full =editor...` and `dialog =StructureDialog(...)` (no space
  after `=`); pyflakes does not catch it. Grep the diff for `=[A-Za-z]` on added lines.
- **Keep the line endings.** The files are CRLF; an edit that writes LF shows as `LF will be replaced
  by CRLF` warnings in git. If a diff shows whole-file changes, that is why.
- **Some duplicates are deliberate; leave them:**
  - `is_frozen()` in both `file_assoc.py` and `updater.py`: tests monkeypatch `file_assoc.is_frozen`.
  - `genes.site_location`: a lazy-import wrapper that avoids a circular import with `editor`.
  Before deleting a "dead" function or merging module-level names, grep `tests/`, `scripts/` and
  `docs/` for it.
- **Few widget tests exist** (category 16: the sequence view's sites), so most UI-only refactors (icons, structure view, map view) are
  checked by reading only. Say so in the report instead of calling them tested.
- **Commit `report.html` untouched only when no test changed.** A pure refactor needs no report
  refresh; adding or renaming a test does (see above).

## Before you write a helper: the function index

`docs/FUNCTIONS.md` lists every public function of `app/` and of the Rust core with the first line of its docstring. Search it
before adding a helper: a second copy of a function is how the window, the command line and the tests drift apart. It is
generated, never edited by hand, and `tests/15_app_shell_online_infra/test_project.py` fails when it is stale, so a change that adds, renames or removes
a function rebuilds it in the same change:

```bash
.venv\Scripts\python.exe scripts/function_index.py
```

Primer scoring in particular is one ruleset: `primer_panel.intrinsic_checks` / `specificity_checks` / `score`, with every
limit a setting. The PCR designer, the Primers panel, KLD and the Assembly oligos all call them; never write a second scorer.

## Where a setting goes

`app/storage.py` is the one place that knows the folders (its docstring lists what is in each): `data_dir()` (roaming on Windows) holds
three files and the user's data, `local_dir()` (not roaming) the downloads, logs and installed tools. Plus the keyring and the open file:

- **A choice the user makes** (a tool's parameter): a `Param` registered with `tool_settings.register`, read with `tool_settings.value`,
  saved with `tool_settings.set_value`. It lands in `settings.ini` with its default, limits and Settings page. Every choice has a
  place in Settings, even one also made from a menu (the theme, Open Files in Tabs): the menu and the page then follow each other
  (`main._follow_settings`). `Param(..., shown=False)` only for a choice a box of its own shows on the page (`register_page`: the
  codon usage table, the Features Database sources).
- **What the interface remembers** (window size, column widths, a dialog's last choices, the updater's dates): `storage.window_state("<group>")`,
  one group per part, in `window.ini`. Tests delete this file before each test.
- **History** (recent files, recent background genomes, the Terminal's commands): `storage.recent_store()`, in `recent.ini`.
- **A download, a log or an installed tool**: a folder of `storage.local_dir()` (add its name to `storage.LOCAL`).
- **Secrets** (API keys, logins): `secret_store`, never a file.
- **What belongs to one open file** (hidden primers and sites, display switches, tracks): an attribute of the `Editor`, gone when the file
  closes; `exports.project_meta` saves it in a `.dnatelier` project.
- **A value given on the command line**: `tool_settings.override`, never written.

Never open a new `.ini` or JSON file for settings, and never write the program's name into a path, a registry key or a keyring
entry: use `project.NAME`. When a saved key is renamed, changes meaning or moves to another
file, raise `tool_settings.FORMAT` and convert the older layout in `stamp_format`.

## The command line for agents

`app/cli.py` (`.venv\Scripts\python.exe -m app.cli ...`; installed as `DNAtelier-cli.exe`, a console build of the same bundle, see `packaging/DNAtelier.spec`)
runs the same functions as the windows with no window: `inspect`, `feature`, `region`, `skills`; the batches `kld`, `pcr`, `recombineering`, `codon`, `gibson`
(each `check` then `run`, a table of rows in, files out); the read-only analyses in `app/cli_tools.py` (`sites`, `guides`, `repeats`, `search`, `align`, `msa`,
`checkup`, `annotate`, `variants`, one JSON answer, no `check`/`run`); `export`, `order` (files) and `ncbi` (the only one that uses the network). Each function has
a recipe for agents in `app/agent/skills/<name>.md` (layout: see `kld.md`); `app/agent/index.md` holds the rules common to all.

When you add or change a function a user can run:

- Do not copy a panel's defaults or orchestration into `cli.py`: put them in the compute module (`kld.DEFAULT_TM`, `primer_design.design_region`, `kld.with_primers`)
  and have the panel call them too, so the command line and the window cannot differ.
- Add a command, a recipe whose `## Example` block runs (`tests/14_agent_cli/test_agent_cli.py` runs every recipe's example), and a test that compares the command
  with the module function the panel calls. The test named `test_14_NN_every_command_has_a_recipe_example...` fails for a command with no runnable example in a
  recipe or no `test_14_NN_<command>_...` function in `tests/14_agent_cli/test_agent_cli.py`: name the new test that way. An example that writes a file writes it in a temporary
  folder; one that would use the network is answered by `fake_ncbi`-style canned replies, never the real service.
- A setting that a command exposes keeps the window's limits and defaults: read them from the module the window's spinbox reads (`LIMITS`, `DEFAULT_*`) and let a
  value beyond the limits through with a warning (`cli.given`). A value given on the command line is for that run only: never write it to the user's settings.
- Errors a sender can fix raise `UserError` (`app/user_error.py`): one `ERROR:` line, exit 1. Ambiguities never stop a row: default plus a warning.

## Before pushing a PR

Run `/simplify` and then `/code-review` on the change before pushing any PR, and act on what they find.

## Agent skills

### Issue tracker

Issues and specs are GitHub issues on `OpenDNA-project/DNAtelier`, via the `gh` CLI. See `docs/agents/issue-tracker.md`.

### Triage labels

The five default labels: `needs-triage`, `needs-info`, `ready-for-agent`, `ready-for-human`, `wontfix`. See `docs/agents/triage-labels.md`.

### Domain docs

Single-context: one `GLOSSARY.md` and `docs/adr/` at the repo root, created when first needed. See `docs/agents/domain.md`.
