# First-time user experience: spec

Status: **delivered** on 2026-12-08. All six slices are merged and every issue is closed (#40 to #47). What follows is the
plan as it was written, kept as the record of why the documentation is shaped the way it is; the guide, the tutorial, the
README and `docs/presentation/` are the current text, and a change to any of them follows the rules in `CLAUDE.md`, not
this file.

| Slice | Issue | Pull request |
|---|---|---|
| 1 · the guide | #41 | #39 |
| 2 · the Tutorial | #42 | #48, #50 |
| 3 · the README | #43 | #51, #53 |
| 4 · the sync system | #44 | #52 |
| 5 · the "?" popups | #45 | #54 |
| 6 · the slide deck | #46 | #55 |

Replaces the earlier four-PR plan. One tracking issue, six slices, each a GitHub issue
(`ready-for-agent`, see `docs/agents/issue-tracker.md`) on its own branch from `main`. `/simplify` and `/code-review`
run before every push. English only. Developer docs (TRACKS_PLAN, PUBLISHING, RUST_PRIMER, FUNCTIONS...) are out of scope.
Terms (Guide, Tutorial, Tutorial files) are in `GLOSSARY.md`.

## Goal

A biologist who has never seen DNAtelier installs it, follows one story for about 25 minutes, and has used the editor,
Detect Features, the Alignment view, Gibson and the command line on real tasks. The README makes the tool's best features
clear in a short, punchy page. The documentation cannot silently drift from the program.

## Decisions made

- **One story, demo files only.** A clone was sequenced; its reads show a stretch missing, and that stretch carries no
  annotation. Detect Features says it is the `araBAD` promoter. The user deletes it from a copy of the plasmid to match the
  clone, then repairs the clone by Gibson. The tutorial is Part 0 of the guide, not a separate document.
- **Gibson** is the assembly taught. KLD is named in one sentence as the shortcut for a one-base error, and has its own step
  with an agent (below). Golden Gate stays in the guide.
- **Offline.** The installer bundles the HTML guide, its pictures and the Tutorial files. **Help > Tutorial** opens it and
  loads the files. "Read the full section" links of the popups use the local copy, falling back to GitHub in a source checkout.
- **Docs follow code by tests where a test can say so, and by a rule where it cannot** (slice 4). No git hook: a hook cannot
  tell what a user sees.
- **Old tutorial content** (edit and History, primers, Golden Gate) moves into the matching guide chapter only when the guide
  lacks it. The aim is a shorter documentation set, not a bigger one.
- **No GIF** in the README: it cannot be regenerated in CI and would go stale. Pictures come from `scripts/make_guide_images.py`.

## Out of scope

Translations; video; a hosted docs site; documentation of the developer tooling; a git hook.

## Slice 1: the guide (PR 1)

The branch `claude/guide-restructure`: the guide in four parts (principles, the views, the tools, the annexes), a contents list
of every section, six diagrams, screenshots from `make_guide_images.py`, "From the command line" at the end of every chapter.
Remaining: the coverage checklist in the PR description (feature -> section), then review and merge.

**Done when:** the PR is merged to `main`; every menu entry, `VIEWS`, `TAB_TOOLS` and `cli` command has a guide section.
Blocks everything below.

## Slice 2: the Tutorial

Blocked by 1.

### The Tutorial files

A seeded script in `scripts/` (like `make_demo_files.py`) writes, in `demo/`:

- `tutorial_plasmid.gb`: `pBAD30_eilR` with the `araBAD` promoter annotation removed;
- `tutorial_reads.bam` (+ `.bai`): reads of a clone in which that promoter is deleted, so coverage drops to zero over it and reads
  are clipped at both ends;
- `tutorial_clone.gb`: the checkpoint, the plasmid without the promoter, for a user who is lost after the edit step.

The existing `pBAD30_eilR_clone_reads.bam` and the `variants` agent recipe are untouched.

### The steps (about 25 minutes, a screenshot per step)

1. **Open** `tutorial_plasmid.gb`: the window, the panes, switching a pane between views.
2. **Find features**: Detect Features, Plasmid Checkup, a search. Spacer Finder only if its result is clean on this plasmid.
3. **Align the reads**: load the BAM in the Alignment view; see the coverage drop and the clipped reads over an unannotated stretch.
4. **Name the stretch**: Detect Features again on that stretch: a promoter, `araBAD`.
5. **Edit to match the clone**: delete the stretch from a copy; read the History entry; undo and redo. (DNA editing taught here.)
6. **Repair by Gibson**: the edited copy (or the checkpoint) as backbone, the promoter fragment PCR'd from the reference with its
   primers; read the junction cards; then compare the product with `tutorial_plasmid.gb` and see they are the same.
7. **Let an agent do it**: ten KLD designs through the command line. Show the prompt for an agent and, beside it, the plain
   `DNAtelier-cli kld check` then `run` on a ten-row table, so it works without an agent. Pointer to `app/agent/skills/kld.md`.
8. **Where next**: the four parts of the guide.

`docs/TUTORIAL.md` becomes a three-line pointer to the guide.

### Done when

- the steps above are in the guide as Part 0, with pictures from `make_guide_images.py`;
- **Help > Tutorial** opens the local HTML at the tutorial and loads the Tutorial files; the installer bundles the guide, its
  pictures and the files (`packaging/DNAtelier.spec`);
- tests: the generator is deterministic; the BAM shows zero coverage over the promoter; Detect Features finds `araBAD` there;
  the step-7 commands run (category 14 style) on a temporary folder; the bundled paths and the tutorial anchor exist (category 15);
  one widget test for Help > Tutorial (category 16);
- `report.html` and `docs/FUNCTIONS.md` refreshed; changelog `Added:` a tutorial that opens from the Help menu, offline.

## Slice 3: the README

Blocked by 1. May run in parallel with 2 (it links to the tutorial by anchor).

A page a little longer than 60 lines: the wordmark, a one-line pitch, one hero screenshot, six feature blocks (a punchy claim
and one picture each: editing that keeps annotations, primers and PCR, assembly, reads and alignment, Cas9 guides, the command
line for agents), a short install section (Windows, macOS, Linux; the long table moves to the Releases page), links to the
tutorial and the guide, privacy and licence.

**Done when:** the README is at the length above; every picture comes from `make_guide_images.py`; every link resolves
(a test in category 15 checks the relative ones); the features it names exist in the guide.

## Slice 4: the sync system

Blocked by 2 (it checks the tutorial) and 3.

1. **Generated annexes**: shortcuts, settings and the command-line reference are written into the guide from the code by
   a script (like `scripts/function_index.py`); a test fails when they are stale.
2. **Coverage tests**: every view, tool and menu entry, every `cli` command and every registered setting has a guide anchor.
3. **The tutorial runs**: every command block of the tutorial is executed against the Tutorial files. Screenshots stay manual.
4. **The rule**, in `CLAUDE.md` next to the changelog rule: a session that changes something a user can see edits the guide
   section it touches, the tutorial step it touches, and the changelog line, in the same commit. `/code-review` reads it.
5. **PR template**: a checkbox "guide and tutorial updated, or not relevant".
6. **Changelog test**: an `Added:` or `Changed:` line in `## Unreleased` that names a view or a tool needs a matching guide edit
   in the same branch.

**Done when:** each check above fails on a deliberate break (a renamed menu entry, an edited setting default, a broken tutorial
command) and passes on the clean tree; `report.html` refreshed; no changelog line (docs and tests only).

## Slice 5: the "?" popups

Blocked by 1 (they quote it) and 2 (the "Read the full section" link opens the local copy).

1. A popup window replaces the `QMessageBox` in `view_help.show_view_help`: header with the view's name and one line; "What you
   see", "What you can do", "Good to know"; a two-column table of controls; small coloured tags for key terms; light and dark
   theme; footer "Read the full section".
2. **Mock-up first**: the Sequence popup alone, screenshots in light and dark, for approval. Nothing else until then.
3. Then the 16 views and tools and the 2 databases (`db_tabs.help_dialog` moves to the same window). Text stays in
   `app/view_help.py` as structured entries, each a short summary of its guide section.
4. Tests: every view of `VIEWS` / `TAB_TOOLS` and every database has an entry and its anchor exists (category 15); the popup opens
   for one view (category 16). `report.html` and `docs/FUNCTIONS.md` refreshed.
5. Changelog `UI/UX`: the "?" of every view and tool shows a condensed, easy-to-read guide.

## Slice 6: the slide deck

Blocked by 1 to 3.

`docs/presentation/DNAtelier.pptx`, 10 to 12 slides, built with the `pptx` skill from material that already exists (no new
screenshots or diagrams), and `docs/presentation/notes.md` with one paragraph of speaker notes per slide. Slides: the problem; what
DNAtelier is; the window; views and the shared selection; features; primers and PCR against a background genome; assembly; reads
and tracks; the command line and agents; the Tutorial story in three pictures; install and licence. No changelog.

## Risks

- The screenshot scripts open real windows: pictures are taken on this machine, not in CI.
- `mmdc` (Node) rebuilds the diagram SVGs; it is a build-time tool only.
- Slice 2 depends on Detect Features recognising `araBAD` in the generated plasmid; the test says so early. If it does not, the
  fix belongs to Detect Features' parts list, not to the tutorial.
- The popup rewrite (slice 5) is the only real program code in the set; the rest is content, scripts and tests.
