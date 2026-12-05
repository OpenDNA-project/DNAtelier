# First-time user experience: plan

Status: **for validation**. Four PRs, shipped in order. `/simplify` and `/code-review` run before every push.
English only. Developer docs (TRACKS_PLAN, PUBLISHING, RUST_PRIMER, FUNCTIONS, ...) are out of scope.
Side task, already done: `EULA.md` on branch `claude/eula-55ca86` (not merged, a lawyer should review it).

## PR 1: the guide

One file, `docs/guide/DNAtelier-guide.md`, plus its generated HTML. Written for biologists using the tool for the first time.

1. **Coverage audit first.** Compare the menus, `VIEWS`, `TAB_TOOLS`, the dialogs and every command of `app/cli.py` /
   `app/cli_tools.py` against the guide's headings. The output is a checklist (feature → section) in the PR description,
   with every gap filled.
2. **Restructure into four parts.**
   - **Part 1: General principles.** Window and panes · one sequence seen by many views (they share the selection) ·
     files and formats · editing, the DNA lock and History · the Filters and History side panels · search ·
     display switches · the databases (Features, Primers, Parts) · the background genome · settings.
   - **Part 2: View by view.** Sequence · Map · Alignment · Features (with the Features Database) ·
     Primers (with the Primer Database) · Protein.
   - **Part 3: The tools.** PCR · KLD · Spacer Finder · Local Align and MSA · Detect ORFs · Recode · Digest and
     restriction sites · Detect Features · Plasmid Checkup · each Assembly method · Recombineering · Synthesis ·
     NCBI import · Map Reads · **Command line and agents** (1–2 pages: what it is, installing `DNAtelier-cli`, one
     worked example run by an agent, the list of commands).
   - **Annexes.** All shortcuts in one place · file formats · every setting · the full command-line reference ·
     where data is stored · glossary · known limits.
3. **Every chapter ends with "From the command line"**: the commands that run the functions that chapter describes,
   each with one example. When a chapter has none, it says so.
4. **Write fully, then condense.** Fill every gap first, then trim toward about 1,500 lines (now 2,354).
   Covering every feature comes before length.
5. **Screenshots** all come from `scripts/make_guide_images.py`, extended to the views and tools that have no
   picture yet. No hand-made screenshots.
6. **Six Mermaid diagrams** in the Markdown, turned into committed SVG files for the HTML copy (`mmdc` is used only
   when the docs are built, never at runtime):
   1. One file, many views: the shared selection and how a change reaches every view.
   2. Edit → features follow → History and undo.
   3. How a primer is scored and when it is said to bind, including the background genome.
   4. An assembly from start to finish: fragments → ends → junctions → product.
   5. What lives where: settings, window state, history, projects, keyring.
   6. The window and the command line both call the same code.
7. **README** shrinks to a pitch, three screenshots, installing, and links to the guide and the tutorial.
8. **Changelog**: none (docs only).

## PR 2: the "?" popups

1. **A new popup window** replaces the `QMessageBox` in `view_help.show_view_help`:
   - a header with the view's name and a one-line summary;
   - short sections: "What you see", "What you can do", "Good to know";
   - a two-column table of controls (gesture → effect);
   - small coloured tags for key terms (a CDS tag, a primer tag, ...);
   - follows the light/dark theme;
   - footer: "Read the full section →", which opens the **local** guide (see PR 3).
2. **Mock-up first.** I build the Sequence popup alone and send you screenshots in light and dark. Nothing else
   until you approve the look.
3. **Then all the others**: 16 views/tools plus the 2 databases (`db_tabs.help_dialog` moves to the same window).
   The text stays in `app/view_help.py` as structured entries, each a short summary of its guide section.
4. **Tests**:
   - category 15: every view of `VIEWS`/`TAB_TOOLS` and every database has an entry, and every anchor exists in the guide;
   - category 16: the popup opens for one view.
   Update `report.html` and `docs/FUNCTIONS.md`.
5. **Changelog**: `UI/UX`: the "?" of every view and tool shows a condensed, easy-to-read guide.

## PR 3: the tutorial

1. **Rewrite `docs/TUTORIAL.md` as Part 0 of the guide.** About 20 minutes, screenshots at every step, on the demo
   files only:
   1. **Look around**: open the demo plasmid, the window and its panes, switch a pane between views.
   2. **Filters and History**: hide features by type in the Filters panel, change a base, undo it through History.
   3. **The main views**: Sequence, Map, Features and Primers on the same selection, so the shared selection is
      seen rather than explained.
   4. **The databases**: save a feature to the Features Database and a primer to the Primer Database, then reuse
      each one on a second sequence.
   5. **A Gibson assembly**: `demo_vector.gb` + `demo_insert.gb` → the junctions → the product. Golden Gate stays
      in the guide.
   6. **Let an agent do it**: a short closing section. One real task — "make 20 mutations in gene X of this plasmid
      with KLD" — shown as the command line an agent runs (`DNAtelier-cli kld check` then `run` on a table of rows),
      with a pointer to `app/agent/skills/kld.md` and the command-line chapter.
   7. **Where next**: the four parts of the guide.
2. **Ship it offline.** The installer bundles the HTML guide with its pictures and the two Gibson demo files
   (`packaging/DNAtelier.spec`, as `demo/pBAD30_eilR.gb` already is). A few MB more.
3. **Open it from the app**: a **Help > Tutorial** entry that opens the local HTML guide at the tutorial, and loads
   the demo files. The "Read more →" links of the popups open the local copy too, falling back to GitHub when the
   file is missing (a source checkout).
4. **Tests**: category 15 checks that the bundled paths exist and that the tutorial's anchor resolves.
   Update `report.html` and `docs/FUNCTIONS.md`.
5. **Changelog**: `Added:` a tutorial that opens from the Help menu with its demo files, and works without internet.

## PR 4: the presentation

1. **`docs/presentation/DNAtelier.pptx`**, 10–12 slides, for you to present the tool and what it can do.
   Built with the `pptx` skill, from material already written in PRs 1–3 — no new screenshots, no new diagrams.
2. **Slides**: the problem · what DNAtelier is · the window (one screenshot) · views and the shared selection
   (diagram 1) · features and annotation · primers and PCR, with specificity against a background genome
   (diagram 3) · assembly, from fragments to product (diagram 4) · reads and tracks · the command line and agents
   (diagram 6) · a mini Gibson demo in three pictures · install it: GitHub, Windows installer, free and open
   source (AGPL).
3. **Also committed**: `docs/presentation/notes.md`, one paragraph of speaker notes per slide.
4. **Changelog**: none (docs only).

## Order and risks

PR 1 → PR 2 → PR 3 → PR 4. Each depends on the one before: the popups quote the restructured guide, the tutorial
links into it, the slides reuse all of it.

- The screenshot scripts open real windows; pictures must be taken on this machine, not in CI.
- `mmdc` (Node) is needed to rebuild the diagram SVGs. It is a build-time tool: the committed SVGs are what ships.
- The popup rewrite is the only real code in the four PRs. Everything else is content.
