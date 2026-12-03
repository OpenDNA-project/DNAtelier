# Known issues

The central list of problems that are known and not fixed: things that are wrong, missing a warning, or behave against what the text says.
Improvements nobody has reported as wrong (ideas, features not built) are in [POTENTIAL_UPGRADES.md](POTENTIAL_UPGRADES.md).

Agents and people add to it when they find one (one line: file, what is wrong, who sees it, how it was found). A fixed item is removed in
the change that fixes it, with its test; the ones fixed for the origin and "never ignore a location" rule are in `audit-ignored-locations.md`.

Rule behind most of the first two sections: a tool never silently ignores a location (near an end, across the origin of a circular plasmid,
past a cap, in a repeated stretch). It handles it or says what was left out.

Last full triage: 2026-12-01 (every item of sections 1 to 5 was re-checked against the code; the fixed ones are gone).

## 1. Silent drops (the tool leaves something out and does not say)

Core (Rust):
- **Won't fix** (decided 2026-11-21): `core/src/annotate.rs` does not report a part cut by a linear end (a fragment). Only complete parts are hits.
- **Won't fix** (decided 2026-11-21): `core/src/bio.rs` does not report an ORF that runs off a linear end (only complete ORFs, stop included).

## 2. Circular origin not handled (a feature through the origin is treated as linear)

The core holds a feature across the origin as ONE range past the length (`locations::wrap_in` on reading, `unwrap_out` on writing: the
file keeps the usual `join(...)`), and `app/units.py` is the way to read it (`spans`, `pieces`, `extent`, `read_dna`); what is left:

- `app/mutation.py`: a protein change (`p.`) through the origin is refused with "crosses the origin"; only `c.` and `o.` changes are read there.
- A location kept as text that crosses the origin (`(4800.4850)..20` on a circle) is not understood as crossing it: its extent is the
  widest the numbers allow, as a line (it is never shifted wrongly any more, and a copy or a rotation moves its numbers).

## 3. Wrong or inconsistent results

- Sidewinder assembly was removed on 2026-12-01 to be written again properly. Its last version is in the tag `pre-known-issues-fixes`. When it returns:
  check the strand layout against the paper (the barcode arm and the toehold single-strandedness were not settled) and test the "too few
  barcodes" failure after the 5,000-draw search.
- Primer hairpin and dimer energies are a port of Primer3's development-branch `thal` (`core/src/thal.rs`); they differ from the released
  primer3-py (Primer3 2.6.1) by up to about 1.5 kcal/mol on dimers (median 0.4), by design (2.6.1 over-credits some loops). The test compares with primer3-py
  with a tolerance per case, so it catches gross errors only.
- `core/src/document.rs`: feature lookup is a linear scan (a `shortcut:` comment says to switch to an interval tree for very large files).
- `app/idt.py` is not verified against the live IDT service (its header says so): endpoints, scope, error bodies and terms of use are as published by third parties.

## 4. Interface (found by the 2026 UI passes, still present)

- Recode CDS (also in the right-click menu of a CDS) is a modal dialog; the Features Database tab's own menu has no Recode entry.
- Recode CDS: Apply is two Undo steps (the /transl_table change, then the bases), because the core history cannot join a feature edit with a base overwrite.
- On a sequence over 50 kb (`uikit.SYNC_LIMIT`) primer sites are found again in a background thread after an edit, and the old sites
  stay drawn (and listed by the PCR panel) until the new ones arrive, a second or so on a genome (`app/editor.py` `match_primers`). Accepted.

## 5. Test gaps

- The paired Compare note "Compared as linear sequences." is not tested (widget code).

## 6. Found by the whole-project review of 2026-12-02 (read in the code, not reproduced, not fixed)

Silent drops:
- `core/src/tracks.rs` `query`: a site between two bases exactly at a window's edge is not in it (a tested rule), so a whole-sequence query `(0, n)` misses the sites at 0 and at n (`app/track_features.py` `items_in`: Add as Feature).
- `app/ncbi.py` `search_genomes`: at most 25 assemblies are listed and nothing says there were more.
- `app/structure.py`: PDB hits past the first 100 (25 shown) are left out with no note.
- `app/tools.py` protein motifs: the 500-hit cap has no note.
- `app/feature_table.py` `add_to_library`: features in several parts, genes and rejected rows are skipped; the message only counts the ones added.
- `app/exports.py` `_listed`: a feature on another record (`J00194.1:100..202`) is left out of GFF3, BED and the feature table with no message.
- `app/track_layout.py`: a saved highlight past the end of the sequence is dropped on load with no message.
- `app/sourcefiles.py`: a recent or pinned file that is not reachable now (a network drive) is removed from the list for good.
- `app/assembly.py` `digest_pieces`: a piece whose site is not found is skipped; `core/src/signals.rs` and `tracks.rs`: a data line whose sequence is named `track...` or `browser...` is taken for a header.
- `core/src/alignments.rs`: a reference shorter than the BAM header says is not reported; a deletion marker at gap 0 is lost by a feature-only edit.

Wrong or inconsistent:
- `core/src/annotate.rs`: a protein hit whose stop codon is past a linear end gets wrong coordinates.
- `core/src/dna_file.rs`: one bad feature range refuses the whole `.dna` file; XML entities in names are not decoded.
- `core/src/document.rs`: `edit_across_origin` checks after it has changed the document (a refused edit loses the redo list); a copy keeps a part on another record, which the paste then refuses; reverse complement leaves a location kept as text where it was.
- `core/src/embl.rs`: the molecule type is `rna` when the ID line contains "rna" anywhere (a name such as `tRNA_region`).
- `core/src/alignments.rs`: two insertions with the same count are ordered by chance (the variant shown can differ between runs).
- `app/assembly.py`: `design_gibson` looks for an existing overlap up to 60 bases only (an 80-base one gets a second overlap added); the Golden Gate messages "internal site at N" give the cut position, not the site's.
- `app/checkup.py`: an RBS is predicted with prediction switched off; a CDS in several parts is read as one stretch.
- `app/enzymes.py` `is_type_iis`: enzymes that cut on both sides of their site (BcgI, BaeI...) are not listed as Type IIS but their tooltip says they are.
- `app/codon_usage.py`: two table names that differ only by punctuation share one file (the second replaces the first); a project's table can be replaced by another project's "(from project)" table of the same name.
- `app/codon_tools.py` `stretch_source`: with `/codon_start` 2 or 3 the bases before the frame are missing from the context the rules read.
- `app/search_bar.py`: Next and Previous in a multi-record file follow the order the hits arrived in, not their position.
- `app/reference.py`: a multi-record EMBL file as background genome is reported as "no genome set".
- `app/primer_panel.py` `parse_primer_list`: the plate order sheet this program writes (Well, Name, Sequence) cannot be imported back.
- `app/primer_design.py`: the 5 °C Tm window is not a setting; a pair's cross-dimer is not part of the score that ranks and marks the pair.
- `app/sequence_view.py`: End puts the cursor at the start of the next row; pressed again it goes down one row.
- `app/hover.py`: the amino-acid count of a CDS includes its stop codon. `app/search.py`: the frame number of a reverse protein hit through the origin is off by `n % 3`.
- `app/msa_view.py`: an inverted block is drawn one column off.
- `app/main.py` `open_path`: the safety copy of the open file is dropped before the new file has been read.

Can stop with an error:
- `app/cli.py`: only `UserError` is caught, so `--out` to a folder that cannot be written shows a traceback.
- `app/assembly_panel.py` `add_homology` and `app/cli_tools.py`: a `ValueError` from `auto_primers` is not caught.
- `app/runner.py` `summary`: a truncated `fastp.json` or a QUAST report with `-` stops the Terminal before "Done." is written.
- `app/codon_dialog.py`: `nan` or `inf` typed in a number box; `export_csv` to a file that cannot be written.
- `app/alignments.py` `start_scan` and `app/annotation.py` `add`: only some exceptions of the worker are caught.
- `app/terminal.py`: a tool's output can imitate the "done" marker; the scratch folder is never deleted.
- `app/folder_search.py` `stop` and `app/workspace.py`: work that waits on the window's thread.

Slow on a genome (measured by nobody yet): the codon repair loop above 30,000 bases runs on the window's thread; a restriction-site tooltip scans the whole sequence twice;
`specificity_checks` scans the template three times per primer; `files_records` reads a multi-record GenBank once per record; `hairpin_dg` fills its table twice.

Code only tests call (left in place, each has a test): `repeats.find_repeats`, `recombineering.amplicon` and `check`, `updater.check_for_update`, `overhangs.assess`,
`Document.save_genbank` (Rust), `tool_settings._to_layout_2`, `autosave.old_path` and `adopt_old` (the carry-over of an older layout, kept on purpose).

Tests:
- `test_01_14` only writes the primers of the top strand (6 of 15 are on the other one); `test_02_02` line 145 and `test_06_21` (`plain`) can pass on nothing; the `evidence` text of 01_14, 07_01 and 07_08 still describes gaps their `fixed` notes close.
- Every test file still makes an empty `dnatelier_test_*` folder in the temporary folder (the shared one made by `tests/conftest.py` is removed at the end of the run).
- `test_01_08` writes to the shared primer database; `dna()` in `test_primer_binding.py` and `test_repeats_msa.py` draws from a generator other tests advance.
- `cli print` builds a view (a widget) outside category 16; `fake_ncbi` and `test_10_03` use folders outside `tmp_path`.
- The Windows installer's replacement of an installed openDNA (`packaging/DNAtelier.iss`, `PrepareToInstall`) has not been compiled or run: see `docs/RELEASE_CHECKLIST.md`.

Left out of the first version of this list (same review, same status: read, not reproduced, not fixed):
- `app/multigb.py` `write_record`: the file is read as UTF-8 with `errors="replace"` and rewritten, so saving one record can change a byte that is not UTF-8, and the line ends, in the other records.
- `app/terminal.py` `open_kind`: a file a tool names is opened whatever its type (a program too). `app/updater.py`: the path check compares case; a full disk is reported as "could not reach GitHub". `app/vienna_install.py`: an unexpected answer stops with a `KeyError`.
- `app/track_recap.py`: a feature with no strand is reported as `-`. `app/track_features.py`: Previous Item picks the wrong item when a long item covers the others.
- `app/inventory.py`: the file is written in place (a stop in the middle leaves half a file).
- `app/structure_dialog.py`: the protein is sent as typed, not cleaned; Esc leaves a local prediction running; a hit's text is shown as rich text unescaped. `app/structure.py` `mean_bfactor`: a malformed line stops with a `ValueError`.
- `app/synthesis_panel.py`: the keyring warning is erased by the next status line. `app/sequence_view.py` `feature_at` and `primer_at`: the column is not limited to the row.
- `app/cas9.py`: the off-target count assumes the guide's own site is in the background genome; a manual check during the automatic one mixes the two statuses.
- `app/checkup.py`: the `TRE` pattern has no word boundary and the origin patterns are loose (false matches in names).
- `app/main.py`: Go to Position does not count the same way from Ctrl+G and from the toolbar; the label of a translation exported through the origin. `app/ncbi_dialog.py`: the buttons stay disabled after one failure path.
- `app/genome_view.py`: a selection through the origin is drawn as one stretch. `app/annotation.py` `save_record_of`: an `OSError` is not caught. `app/add_record.py`: the name shown and the name written can differ.
- `core/src/fasta.rs`: a file that holds only a byte-order mark stops the indexer; two records of the same name in `write_replacing`. `core/src/document.rs`: `rotate` does not check that the document is circular (the window does). `core/src/bio.rs`: an ORF start past the end after a full lap (made-up input only).
- Tests: `test_10_02` can compare two empty lists; one loop of `test_15_16` can run on nothing; the report's case C of `test_10_03` gives wrong numbers; `test_08_03` asserts the same thing twice; `test_08_02` does not check every common enzyme; `test_14_03` does not check that a command ran.
- Cleanups the reviewers proposed and nobody applied: unused names and parameters (`assembly_panel.mono`, `AssemblyPanel.move/flip/toggle_vector/clear`, `sequence_view.HIT_COLOR` and `CODONS`, `enzymes._IUPAC`, `EnzymeTable.names`, `view_help.open_options`, `annotate::translate`, `Fasta.search`), about fifteen stale comments and docstrings, the one-file Windows mode in the spec and `smoke_exe`, the Recombineering panel repeating `design_primers`' orchestration, three copies of complement in the core.
