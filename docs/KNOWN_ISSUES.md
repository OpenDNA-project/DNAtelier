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
- On a sequence over 50 kb (`uikit.SYNC_LIMIT`) primer sites are found again in a background thread after an edit, and the old sites
  stay drawn (and listed by the PCR panel) until the new ones arrive, a second or so on a genome (`app/editor.py` `match_primers`). Accepted.

## 5. Test gaps

- The paired Compare note "Compared as linear sequences." is not tested (widget code).

## 6. Found by the whole-project review of 2026-12-02 (read in the code, not reproduced, not fixed)

Silent drops:
- `app/track_layout.py`: a saved highlight past the end of the sequence is dropped on load with no message.

Wrong or inconsistent:
- `app/msa_view.py` `_selection_changed`: the other way round (selected bases to marked columns) reads `column_of(start)` and `column_of(end - 1)`, which come out first > last for an inverted block; what the canvas marks then was not checked.

Can stop with an error:
- `app/terminal.py`: the scratch folder is never deleted.
- `app/folder_search.py` `stop` and `app/workspace.py`: work that waits on the window's thread.

Slow on a genome, measured on 2026-12-03 (E. coli 4.6 Mb and human chromosome 1, 249 Mb) and left as they are: `hairpin_dg` fills
its table twice (microseconds); `core/src/document.rs` feature lookup is a linear scan (0.4 ms on 10,092 features);
`app/folder_search.py` `stop` waits on the window's thread for the file being searched (milliseconds on a plasmid, seconds on a
multi-record genome: it checks for a stop only between files).

- `app/enzymes.py` `cut_pairs` works out a cut's place from its site a second time, beside the core's `find_cuts` (so that a
  tooltip scans the sequence once). `test_08_02` compares the two for every common enzyme: keep it that way or they drift.


Tests:
- `test_01_14` only writes the primers of the top strand (6 of 15 are on the other one).
- Left as they are on purpose (same review): the timing in `test_14_43`, `test_15_12`, `test_15_14` and `test_01_01` (to revisit if one fails by chance); tests that assert exact user-facing sentences (`test_08_02`, `test_09_04`); the tests that check many things in a row are not split.
- Every test file still makes an empty `dnatelier_test_*` folder in the temporary folder (the shared one made by `tests/conftest.py` is removed at the end of the run).
- `test_01_08` writes to the shared primer database; `dna()` in `test_primer_binding.py` and `test_repeats_msa.py` draws from a generator other tests advance.
- `cli print` builds a view (a widget) outside category 16; `fake_ncbi` and `test_10_03` use folders outside `tmp_path`.
- The Windows installer's replacement of an installed openDNA (`packaging/DNAtelier.iss`, `PrepareToInstall`) has not been compiled or run: see `docs/RELEASE_CHECKLIST.md`.

Left out of the first version of this list (same review, same status: read, not reproduced, not fixed):
- `app/multigb.py` `read_record`: the record that is open is read as UTF-8 with `errors="replace"`, so a byte that is not UTF-8 in that record changes when it is saved (the other records are now copied byte for byte).
- `app/updater.py`: the path check compares case.
- Tests: `test_08_02` does not check every common enzyme.
- Cleanups the reviewers proposed and nobody applied: unused names and parameters (`assembly_panel.mono`, `AssemblyPanel.move/flip/toggle_vector/clear`, `sequence_view.HIT_COLOR` and `CODONS`, `enzymes._IUPAC`, `EnzymeTable.names`, `view_help.open_options`, `annotate::translate`, `Fasta.search`), about fifteen stale comments and docstrings, the one-file Windows mode in the spec and `smoke_exe`, the Recombineering panel repeating `design_primers`' orchestration, three copies of complement in the core.
