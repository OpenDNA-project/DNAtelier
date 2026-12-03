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

Nothing left. The core holds a feature across the origin as ONE range past the length (`locations::wrap_in` on reading, `unwrap_out` on
writing: the file keeps the usual `join(...)`), and `app/units.py` is the way to read it (`spans`, `pieces`, `extent`, `read_dna`).

**Won't fix** (decided 2026-12-03): a location kept as text with ambiguous ends (`(4800.4850)..20`) that crosses the origin has the widest
extent its numbers allow, as a line, instead of crossing it (`locations::spans`). Too rare to pass the sequence length through `spans` for;
the file round-trips unchanged, and a copy or a rotation moves its numbers.

## 3. Wrong or inconsistent results

- Primer hairpin and dimer energies are a port of Primer3's development-branch `thal` (`core/src/thal.rs`); they differ from the released
  primer3-py (Primer3 2.6.1) by up to about 1.5 kcal/mol on dimers (median 0.4), by design (2.6.1 over-credits some loops). `test_06_33`
  now pins the difference of each of its 20 cases to the measured value within 0.05 kcal/mol, so any drift of the port fails it; the port
  itself has never been compared with a build of the development branch, only with primer3-py 2.4.0.

## 4. Interface (found by the 2026 UI passes, still present)

Nothing left.

## 5. Test gaps


## 6. Found by the whole-project review of 2026-12-02 (read in the code, not reproduced, not fixed)

Checked again on 2026-12-03, item by item: the ones that were real are fixed, the ones that were deliberate or already handled
are no longer listed. What is left:

- `app/track_layout.py` (`load_json`): a highlight saved in a project of before 0.9.9, whose end passes the sequence length, is
  left out with no message. **Won't fix** (decided 2026-12-03): every tester is on 0.9.9 or later, so no such project is in use.

## 7. Found by the review of the 0.9.10 fixes, 2026-12-03 (read in the code, not reproduced unless said, not fixed)

- **Deferred** (decided 2026-12-03): a multi-record EMBL file is read as a background genome only (`app/reference.py`, which knows the case by a phrase of
  the core's error message). File > Open, `FILE#NAME`, `split` and Add Records still refuse it (`app/multigb.py` knows only `LOCUS`). The fix is one record
  lister for GenBank and EMBL in the core, used by both.
- **Deferred to a change of its own** (decided 2026-12-03): `app/cli.py` turns every `ValueError` and `OSError` of a command into an `ERROR:` line, so a
  coding mistake that raises `ValueError` reads as the sender's error, with no traceback. Decided fix: `UserError` becomes a `ValueError`, the compute
  modules (`assembly`, `kld`, `recombineering`, `codon_tools`) raise it where the sentence is for the user, and the catch is narrowed to `UserError` and `OSError`.
- `app/track_layout.py` (`_region_of`): a highlight feature made of two separate stretches (a file edited by hand or by another program) is drawn, exported
  and recapped as one region from its first base to its last, over the gap.
- `app/track_actions.py`: a highlight through the origin is exported as two BED lines and comes back from that file as two highlights.
- `app/add_record.py`: the records are counted from the `LOCUS` lines and their sequences split at the `//` lines; a file where the two differ (a line
  that starts with `//` inside a comment) stops Add Records with an error instead of listing the records. Not reproduced.
- `app/cas9.py`: in a background genome whose copy of the open sequence was edited or is cut at another place, the guide's own site is known again (by
  the bases around it) but the near sites of that copy are counted both "here" and in the genome (a `shortcut:` comment says so).
- `app/assembly.py`: a fragment that is wholly the start of the next one is an existing overlap for `design_gibson` and "no homology" for
  `analyse_gibson` (which looks for an overlap shorter than the fragment). Older than 0.9.10.
- `app/main.py` (`open_path`): a FASTA file of up to 50 MB opened while another file is open is read whole to see whether it is an alignment, then read again.
- `app/editor.py` (`write_highlights`): given both `add` and `changes` it writes only `add`. No caller does.
- Duplicates left: the site-to-cut arithmetic (`enzymes.cut_pairs`, `cut_sites.locate_site`, `assembly._site_around`, and `enzymes.site_spans` keeps the
  last scanned sequence in memory for the tooltip's second call); `structure.Hits` and `ncbi.Records`; `track_actions.named_pieces` and `cli_tools.named`
  (the command line names an unnamed region by its place, the window does not); the write-to-a-temporary-file-then-rename lines of ten modules.
- `pytest -n 6` over the whole suite failed once on `test_09_06` and `test_16_02`; both pass alone and in the serial run CI makes. Not looked into.
