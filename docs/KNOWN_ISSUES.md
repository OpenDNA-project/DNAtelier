# Known issues

The central list of problems that are known and not fixed: things that are wrong, missing a warning, or behave against what the text says.
Improvements nobody has reported as wrong (ideas, features not built) are in [POTENTIAL_UPGRADES.md](POTENTIAL_UPGRADES.md).

Agents and people add to it when they find one (two lines: file, what is wrong, who sees it, how it was found and the proposed fix in another line). A fixed item is removed in
the change that fixes it, with its test; the ones fixed for the origin and "never ignore a location" rule are in `audit-ignored-locations.md`.

Rule behind most of the first two sections: a tool never silently ignores a location (near an end, across the origin of a circular plasmid,
past a cap, in a repeated stretch). It handles it or says what was left out.

Last full triage: 2026-12-01 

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
