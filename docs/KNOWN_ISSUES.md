# Known issues

The central list of problems that are known and not fixed: things that are wrong, missing a warning, or behave against what the text says.
Improvements nobody has reported as wrong (ideas, features not built) are in [POTENTIAL_UPGRADES.md](POTENTIAL_UPGRADES.md).

Agents and people add to it when they find one (one line: file, what is wrong, who sees it, how it was found). A fixed item is removed in
the change that fixes it, with its test; the ones fixed for the origin and "never ignore a location" rule are in `audit-ignored-locations.md`.

Rule behind most of the first two sections: a tool never silently ignores a location (near an end, across the origin of a circular plasmid,
past a cap, in a repeated stretch). It handles it or says what was left out.

Last full triage: 2026-12-01 (every item below was re-checked against the code; the fixed ones are gone).

## 1. Silent drops (the tool leaves something out and does not say)

Core (Rust):
- **Won't fix** (decided 2026-11-21): `core/src/annotate.rs` does not report a part cut by a linear end (a fragment). Only complete parts are hits.
- **Won't fix** (decided 2026-11-21): `core/src/bio.rs` does not report an ORF that runs off a linear end (only complete ORFs, stop included).

App (Python):
- `Document.notes` (for example "1 feature points to another record: kept in the file, not shown") is printed by the command line but not yet
  shown by the window when a file opens.

## 2. Circular origin not handled (a feature through the origin is treated as linear)

Every reader now goes through `app/units.py` (one extent per feature, `opendna_core.unwrap_spans`); what is left:

- `app/mutation.py`: a protein change (`p.`) through the origin is refused with "crosses the origin"; only `c.` and `o.` changes are read there.
- `core/src/document.rs` `clip_window` (copy across the origin, rotate): a location kept as text (`(10.20)..30`) is copied unshifted.
- A location written `join(complement(a),complement(b))` in decreasing order is not recognised as crossing the origin; only the usual
  `complement(join(...))` order is.
- The core still stores a feature across the origin as GenBank `join(a..n,1..b)` and `units` presents it as one stretch; storing it as one
  unwrapped span in the core was not done.

## 3. Wrong or inconsistent results

- Sidewinder assembly was removed on 2026-12-01 to be written again properly. Its last version is in the tag `pre-known-issues-fixes`. When it returns:
  check the strand layout against the paper (the barcode arm and the toehold single-strandedness were not settled) and test the "too few
  barcodes" failure after the 5,000-draw search.
- Primer hairpin and dimer energies are a port of Primer3's development-branch `thal` (`core/src/thal.rs`); they differ from the released
  primer3-py (Primer3 2.6.1) by up to about 1.5 kcal/mol on dimers (median 0.4), by design (2.6.1 over-credits some loops). The test compares with primer3-py
  with a tolerance per case, so it catches gross errors only.
- `core/src/document.rs`: feature lookup is a linear scan (a `shortcut:` comment says to switch to an interval tree for very large files).
- `app/idt.py` is not verified against the live IDT service (its header says so): endpoints, scope, error bodies and terms of use are as published by third parties.
- Saving primers to the database from the Assembly panel no longer stores the oligo's kind label (the shared save path takes name and sequence only).

## 4. Interface (found by the 2026 UI passes, still present)

- Recode CDS and Compare CDS (also in the right-click menu of a CDS) are modal dialogs; the Features Database tab's own menu has no Recode or Compare entry.
- On a sequence over 50 kb (`uikit.SYNC_LIMIT`) primer sites are found again in a background thread after an edit, and the old sites
  stay drawn (and listed by the PCR panel) until the new ones arrive, a second or so on a genome (`app/editor.py` `match_primers`). Accepted.

## 5. Test gaps

- The paired Compare note "Compared as linear sequences." is not tested (widget code).
