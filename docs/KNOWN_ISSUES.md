# Known issues

The central list of problems that are known and not fixed: things that are wrong, missing a warning, or behave against what the text says.
Improvements nobody has reported as wrong (ideas, features not built) are in [POTENTIAL_UPGRADES.md](POTENTIAL_UPGRADES.md).

Agents and people add to it when they find one (two lines: file, what is wrong, who sees it, how it was found and the proposed fix in another line). A fixed item is removed in
the change that fixes it, with its test; the ones fixed for the origin and "never ignore a location" rule are in `audit-ignored-locations.md`.

Rule behind most of the first two sections: a tool never silently ignores a location (near an end, across the origin of a circular plasmid,
past a cap, in a repeated stretch). It handles it or says what was left out.

Last full triage: 2026-12-01 

## 9. Found by /simplify on the known-issues fixes, 2026-12-04 (read in the code, not reproduced, left as they are)

- `core/src/document.rs` (`open`): a GenBank file that starts with a byte order mark is read whole (`fs::read`) instead of being
  streamed to the parser, so a 500 MB genome saved by a Windows editor is held in memory. The fix is to seek past the mark and keep
  the streaming branch; today the mark picks the slow path for the whole file.
- `app/multigb.py` (`_rewrite` + `charset_of`): saving a record of a file that is not UTF-8 reads the file three times (the aborted
  UTF-8 pass, `charset_of`, the recoding pass). The fix is to have the checking pass note the undefined bytes it has already seen.
- `app/multigb.py` (`read_record`): reaching record N builds records 1..N-1 in memory and throws them away, and each call rescans
  from byte 0, so `sibling_editors` is quadratic. `record_spans` already gives the byte offsets: seek and copy the span instead.
- `core/src/text.rs` (`lines`): a file is decompressed or not by its name ending in `.gz`, not by the gzip magic bytes, so a
  gzipped track whose name lost the suffix still fails and a plain file named `.gz` now fails too. `tracks.rs` then strips `.gz`
  again to find the real format: the same guess twice.
- `app/multigb.py` (`_UNDEFINED`, `charset_of`): the core's decode chain (Windows-1252, then Latin-1 for the 5 bytes it does not
  define) is restated in Python so the save path can stream. `test_01_49` pins the two together for all 256 bytes, so a drift fails,
  but a third encoding would have to be added in both languages. The fix is a streaming `charset_of` exposed by the core.
- `app/reference.py` (`Reference.__init__`): a file of several records is still recognised by a phrase of the core's English error
  message ("a document holds one record"). `genbank_records` now answers the same question directly for GenBank and EMBL alike;
  rewording that message in `core/src/document.rs` would turn every multi-record genome into a hard open failure.

## 7. Found by the review of the 0.9.10 fixes, 2026-12-03 (read in the code, not reproduced unless said, not fixed)

- `app/codon_tools.py` raises `RuntimeError("Recoding changed the protein: nothing was written.")` as a safety check, and both the window
  (`codon_tools._compute`) and the command line (`cli_tools`) catch it and show it as a reason, so that bug never reaches the reporter.
  Same for `kld.py`'s "The primers do not rebuild the edited sequence (unexpected: please report it)". Left as they were when the
  `ValueError` catches were narrowed, 2026-12-04: deciding what a user sees when a safety check fires is its own change.
- `app/main.py` (`open_path`): a FASTA file of up to 50 MB opened while another file is open is read whole to see whether it is an alignment, then read again.
- `app/editor.py` (`write_highlights`): given both `add` and `changes` it writes only `add`. No caller does.
- Duplicates left: the site-to-cut arithmetic (`enzymes.cut_pairs`, `cut_sites.locate_site`, `assembly._site_around`, and `enzymes.site_spans` keeps the
  last scanned sequence in memory for the tooltip's second call); `structure.Hits` and `ncbi.Records`; `track_actions.named_pieces` and `cli_tools.named`
  (the command line names an unnamed region by its place, the window does not); the write-to-a-temporary-file-then-rename lines of ten modules.
- `pytest -n 6` over the whole suite failed once on `test_09_06` and `test_16_02`; both pass alone and in the serial run CI makes. Not looked into.
