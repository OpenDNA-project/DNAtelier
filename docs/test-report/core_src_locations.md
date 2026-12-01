# `core/src/locations.rs`

[← all test files](README.md) · source: [`core/src/locations.rs`](../../core/src/locations.rs)

## `delete_rules`

**Result:** ✅ passed · [line 531](../../core/src/locations.rs#L531) · **Area:** Feature locations (delete) · **Checked against:** hand-computed · **Strength:** 🟡 adequate

**Why it matters:** Deleting bases could leave features shifted, wrongly trimmed, or not removed when fully deleted, especially multi-part complement features.

Delete rules: shift, trim at start, shrink inside, remove when covered; a complement(join) losing one part collapses to complement(range).

| # | Input | Expected output |
|---|---|---|
| 1 | Range 10..20; delete 0..5, 5..15, 12..14, 10..20 | Some(5..15), Some(5..10), Some(10..18), None |
| 2 | complement(join(0..5, 10..20)); delete 0..5 | Some(complement(5..15)) |

**Review notes:**

- No case for a deletion after the range (unchanged) or overlapping only the end.

## `spans_and_strand`

**Result:** ✅ passed · [line 542](../../core/src/locations.rs#L542) · **Area:** Feature locations (flatten) · **Checked against:** hand-computed · **Strength:** 🟡 adequate

**Why it matters:** Feature locations could be flattened into wrong ranges or the wrong strand, which every drawing and export relies on.

spans() flattens a location into its ranges and reports the strand. Parts written in reading order, each a complement, are listed lowest first like complement(join(...)), so that an origin-crossing is read the same way from either form.

| # | Input | Expected output |
|---|---|---|
| 1 | complement(join(0..5, 10..20)) | ([(0,5),(10,20)], -1) |
| 2 | range 3..4 | ([(3,4)], 1) |
| 3 | join(complement(3000..3100),complement(2000..2100)) vs complement(join(2000..2100,3000..3100)) | both ([(1999,2100),(2999,3100)], -1); unwrap on 5000 bases keeps two parts |
| 4 | join(complement(1..20),complement(4800..4862)) unwrapped on 4862 bases | [(4799, 4882)]: still crosses the origin |

**Review notes:**

- Between (zero-width site) handling is not tested.

## `the_file_form_and_the_memory_form_of_a_feature_across_the_origin`

**Result:** ✅ passed · [line 554](../../core/src/locations.rs#L554) · **Area:** Locations · **Checked against:** hand-computed · **Strength:** 🟢 strong

**Why it matters:** A feature across the origin of a circular plasmid could be read as two stretches, or written back in a form other programs do not read.

wrap_in turns the file text into ONE range past the length, unwrap_out writes the usual join(...) again; the bottom strand's own order is understood; a gap between the parts keeps them apart.

| # | Input | Expected output |
|---|---|---|
| 1 | join(4800..4862,1..20) on 4862: wrap_in, then unwrap_out | (4799,4882); join(4800..4862,1..20) |
| 2 | complement(join(4800..4862,1..20)) round trip | the same text |
| 3 | join(complement(1..20),complement(4800..4862)) | complement of (4799,4882) |
| 4 | join(4800..4850,1..20) | (4799,4850) and (4862,4882); the same text back |

## `inserting_and_deleting_on_a_circle_keep_the_one_range`

**Result:** ✅ passed · [line 581](../../core/src/locations.rs#L581) · **Area:** Locations · **Checked against:** hand-computed · **Strength:** 🟢 strong

**Why it matters:** Typing or deleting bases at the origin could split a feature through it, leave a hole in it or move it off its bases.

The circle is the line repeated: an insert at the origin inside a feature through it grows it, a replacement (not typed) stays out, an exon that stops short stays apart, deletions trim either side.

| # | Input | Expected output |
|---|---|---|
| 1 | range (4799,4882) on 4862: insert 5 at 10, at 0, at 4862, at 100, at 20 | (4804,4892); (4804,4892); (4799,4887); (4804,4887); (4804,4887) |
| 2 | the same with typed=false at 0 and at n | two parts with the new bases between, or after |
| 3 | delete 5..10, 4800..4810, 0..20, and the first part of a split feature | (4794,4872); (4799,4872); (4779,4842); (0,20) |

## `ambiguous_locations_move_and_have_a_widest_extent`

**Result:** ✅ passed · [line 613](../../core/src/locations.rs#L613) · **Area:** Locations · **Checked against:** hand-computed · **Strength:** 🟢 strong

**Why it matters:** A location with a fuzzy end could be given no extent or be moved wrongly by an edit, and a location on another record could be given a position on this one.

A fuzzy location has its widest extent, its numbers move with insertions and deletions and are cut by a copy window; a location on another record has no extent.

| # | Input | Expected output |
|---|---|---|
| 1 | (10.20)..30: spans; after insert 5 at 0; after delete 5 at 0; after delete 0..40; written form | (9,30); (14,35); (4,25); None; (15.25)..35 |
| 2 | complement(join(1..5,(10.20)..(30.40))) and J00194.1:100..202 | ([(0,40)], -1); no spans |
| 3 | clip_window of (10.20)..30 from 5 for 20 on 100, and from 50 | (5.15)..21; None |

## `clip_window_keeps_parts_in_reading_order`

**Result:** ✅ passed · [line 632](../../core/src/locations.rs#L632) · **Area:** Feature locations (clip window / rotate) · **Checked against:** hand-computed · **Strength:** 🟢 strong

**Why it matters:** Copying or rotating across the origin could scramble the order of a feature's parts, lose its strand, or keep parts outside the copied window.

Clipping a location to a window on a circle (copy across origin, rotate) keeps parts in reading order, merges touching parts, shifts, drops or clips ranges, and keeps complement strand.

| # | Input | Expected output |
|---|---|---|
| 1 | join(190..200, 0..10), window start 5, len 200, n 200 | spans [(185,200),(0,5)] |
| 2 | 10..20 window 5+50; 100..120 window 5+50; 0..20 window 10+50 (n 200) | Some(5..15); None; Some(0..10) |
| 3 | complement(join(17..20, 0..3)), window 15+10, n 20 | ([(2,8)], -1) |
| 4 | 8..14 window 10+20 n 20; window 12+20 | [(18,20),(0,4)]; [(16,20),(0,2)] |

**Review notes:**

- Fuzzy-marker dropping on cut ends (locations.rs line 159) is not tested.
