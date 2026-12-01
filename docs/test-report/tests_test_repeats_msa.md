# `tests/test_repeats_msa.py`

[← all test files](README.md) · source: [`tests/test_repeats_msa.py`](../../tests/test_repeats_msa.py)

## `test_repeats_are_found_where_planted_and_not_in_random_dna`

**Result:** ✅ passed in 0.59 s · [line 36](../../tests/test_repeats_msa.py#L36) · **Area:** Repeat finder · **Checked against:** hand-computed · **Strength:** 🟡 adequate

**Why it matters:** Without it, the repeat finder could miss planted direct, inverted or tandem repeats, flood random DNA with chance hits, or hang on long low-complexity input.

Plants repeats in random DNA and checks repeats.find_repeats and pair_repeats return them at their places (within 2 bases), that random DNA gives nothing at the defaults, thresholds/mismatches/origin/capping behave, and pair_dots returns both dot sets.

| # | Input | Expected output |
|---|---|---|
| 1 | 30 bp x 3 direct, 16 bp inverted pair, GATTACAGCT x 5 | one direct (length 30-32, 3 copies), one inverted (16-18, strands +1/-1), one tandem (unit 10, 5 copies); not capped |
| 2 | random 20 kb linear, 5 kb circular | no repeats |
| 3 | random 20 kb with max_loop=None | some repeats (chance stems) |
| 4 | 14 bp direct pair | not listed by default; listed with min_direct=12 |
| 5 | 30 bp pair with one mismatch | not listed by default; listed with mismatches=1 |
| 6 | 25 bp direct over the origin of a circle | one direct, copies near 115 and 240 |
| 7 | ACGT x 200 000 | capped with 'skipped' in message |
| 8 | two sequences sharing 40 bp direct and 30 bp inverted | direct near (50,100,40), inverted near (150,30,30); two random 3 kb: none |
| 9 | sequence against itself | the repeated pair once, not the main diagonal |
| 10 | pair_dots | non-empty direct and inverted |

**Review notes:**

- Positions are checked within 2 bases and lengths within a range, so small off-by-one errors pass.
- pair_dots is checked only for being non-empty.
- In the two-sequence check `near` uses zip without a length check.

**Fixed by the audit of November 2026:**

- 13 Nov 2026: gap closed. The proposed checks were added, pass on the current code and fail under the mutation that slipped through before. Was: pair_dots is only checked to return two non-empty lists: swapped kinds, wrong coordinates or wrong diagonals pass (proven).

## `test_multiple_alignment_consensus_identity_and_parsing`

**Result:** ✅ passed in 0.01 s · [line 112](../../tests/test_repeats_msa.py#L112) · **Area:** Multiple sequence alignment · **Checked against:** hand-computed · **Strength:** 🟡 adequate

**Why it matters:** Without it, the built-in multiple aligner could lose bases, misplace a gap, miss a moved, inverted or unmatched stretch, or give wrong consensus, identity and column/position mapping in the alignment view.

Aligns four copies of a 200 bp sequence (two substitutions, one 3-base deletion) and checks rows, gap placement, consensus, identities and conservation; aligns a 900 bp reference with a copy whose middle 100 bp moved to the end, one with it inverted, the reference as a circle read from base 301, one with 60 foreign bases inserted and an unrelated sequence, through the Python wrapper (blocks, notes, column/position both ways); checks the synteny plot's geometry (anchor cut points, blocks cut into pieces through both origins and on the other strand); checks column/position mapping on a 2-row toy; checks aligned-FASTA parsing and refusals.

| # | Input | Expected output |
|---|---|---|
| 1 | ref, sub50, sub120, del80 (200 bp) | rows without gaps equal inputs; width 200; del80 row has '---' at 80..83; row 0 is the reference |
| 2 | consensus; identity rows 0,1,3 | consensus = reference; 100, 100*199/200, 100*197/200 |
| 3 | reference None | identities() equal identity(i, 0) |
| 4 | conservation at 0, 50, 81 | 1.0, 0.75, 0.75 |
| 5 | AC--GT vs ACTTGT | positions [0,1,2,2,2,3]; column_of(0,2)=4, column_of(1,2)=2 |
| 6 | >a AC- / GT; >b desc ACTG / T- | names ['a','b desc'], rows 'AC-GT', 'ACTGT-' |
| 7 | ref = x+mid+y (400+100+400); x+y+mid; x+rc(mid)+y; ref[300:]+ref[:300] circular; x+foreign60+mid+y; unrelated 300 bp | block kinds in place,in place,moved / in place,inverted,in place / in place / in place,unmatched,in place / none; identity 100 for the circle, >99 for moved and inverted |
| 8 | column of moved base 850; column of inverted base 450 | position maps back to 850, block 'moved', same base as the reference; inverted row reads 450 then 449, same base as the reference |
| 9 | notes | 'circle: circular: read from its base 601...'; 'unrelated: matches nothing...' and an all-gap row |
| 10 | cuts() of that alignment; pieces of a circular block 601-600 = ref 1-900 and of an inverted block 401-500 = ref 351-550, cuts [0,400,500,900] | 4 cuts ~[0,400,500,900]; (600,900,0,300,0),(0,100,300,400,0),(100,200,400,500,1),(200,600,500,900,2); (475,500,350,400,0),(425,475,400,500,1),(400,425,500,550,2) |
| 11 | one sequence; sequence over MAX_BUILTIN | ValueError |

**Review notes:**

- identity(1) for sub120 (row 2) is not checked.
- Parsing accepts rows of different widths (5 and 6) without comment; the test does not say whether that should be refused.
- Block ranges are checked through the Rust test (core/src/msa.rs::tests::every_kind_of_block_and_every_base_kept_once); here only kinds and a text prefix, since a chance match can shift a junction by 1-2 bases.

## `test_repeats_left_out_are_said_and_a_unit_repeated_twice_and_a_half_is_found`

**Result:** ✅ passed in 0.00 s · [line 169](../../tests/test_repeats_msa.py#L169) · **Area:** Repeats · **Checked against:** hand-computed · **Strength:** 🟡 adequate

**Why it matters:** A repeat that is dropped by every branch of the search, or a stretch skipped as a palindrome, could vanish without a word.

A 100 bp unit repeated 2.5 times is listed as a direct repeat of the unit; a perfect palindrome is counted in the note (self-complementary stretches).

| # | Input | Expected output |
|---|---|---|
| 1 | 200 random + unit + unit + half a unit + 200 random | a direct repeat of 100 bp |
| 2 | a 40 bp palindrome in random DNA | the note says self-complementary stretches are not listed as inverted repeats |

**Review notes:**

- Only one case of each; the cut of a repeat at 1,000 bp past the origin is not covered here.
