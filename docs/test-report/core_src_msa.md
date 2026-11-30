# `core/src/msa.rs`

[← all test files](README.md) · source: [`core/src/msa.rs`](../../core/src/msa.rs)

## `every_kind_of_block_and_every_base_kept_once`

**Result:** ✅ passed · [line 393](../../core/src/msa.rs#L393) · **Area:** Multiple sequence alignment · **Checked against:** hand-computed · **Strength:** 🟢 strong

**Why it matters:** The Multiple alignment tab and `oDNA-cli msa` could drop or duplicate bases of a row, or call a moved, inverted, copied or foreign stretch something else, and the identities would look plausible.

Nine sequences anchored on a 900 bp reference, one per case: every row holds every base of its sequence exactly once at the position it reports, forward bases match their sequence, and each row's blocks have the planted kinds and ranges.

| # | Input | Expected output |
|---|---|---|
| 1 | reference x+mid+y (random 400+100+400) | row 0 without gaps = reference; width 1060..1065 (60 inserted + 100 duplicated columns + chance junction bases) |
| 2 | SNP at 200 and 5 bp deleted at 600 | one block in place 1-895 = reference 1; gaps = width - 895 |
| 3 | x+y+mid | in place 1-400, in place 401-800 (= ref 501), moved 801-900 (= ref 401), each +-2 |
| 4 | x+rc(mid)+y | in place, inverted 401-500 (= ref 401), in place; the inverted base 450 sits under the reference's own base |
| 5 | reference[300:]+reference[:300], circular | one block in place 601-600 (through the origin) = ref 1; note 'base 601'; 900 columns equal the reference |
| 6 | x+mid+mid+y | in place 1-500, duplicate 401-500 (= ref 401), in place 501-1000 (= ref 401) |
| 7 | x+foreign60+mid+y, twice | in place, unmatched 401-460, in place; the two inserts share the same 60 columns |
| 8 | unrelated 300 bp | all gaps; note 'matches nothing' |

**Review notes:**

- Ranges are checked to within 2 bases: where two pieces meet, a chance match of the next base can extend one of them (align.rs behaviour).
- Also covers the align.rs change that keeps two neighbouring pieces sharing a few bases (the inverted and duplicate rows lose a piece without it).
