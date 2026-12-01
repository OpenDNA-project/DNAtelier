# `tests/test_codons.py`

[← all test files](README.md) · source: [`tests/test_codons.py`](../../tests/test_codons.py)

## `test_recoding_preserves_the_protein_and_obeys_the_constraints`

**Result:** ✅ passed in 0.11 s · [line 81](../../tests/test_codons.py#L81) · **Area:** Codon recoding · **Checked against:** property/invariant · **Strength:** 🟢 strong

**Why it matters:** Without it, recoding a CDS could silently change the protein the user is cloning, or leave a forbidden restriction site, a bad GC window or a hidden RBS in the synthesised gene.

Checks the invariant that a recoded CDS translates to the same protein on either strand and with either method, that the recoded sequence obeys all constraints at once (no forbidden sites including across its two edges, GC window, run length, no RBS), and that an impossible rule is reported with its position instead of being ignored.

| # | Input | Expected output |
|---|---|---|
| 1 | a real CDS of the demo plasmid on each strand, methods MATCHED and HIGHEST, made-up 'uneven' table | sequence changes, same length, same translation under the CDS's genetic code |
| 2 | minus-strand CDS recoded with avoid=8 common enzymes, gc_range 40-60 over 50 bp windows, max_run 5, rbs=True, flanks given | unmet == []; no avoided site anywhere in left+seq+right; no RBS motif; longest homopolymer run <= 5; every 50 bp GC window between 40 and 60 |
| 3 | GCT + ATGTGG + GCT with a forbidden site 'ATGTGG' (Met-Trp: one codon each) | unmet == ['Impossible site at bases 4-9'] and the translation is still AMWA |

## `test_codon_choice_follows_the_table_and_the_edit_is_one_undo_step`

**Result:** ✅ passed in 0.03 s · [line 115](../../tests/test_codons.py#L115) · **Area:** Codon recoding · **Checked against:** in-test reference model · **Strength:** 🟢 strong

**Why it matters:** Without it, recoding could ignore the chosen usage table (defeating its purpose), be irreproducible between runs, or leave the document in a state undo cannot restore.

Checks that 'highest frequency' always picks the most used codon, that 'frequency-matched' reproduces the table's shares statistically, that a zero-frequency codon is avoided unless it is the only option, that a seed makes the result reproducible, that a non-codon selection is refused, and that applying a recoding is a single undo step which a locked sequence refuses. A CDS through the origin of a circle is read and rewritten whole, the write being one undo step.

| # | Input | Expected output |
|---|---|---|
| 1 | 300 random codons (stop codons excluded: an internal stop is now read through and kept as written) recoded with method HIGHEST against the uneven table | every codon equals the most-used synonym for its amino acid, computed in the test from the table |
| 2 | CTG x 3000 with a Leu table CTG 50, others 10 each | CTG share ~0.5 (+-0.04), CTA share ~0.1 (+-0.03) |
| 3 | CTG x 200 with CTG set to 0 / TGG x 10 with TGG set to 0 | CTG never chosen; TGG kept because Trp has no synonym |
| 4 | the same CDS recoded with seed 3 twice, then seed 4 | identical with the same seed, different with another; ValueError 'whole number of codons' for 'ATGAA' |
| 5 | selections of 10 bases, a caret, and 30 bases | 'whole number of codons' message; 'Select a CDS' message; a 30 bp selection read as strand +1 starting at 0 with those bases |
| 6 | applying a recoding to a minus-strand CDS via overwrite_bases, then undo | sequence changes but keeps its length, the CDS reads the recoded bases, all feature kinds/locations/labels unchanged, one undo restores the original bases |
| 7 | ring = gene[8:] + TTTTTT + gene[:8] (gene ATGAAACCCGGGTAA), CDS join(14..21,1..7); cds_codons, cds_source, overwrite_bases of ATGAAGCCAGGCTGA, undo | protein MKPG*; codon 3 reads (20,19,22), its end past the length; source (gene, 13, 28); sequence new[8:] + TTTTTT + new[:8], location unchanged, one history step; undo restores the ring and the step count |
| 8 | the same edit with dna_locked = True | overwrite_bases returns False and the sequence is unchanged |

**Review notes:**

- The frequency-matched tolerance (+-0.04 on 3000 codons) is loose enough that a moderately skewed sampler would pass.
- The random sequence is built without stop codons because the recoder now keeps an internal stop as written; that keeping is tested in the transl_except and genetic-code tests, not here.

## `test_comparing_a_cds_under_two_genetic_codes`

**Result:** ✅ passed in 0.00 s · [line 194](../../tests/test_codons.py#L194) · **Area:** Genetic code comparison · **Checked against:** hand-computed · **Strength:** 🟢 strong

**Why it matters:** Without it, the comparison that tells a user a gene will be truncated in another host (TGA read as stop instead of Trp) could point at the wrong codon or miscount the final stop.

Checks that comparing a CDS under two genetic codes reports the gained and lost internal stops at the right codon numbers, that the terminal stop is not counted as internal, that identical codes differ nowhere, and that the rendered comparison numbers its rows and marks differences.

| # | Input | Expected output |
|---|---|---|
| 1 | ATG TGA GCT TAA compared Mycoplasma(4) -> standard(1) | proteins 'MWA*' and 'M*A*'; gained == [2], lost == [], differ == [2] |
| 2 | the same compared standard -> Mycoplasma | lost == [2], gained == [] |
| 3 | ATGGCTTGA under codes 1 and 11 | differ, gained and lost all empty |
| 4 | ATGGCTTGA under codes 1 and 4 | differ == [3], gained == [] - the last codon is a terminal stop, not an internal one |
| 5 | comparison_html of ATG + TGA x 12 + TAA, codes 4 and 1 | HTML names both codes, contains the difference marker, a stop symbol and the row number 14 |

**Review notes:**

- The HTML assertion is a weak substring check ('14' could match anything).

## `test_recoding_into_another_genetic_code_keeps_the_protein`

**Result:** ✅ passed in 0.01 s · [line 216](../../tests/test_codons.py#L216) · **Area:** Codon recoding · **Checked against:** hand-computed · **Strength:** 🟢 strong

**Why it matters:** Without it, moving a gene to a host with another genetic code could change the protein (a TGA written for Trp left as a stop, or a target stop codon used inside the gene) and the user would only find out when the gene fails to express.

Checks that recoding under a target genetic code translates to the same protein: codons are chosen from the target code, a codon the target reads as a stop is never used for an amino acid, the final stop stays a stop, the highest-frequency method may pick TGA for Trp under code 4, and an amino acid with no codon in the target is refused with a sentence.

| # | Input | Expected output |
|---|---|---|
| 1 | ATG TGA GCT TGA TAA read under code 4, recoded into code 1 with the uneven table | both TGA become TGG, ATG unchanged; protein MWAW* under code 4 before and under code 1 after; differ == [] |
| 2 | the demo CDS and ATG + TGG x 30 + TAA, from code 1 into codes 4 and 11, methods MATCHED and HIGHEST | protein identical to the source; no stop codon of the target before the last codon; the last codon is a stop of the target |
| 3 | ATG + TGG x 30 + TAA, HIGHEST, a table where TGA has 30 per thousand and the rest 1, target code 4 | ATG + TGA x 30 + TAA (TGA is Trp in code 4 and the most used) |
| 4 | the same Trp gene with a target code that has no codon for W | ValueError matching 'no codon for W' |

**Review notes:**

- The built-in tables are not used: an uneven synthetic table keeps the expected codons hand-checkable.

## `test_keep_codons_changes_only_the_genetic_code_and_warns_about_a_cut_gene`

**Result:** ✅ passed in 0.00 s · [line 249](../../tests/test_codons.py#L249) · **Area:** Codon recoding · **Checked against:** hand-computed · **Strength:** 🟡 adequate

**Why it matters:** Without it, choosing 'Keep codons' (only change the genetic code) could rewrite bases, or fail to warn that a TGA written for Mycoplasma becomes a stop and cuts the gene short in the standard code.

Checks that the Keep method leaves the DNA untouched and reports the protein under both codes, that the summary warns in red when a stop is gained inside the gene, that nothing is written for bare DNA or when the code does not change, and that the side-panel HTML shows the DNA before and after and the target protein.

| # | Input | Expected output |
|---|---|---|
| 1 | ATG TGA GCT TAA, code 4 -> code 1, method KEEP | sequence unchanged, 0 changed, proteins MWA* and M*A*, gained == [2] |
| 2 | summary of that result for a CDS of table 4 with no feature index | a note of level 'bad' containing 'cut short' |
| 3 | would_change for bare DNA / for a CDS of table 4 with an index / for a CDS already of table 1 | False / True / False |
| 4 | comparison_html of the result | contains 'DNA before', 'DNA after', 'Protein, code 1', the difference marker and 'TGA' |

**Review notes:**

- The HTML assertions are substring checks; the layout of the side panel is not tested (no widget tests).

## `test_recoding_a_cds_with_transl_except_keeps_that_codon_and_updates_transl_table`

**Result:** ✅ passed in 0.00 s · [line 265](../../tests/test_codons.py#L265) · **Area:** Codon recoding · **Checked against:** hand-computed · **Strength:** 🟡 adequate

**Why it matters:** Without it, a selenocysteine codon (/transl_except) could be silently rewritten to a normal codon, or Apply could leave the CDS's /transl_table out of step with the bases.

Checks that a CDS with /transl_except is refused unless the caller allows it, that the excepted codon is kept as written and reported, that the protein is unchanged, and that Apply writes the new bases and the CDS's /transl_table.

| # | Input | Expected output |
|---|---|---|
| 1 | ATG TGA GCT GCT TAA with a CDS 1..15 carrying transl_except (pos:4..6,aa:Sec), selected; cds_source with and without allow_exceptions | a refusal string without; with it exceptions == {1: 'U'} and the feature index |
| 2 | recode_source for code 4, HIGHEST, uneven table | kept == [2], codon 2 still TGA, differ == [], a summary note containing 'kept as written' |
| 3 | apply_recode, then undo twice | True; sequence equals the recoded one and transl_table == '4'; first undo removes transl_table with the bases still recoded; second undo restores the original bases |

**Review notes:**

- Undo takes two steps: the qualifier edit and the base overwrite are separate history steps, so one Ctrl+Z leaves new bases under the old /transl_table. Arguably the two should be one step.
- Only code 4 and one excepted codon are covered.

## `test_usage_tables_their_files_and_what_they_say_about_a_gene`

**Result:** ✅ passed in 0.15 s · [line 290](../../tests/test_codons.py#L290) · **Area:** Codon usage tables and genetic codes · **Checked against:** round-trip/self-consistency · **Strength:** 🟢 strong

**Why it matters:** Without it, a user's imported or self-made codon table or genetic code could be lost, mis-parsed, or silently saved nowhere, and the adaptation index and checkup notes computed from it could be wrong.

Checks that the 13 built-in RefSeq tables are complete (64 codons adding up to 1000), read-only and the default (E. coli K-12); CSV import/export including the genetic code column and the files that must be refused; where user tables live and how failures to write are reported; the CAI and rare-codon maths; the checkup note that uses the active table; and saving, deleting and translating with recoded genetic codes. code_for_table (what the Recode dialog's code box follows) gives a table's own code and keeps the box's code for a table with none.

| # | Input | Expected output |
|---|---|---|
| 1 | fresh data folder: builtin_tables(), DEFAULT, user_tables(), active_name(), active() | at least 10 built-in tables (13 shipped) including DEFAULT; each with 64 codons summing to 1000 (+-0.5) and a source 'NCBI RefSeq GCF_'; E. coli ATG 27.91, GCG 34.00, CTG 53.29, AGG 1.08 per thousand (+-0.01); user_tables() == {}; active_name() == '' and active().name == DEFAULT; saving or deleting the built-in raises 'built-in'; all_tables() still lists it; checkup.codon_notes('ATG' + 'CTG'*20 + 'TAA') == []; every built-in table carries its genetic code, 1 or 11 (the code the Recode dialog preselects) |
| 2 | write_csv of a flat table (AAA=40) then read_csv | name 'My organism', source 'a paper', AAA 40.0, 64 codons |
| 3 | a headerless codon/frequency list using U instead of T | TTT 0 and GGG 63 (accepted) |
| 4 | CSV with 1 row / with codon 'XYZ' / with amino acid 'B' / with no aa column | ValueError '64 codons'; ValueError 'not a codon'; ValueError 'not an amino acid'; aas is None but the table is accepted |
| 5 | write_csv with a saved recoded code (AGA, AGG removed from table 11) | file contains '# code: Export test code', header 'codon,aa,per_thousand,start', 'AGA,X,' and 'ATG,M,'; reading it back restores aas, starts, code_name and the frequencies |
| 6 | duplicate + save_user of a table named 'Recoded host' | Recoded_host.json under OPENDNA_DATA_DIR; listed once with note 'Copy of Original.'; a blank name raises 'needs a name'; a corrupt JSON file in the folder is ignored; after delete_user the active table is cleared |
| 7 | fileio.replace monkeypatched to raise PermissionError | save_user and genetic_code.save_code raise ValueError 'could not be saved...' and nothing is registered |
| 8 | CAI with a table where CTG=50 and CTA=1 | cai('CTGCTGCTG')==1.0, cai('CTACTA')==1/50, cai('CTGCTA')==sqrt(1/50) (geometric mean), cai('ATGTGGTAA') is None; rare_codons finds (3,'CTA'); a never-used codon scores 0.01; adaptiveness gives CTA 0 and omits stops |
| 9 | active table 'Host' (CTG 50, CTA 0.5), checkup.codon_notes | no note for ATG+CTG*20+TAA; one note for CTA*20 containing 'adaptation index 0.01 for Host' and '20 rare codons (CTA)'; a missing active table still returns a list |
| 10 | built-in recoded codes 101/102 and a user code saving/deleting | removed_codons(101)==['TCA','TCG','TAG'], 7 for 102; translate('ATGTCGTAGTCATAA',101)=='MXXX*'; user code id >= FIRST_USER with its JSON file, translate('AGAAGG')=='XR'; duplicate name, built-in id and a 4-letter table all raise; after delete the id and file are gone |
| 11 | genetic code tool setting switched to code 101 and back | protein_problems('ATGTCGAAATCATAA') reports 'uses codons this genetic code does not use: TCA, TCG', and nothing under the default code |
| 12 | code_for_table(table with code 11, 1) and (table with code None, 4) | 11; 4 |

**Review notes:**

- Far too large: CSV parsing, user-file storage, write failures, CAI maths, checkup notes and genetic-code management are six independent features in one test; a single failure stops the rest from running.
- Mutates global state (active table, tool settings) and relies on try/finally to clean up.
- The E. coli values are counted from NC_000913.3 by scripts/codon_table_build.py and pinned here: they confirm the shipped file, not the counting.
