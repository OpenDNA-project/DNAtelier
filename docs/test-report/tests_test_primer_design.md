# `tests/test_primer_design.py`

[← all test files](README.md) · source: [`tests/test_primer_design.py`](../../tests/test_primer_design.py)

## `test_primer_check_levels_follow_their_limits`

**Result:** ✅ passed in 0.02 s · [line 75](../../tests/test_primer_design.py#L75) · **Area:** Primer quality checks · **Checked against:** independent implementation · **Strength:** 🟡 adequate

**Why it matters:** Without it, the green/orange/red verdicts on a primer could fire at the wrong value or ignore the user's own limits, so primers that will not work would look fine (or vice versa) before they are ordered.

Checks that the documented default limits (the Run limit and the ? limits of hairpins and dimers among them) are exactly what the settings declare and that they are stored in the data folder, that Tm, GC, 3' clamp, hairpin and self-dimer levels change exactly at their thresholds and follow the limits when they are moved, and that verdicts roll up with a short primer getting none. Last, compares the hairpin and dimer free energies of the Rust core with primer3-py's thal on a fixed list, with a tolerance per case.

| # | Input | Expected output |
|---|---|---|
| 1 | primer_db.settings() and the CHECKS tool settings | INI format file at data_dir()/settings.ini (tool_settings.store()); declared defaults equal DEFAULT_LIMITS exactly (11 limits plus run_max and the four ? limits) |
| 2 | band(v, 52, 65, 7) for 51.9, 52, 65, 65.1, 72, 72.1, 45, 44.9 | warn, ok, ok, warn, warn, bad, warn, bad |
| 3 | Tm values 51.9 / 52 / 58 / 65 / 65.1 / 72 / 72.1 / 45 / 44.9 / 20 | warn, ok, ok, ok, warn, warn, bad, warn, bad, bad |
| 4 | tm_low 55 and tm_margin 2, Tm 53.0 then 52.9 | warn then bad - moving the limit moves the verdict |
| 5 | 20 nt primers with 4,5,6,7,8,12,13,14,15,20 G's | bad, bad, warn, warn, ok, ok, warn, warn, bad, bad; with gc_low 45 / gc_margin 5 the 8/9/10 cases give warn, ok, ok; lower-case bases count the same |
| 6 | primers ending ATATA / ATATG / AGCTA / AGCTG / CGCTG / GCGCG | 0 GC in the last 5 -> warn; 1-3 -> ok; 4-5 -> warn; with clamp_max 4 the 4-GC end becomes ok |
| 7 | a clean primer, a GGATCC...GGATCC loop, a GC-clamped hairpin, the loop primer as self-dimer and ACGCGTACGCGTACGCGT | ok/ok; hairpin warn then bad; self-dimer warn (3' end dG -7.2) then bad (-23.6) |
| 8 | hairpin_bad set 0.01 either side of the primer's own hairpin dG (and the same for dimer3_bad / dimer_bad) | verdict flips warn <-> bad exactly at the crossing; setting only the 'anywhere' limit still gives bad |
| 9 | a 4-base primer / worst() over mixed levels / checks_html | [('Primer','info','Type at least 8 bases.')]; worst gives warn, bad, info and info for an empty list; the HTML carries the ok and bad marks and the value text |
| 10 | 16 oligos (perfect, mismatched, bulged and internal-loop hairpins, 3' self-dimers, M13 forward, GC rich, AT rich, T10A10) and 4 pairs, Na 50 mM, Mg 1.5 mM, dNTP 0.6 mM, primer 50 nM | core hairpin and self-dimer dG within a per-case tolerance of primer3.calc_hairpin / calc_homodimer (0.1 to 1.6 kcal/mol); core dimer of each pair within 0.1 to 1.1 of calc_heterodimer, with dG(any) <= dG(3' end) <= 0 |

**Review notes:**

- Tm is stubbed to a fixed value, so the actual melting-temperature calculation is not exercised here.
- The last section is skipped when primer3-py is not installed (importorskip; a test-only dependency): the sections above still run.
- primer3-py ships thal of Primer3 release 2.6.1; the Rust port follows Primer3's development branch, which changed thal (mismatched internal loops, one end term per helix end, tetraloop entropies, salt correction inside the alignment, duplex initiation -5.6 cal/(K mol)). So the two differ by design, and the tolerances are the largest deviation measured plus a margin, not a claim of equality.
- A tolerance of 1.6 kcal/mol on some self-dimers would let a moderate error in those structures pass; the pinned values in the Rust tests cover them.

## `test_where_a_primer_comes_from_decides_how_it_is_kept`

**Result:** ✅ passed in 0.03 s · [line 200](../../tests/test_primer_design.py#L200) · **Area:** Primer sources and storage · **Checked against:** round-trip/self-consistency · **Strength:** 🟢 strong

**Why it matters:** Without it, a primer from the shared database could be confused with one stored in the file, be drawn in the wrong colour or hidden by the wrong filter, or an imported primer could fail to be saved or to undo cleanly.

Checks the flags, colour and display-filter behaviour of the four primer origins (database only, file, both, designed here), which primers can be imported into the file, that importing is one undo/redo step with the right history text, and that imported, designed and newly made primers are all written to the file and come back as the file's own.

| # | Input | Expected output |
|---|---|---|
| 1 | editor whose file holds 'mine' and 'both', database holds 'dbonly' and 'both', 'temp' designed in session | four sites; dbonly (db, not file, provisional); mine (file, not provisional); both (db and file, not provisional - the file's style wins); temp temporary and provisional |
| 2 | primer_color of each | dbonly and temp use TEMP_COLOR; mine and both use PRIMER_COLOR |
| 3 | display settings primers/db_primers/file_primers toggled | all four drawn; only dbonly with file_primers off; mine, both and temp with db_primers off; nothing with primers off |
| 4 | ed.primers_to_import(['dbonly','temp','both']); the database rows were added with add_primers(None, ...) | [('dbonly', DBONLY), ('temp', TEMP)] - 'both' is already in the file |
| 5 | Editor.import_primers([('dbonly', DBONLY)]) | exactly one new history step, text 'Imported primer dbonly to this sequence'; the site becomes from_file, not provisional, PRIMER_COLOR, described as 'in this file'; nothing left to import |
| 6 | undo then redo | provisional again with 'not in this file'; redo restores the imported state |
| 7 | importing 'temp', saving, reopening the file | all of mine, both, dbonly, temp written as primer_bind features; after removing dbonly from the database the reloaded file still has all four as regular file primers |
| 8 | a fresh editor on the unsaved document | 'temp' still present and provisional |
| 9 | add_primers(made, [('madehere', ...)], in_file=True) then save | not provisional and written into the file |

## `test_primers_are_designed_for_a_target_at_or_across_the_origin_of_a_circle`

**Result:** ✅ passed in 0.34 s · [line 260](../../tests/test_primer_design.py#L260) · **Area:** Primer design on circular DNA · **Checked against:** property/invariant · **Strength:** 🟡 adequate

**Why it matters:** Without it, designing primers for a target at or across a plasmid's origin could return nothing, or primers whose bases are not actually on the template or whose product does not contain the target.

Checks that on a circular 3000 bp sequence the designer returns pairs for a target at base 1, at the last base and across the origin, with the search window at 0 (the product is exactly the target) and at 40 bp, that each primer's bases really match the template read round the circle, that each primer's 5' end is within the window of the target, that the reported product size is consistent, and that a linear sequence designs from base 1 but not for a target shorter than a primer.

| # | Input | Expected output |
|---|---|---|
| 1 | circular 3000 bp, targets (0,200), (2800,3000), (2900,3100) (across the origin), window 0 (no Tm limit) and 40 | non-empty pairs in every case |
| 2 | each returned pair | fwd bases equal (seq*2)[start:end]; rev bases equal the reverse complement of (seq*2)[start:end] |
| 3 | the gap between each primer's 5' end and the target | both (start - fwd.start) mod n and (rev.end - end) mod n are <= the window |
| 4 | the reported size | size == before + (end-start) + after; with window 0, size == end-start |
| 5 | the same sequence as a line, targets (0,200) and (500,700), then (0,10) | pairs for the first two; none for a 10 bp target |

**Review notes:**

- Only checks that pairs exist and are self-consistent; nothing here checks that the chosen primers are good ones (Tm, specificity), so a designer returning poor pairs would pass.

## `test_the_files_written_for_ordering`

**Result:** ✅ passed in 0.03 s · [line 285](../../tests/test_primer_design.py#L285) · **Area:** Oligo order files · **Checked against:** hand-computed · **Strength:** 🟢 strong

**Why it matters:** Without it, the plate file sent to a synthesis company could put oligos in the wrong wells, overflow past well 96, drop the scale or purification, or corrupt names and sequences - a real-money error.

Checks that the IDT plate export fills wells down the columns, starts a new plate file after 96 oligos, writes scale and purification on every row, handles odd names and degenerate bases in both formats, and refuses an empty order without writing anything.

| # | Input | Expected output |
|---|---|---|
| 1 | 10 oligos exported to o.csv | header ['Well Position','Name','Sequence','Scale','Purification']; wells A1,B1,...,H1,A2,B2 |
| 2 | 100 oligos | two files o_plate1.csv and o_plate2.csv; first has 96 rows ending at H12; second has 4 rows starting at A1 with name P96 |
| 3 | 2 oligos with scale '100nm' and purification 'HPLC' | every row carries ('100nm','HPLC') |
| 4 | name 'fwd, "A" primer' in plate and plain formats | name preserved verbatim in both; plain file is [name, sequence] |
| 5 | name containing a tab and a newline, plain format | written as 'a b c' (whitespace becomes a space) |
| 6 | sequence 'acgtNNRYacgt', plain format | 'ACGTNNRYACGT' - degenerate bases kept, upper-cased |
| 7 | an empty order into an empty directory | ValueError and no file created |

## `test_one_ruleset_scores_every_primer_and_the_designer_ranks_by_it`

**Result:** ✅ passed in 0.27 s · [line 324](../../tests/test_primer_design.py#L324) · **Area:** Primer quality checks · **Checked against:** independent implementation · **Strength:** 🟢 strong

**Why it matters:** Without it, the three places that judge a primer (the Primers panel, the PCR designer, the Assembly and KLD oligos) could drift apart again, so a pair could rank first and still be marked ✗; and the designer could go back to scoring only the 25 candidates that looked best before specificity was checked, quietly offering a primer that primes twice when a clean one existed.

Checks that one function scores every primer and that the score is the documented distance outside each ✓ band: 1 point per °C of Tm, per 5 % of GC and per G/C of 3' clamp, 2 per base of a run, and BAD (10) for any ✗. Checks that the designer's candidate penalty is exactly the Tm distance plus that score, that the Primers panel and an Assembly oligo give the same level for every check of the same sequence, that an off-target site costs how far above the minimum Tm of a site it melts (and costs nothing when it melts below it), and that the lazy best-first scan returns exactly what scoring every candidate returns while scoring fewer of them - on a template built so that every one of the best KEEP candidates primes in both copies of a repeated block and the clean primer is the one just outside the old cut.

| # | Input | Expected output |
|---|---|---|
| 1 | intrinsic_checks of ACACGTCAGCACGAAACTTGTT (Tm 61.5, GC 45 %, 1 G/C in the last 5, no run, no structure) | every level ok and score 0.0 |
| 2 | tm_high set to its Tm - 3; gc_high to its GC - 10; clamp_max to 0 | score 3.0; 2.0; 1.0 |
| 3 | ACACGTCAGCTTTTTTCTTGTT (a run of 6) with run_max 6, then 4, then 5 | ok and a baseline score; bad and baseline + 4 + BAD; warn and baseline + 2 |
| 4 | GCGCGCGCAAAAGCGCGCGC (a hairpin past the ✗ limit) | worst level bad and a score above BAD |
| 5 | primer_design.candidate(clean, 60.0, conditions, inf) | penalty == \|Tm - 60\| + score(intrinsic_checks(clean)) |
| 6 | primer_checks(editor, clean) and assembly.oligo_checks((name, clean, len, ''), the same Document) | the same level for Tm, GC, 3' clamp, Run, Hairpin, Self-dimer, Binds here and Non-specific (sequence) |
| 7 | the whole primer present twice in the sequence | Non-specific (sequence) is bad |
| 8 | a decoy holding only the primer's last 12 bases, with the minimum Tm of a site at its default 40 °C, then at 20 °C | ok (the site melts too low to count); then warn with excess == the site's Tm - 20, above 0 |
| 9 | a 300 bp block repeated with one base changed, the forward candidates of a 60 bp window at base 480: the best KEEP by their own checks, scored for specificity, against settle() | settle's best penalty is more than 5 points better than anything the old cut could reach |
| 10 | settle(doc, candidates) against scoring all 488 candidates and taking the best KEEP | the same sequences in the same order, with fewer than 488 specificity scorings |
| 11 | design(editor, 480, 680, window=60) on that template | pairs are still found |
