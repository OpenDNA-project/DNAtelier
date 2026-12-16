# Plasmid Checkup: is OSTIR a better RBS predictor than the Shine-Dalgarno rule?

Slice 5 of issue #77. Date of the run: 2026-12-15. Verdict: **no, do not adopt it.** The built-in rule stays as it is, and nothing about OSTIR
was added to the application.

## What was asked

The checkup's built-in RBS rule (`find_rbs` / `sd_match`) accepts a match of at least 4 of the 6 bases of AGGAGG in the 20 bases before a start
codon and calls 4 of 6 "weak". It flags the native, working RBS of AmpR (bla) and lacI as "weak RBS". OSTIR (Barrick lab) predicts a
translation initiation rate from the sequence around a start codon. The question: does OSTIR remove those two false alarms without creating
new ones (a real negative scored as strong)?

## What was installed (and the licences)

| Part | Version | Where | Licence |
|---|---|---|---|
| OSTIR (PyPI `ostir`) | 1.1.3 | new conda environment `dnatelier-ostir` (Python 3.12), WSL Ubuntu-24.04, beside the existing `dnatelier-plannotate`, which was not touched | GNU GPL v3 (the LICENSE file in the package is the GPL-3.0 text; the package metadata says "GPLv3+") |
| ViennaRNA Python module (PyPI `ViennaRNA`) | 2.8.0 | same environment, needed by OSTIR (`pip install ostir` alone fails with `No module named 'RNA'`) | The Vienna RNA Package's own licence (its COPYING file): free for research, education and commercial use and modification, but not to be redistributed for a fee, credit to the authors and the University of Vienna required, and "contact the authors" to include it in a commercial product. It is not an OSI licence. |
| numpy | 2.5.5 | same environment (OSTIR's only declared dependency) | BSD |

Consequences for DNAtelier (AGPL-3.0): OSTIR could only ever be run as a separate process in its own environment, never imported and never
bundled in the installer, exactly as pLannotate is. OSTIR prints a harmless warning "RBS Calculator Vienna is missing dependency ViennaRNA"
when the pip wheel is used (it looks for the `RNAfold` programs on the PATH but computes through the Python module); a helper would have to
ignore it. The environment was left in place; it can be removed with `conda env remove -n dnatelier-ostir` in WSL.

Citation, if it had been used: Roots et al., OSTIR, Journal of Open Source Software, 2021 (repository barricklab/ostir).

## The evaluation set

All sequences are read 5'->3' on the strand of the gene, 100 bases before the start codon (fewer when the plasmid has fewer: lacI in pTEST1
has 78) and the first 50 bases of the CDS after it. OSTIR was asked about the start codon only (`start = end = position`; checked on two
cases that scanning the whole sequence gives the same number). The built-in rule was run on the same sequence with its default reach of 20 bp
(`checkup.sd_match`): "none" is below 4 of 6 ("no RBS before the start codon"), "weak" is 4 of 6, "ok" is 5 or 6.

- **Named positives (14)**: AmpR in pBAD30 (native context) and in pTEST1; lacI in pTEST1 and in the BW25113 genome; araC in pBAD30 and in the
  BW25113 genome; cat in pFG051; eilR behind GSG_RBS; EGFP and mCherry in pTEST1 behind the RBS part; KanR, CmR and TetR each built from the
  parts file with its RBS part 6 bp before the start; the T7 gene 10 leader before EGFP. The T7 leader is the standard pET vector leader typed
  in, because no file of the repository holds it (the parts file's "T7 promoter" is only the 19 bp promoter).
- **Random native genes (300)**: 300 genes of the BW25113 E. coli K-12 genome (seed 20260101), with an ATG, GTG or TTG start and 100 bases
  before it. They are working genes, so they stand for real RBSs of every strength.
- **Negatives**, made from every positive: the upstream bases replaced by random A and C only (no G, so no Shine-Dalgarno at all); the
  upstream bases shuffled (may contain a Shine-Dalgarno-like match by chance); the built-in rule's best 6 bases with their G turned to C
  (a mutated SD).
- **Planted errors of pTEST1 (3)**, for information: KanR with its RBS 45 bp away, CmR backwards, TetR with ATA as start codon.

Limits of the set: all E. coli K-12 (or its plasmid parts); the negatives are artificial (a shuffled leader is not a measured non-RBS), and
the A/C and mutated-SD negatives are built from the built-in rule's own definition, so they favour the built-in rule (see the AUC rows).

## Results: the named cases

OSTIR rate in its own arbitrary units (higher = more initiation); SD = best match of AGGAGG; negatives show OSTIR rate and, in brackets, the
built-in verdict.

| Case | Start | OSTIR | Built-in | A/C filler | shuffled | SD mutated |
|---|---|---|---|---|---|---|
| AmpR, pBAD30 native | ATG | 383 | 4/6 AAAAGG weak | 507 (none) | 443 (none) | 199 (none) |
| AmpR, pTEST1 | ATG | 108 | 4/6 AAAAGG weak | 70 (none) | 210 (none) | 210 (none) |
| lacI, pTEST1 | GTG | 39 | 4/6 AGGGTG weak | 32 (none) | 193 (none) | 7 (none) |
| lacI, BW25113 native | GTG | 39 | 4/6 AGGGTG weak | 245 (none) | 265 (ok) | 7 (none) |
| araC, pBAD30 native | ATG | 383 | 4/6 TGGCGG weak | 184 (none) | 0.2 (none) | 94 (weak) |
| araC, BW25113 native | ATG | 1,083 | 4/6 TGGTGG weak | 194 (none) | 0.0 (none) | 237 (weak) |
| cat, pFG051 | ATG | 1,616 | 5/6 AGGAGC ok | 450 (none) | 383 (weak) | 3,190 (ok) |
| eilR, GSG_RBS | ATG | 5,081 | 6/6 AGGAGG ok | 16 (none) | 3.7 (none) | 1.6 (none) |
| EGFP, T7 promoter + RBS part | ATG | 141 | 5/6 AAGAGG ok | 0.2 (none) | 23 (none) | 15 (none) |
| mCherry, RBS part | ATG | 2,505 | 5/6 AAGAGG ok | 91 (none) | 218 (weak) | 7.6 (none) |
| KanR, RBS part 6 bp before | ATG | 1,039 | 5/6 AAGAGG ok | 77 (none) | 0.1 (weak) | 153 (none) |
| CmR, RBS part 6 bp before | ATG | 8,656 | 5/6 AAGAGG ok | 92 (none) | 234 (weak) | 853 (none) |
| TetR, RBS part 6 bp before | ATG | 1,171 | 5/6 AAGAGG ok | 51 (none) | 0.3 (none) | 267 (none) |
| T7 gene 10 leader + EGFP | ATG | 191 | 5/6 AGAAGG ok | 1.8 (none) | 12 (none) | 12 (none) |
| *planted:* KanR, RBS 45 bp away | ATG | 136 | 2/6 none | | | |
| *planted:* CmR backwards | ATG | 194 | 2/6 none | | | |
| *planted:* TetR start ATA | ATA | no result | 5/6 ok | | | |

## Results: 300 native genes against the negatives

| | native genes | A/C filler | shuffled | SD mutated |
|---|---|---|---|---|
| OSTIR rate, median | 726 | 133 | 58 | 63 |
| OSTIR rate, 10th percentile of the group | 48 | 8 | 1 | 2 |
| OSTIR rate, 90th percentile of the group | 5,289 | 671 | 725 | 699 |
| built-in none / weak / ok | 63 / 141 / 96 | 300 / 0 / 0 | 206 / 79 / 15 | 286 / 13 / 1 |
| AUC of OSTIR rate, native genes vs this negative | | 0.78 | 0.82 | 0.80 |
| AUC of the built-in SD match count | | 0.995 | 0.79 | 0.94 |

Share of each group that passes ("not weak") at a cut-off on the OSTIR rate, and for the built-in rule:

| Rule | native genes | A/C filler | shuffled | SD mutated |
|---|---|---|---|---|
| OSTIR >= 30 | 92 % | 74 % | 60 % | 63 % |
| OSTIR >= 100 | 85 % | 56 % | 41 % | 42 % |
| OSTIR >= 300 | 71 % | 31 % | 20 % | 25 % |
| OSTIR >= 1000 | 41 % | 4 % | 5 % | 7 % |
| built-in, 4 of 6 or more (an RBS is found) | 79 % | 0 % | 31 % | 5 % |
| built-in, 5 of 6 or more (not weak) | 32 % | 0 % | 5 % | 0 % |

Inside the band where the built-in rule says "weak" (exactly 4 of 6), 141 native genes and 79 shuffled leaders fall; OSTIR's median rate is 688
for the native ones and 157 for the shuffled ones, but 89 % of the native and 67 % of the shuffled ones reach 50 or more: the two overlap
heavily. Of the 63 native genes the built-in rule finds no RBS for ("none"), 76 % have an OSTIR rate of 100 or more, so OSTIR does see RBSs the
Shine-Dalgarno rule misses.

## Decision and why

OSTIR does **not** meet the condition (remove the AmpR and lacI false alarms without creating new ones):

1. **lacI.** Its native context gets 39, below the median of the A/C filler negatives (133) and below the A/C-filler version of the same
   gene (245). To call it "not weak" the cut-off has to be at most about 30; at 30, 74 % of the A/C-filler negatives, 60 % of the shuffled and
   63 % of the mutated-SD leaders also pass as not weak. That is a flood of new false negatives for one removed false alarm.
2. **AmpR.** Its two contexts give 383 and 108, inside the range of the negatives (the A/C-filler negative of the same gene gets 507 and 70).
   Clearing both needs a cut-off of about 100, which still passes 56 % of the A/C filler and 41 % of the shuffled leaders.
3. A cut-off that does reject most negatives (300 or more; 1,000 for under 10 %) calls AmpR and lacI weak, and 29 % to 59 % of working native
   genes.
4. Overall discrimination is mediocre: AUC 0.78 to 0.82 for native genes against the negatives. Against the shuffled leaders (the fairest
   negative, not built from the rule's own definition) OSTIR is only slightly better than the built-in rule (0.82 against 0.79); against the
   two negatives that the built-in rule's definition favours, it is worse (0.78 against 0.995, 0.80 against 0.94). The rate is a thermodynamic
   model whose estimate for a weak or unstructured leader is noisy: the A/C filler (an A-rich, unstructured leader that pairs a little with
   the rRNA's U's) scores a median of 133 and up to 1,175.
5. Nothing is gained for lacI in truth either: LacI is a low-abundance protein, so a low initiation rate for it is plausible. The "weak RBS"
   note on it may be the right answer for a different reason than the Shine-Dalgarno count, and OSTIR's 39 agrees with the note.

The cost of adopting would be real (a second environment, a GPL tool with its own licence conditions and a non-OSI ViennaRNA licence, an
install path, a setting, a fallback for when it is missing) for no clear gain, so Part 2 (the integration) was not started.

## Threshold

No threshold is proposed: no cut-off on the rate separates the native positives from the negatives well enough (see the cut-off table: the
part of the curve that rejects most negatives, 300 and above, calls AmpR and lacI weak, and the part that clears lacI
passes most negatives). If someone wants to retry, the table gives the rate at which each group passes; the lowest named native positive is
lacI at 39 and the highest A/C-filler negative is 1,175.

## What was not covered (limits)

- Only E. coli (K-12 genome, its plasmid parts, the pET leader). No other host. OSTIR's default anti-Shine-Dalgarno is the E. coli one.
- 14 named positives and 300 random genes; the negatives are artificial, not measured. A larger or measured set (for example a library of
  RBS variants with measured expression) could rank OSTIR better than this one does.
- A single run with the default parameters, 100 bp before and 50 bp after the start codon. Other window lengths were not tried.
- One OSTIR version (1.1.3) and one ViennaRNA version (2.8.0). The real program was run by hand in WSL for this evaluation only; the
  application's tests never run it.
- One start codon per case: OSTIR gave no row for a non-start codon (ATA) and for one A/C-filler leader; these count as 0 in the aggregates.
- Not looked at: whether OSTIR's spacing and dG terms alone (not the final rate) would separate the groups better.
