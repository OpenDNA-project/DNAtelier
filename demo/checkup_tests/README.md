# Plasmid Checkup test plasmids

Three circular GenBank files built from real parts of pLannotate's own database (its `snapgene` set: AmpR, KanR, CmR, TetR, lacI, araC,
EGFP, mCherry, CMV, SV40, bGH, T7, trc, araBAD, rrnB, ori, p15A, ...). Names and types are the ones pLannotate uses. I ran pLannotate on
the three files: it finds every part at the place it was put (a mutated part comes back with 99 % identity; the dead promoter only as a
"fragment"). Open each one, show the Plasmid Checkup pane, or run `DNAtelier-cli checkup FILE.gb`.
`build/build.py` rebuilds them; `answer_key.json` is the machine-readable version of the tables below.

Result of the checkup as of 2026-12-15 (branch claude/site-open-source). CAUGHT = the tool says something that points at the error.

## pTEST1_bacterial.gb (8,327 bp, E. coli)

| Planted error | Result | What the tool said |
|---|---|---|
| EGFP lost 1 base (frameshift) | CAUGHT | Unlikely: length not a multiple of 3, stop at codon 113 of 239 |
| rrnB T1 terminator between trc promoter and mCherry | CAUGHT | Not expressed: "trc promoter is stopped by rrnB T1 terminator before it" |
| TetR start codon ATG -> ATA | CAUGHT | Unlikely: "starts with ATA, not a start codon" |
| CmR cloned backwards behind its promoter | CAUGHT | Not expressed: no promoter on its strand |
| KanR with its RBS 45 bp away | CAUGHT | Unlikely: no RBS before the start codon |
| araC behind a trc promoter with both boxes destroyed (still annotated "promoter") | MISSED | Expressed, no warning |
| AmpR Ser70 -> Ala (dead beta-lactamase) | MISSED | Expressed (its RBS is predicted in phase 2 and is a feature like another), no hint of the mutation |
| Three resistance genes (AmpR, KanR, CmR) on one plasmid | not reachable | the other planted errors leave only AmpR Expressed (KanR Unlikely, CmR Not expressed), and only genes that are Expressed or Likely count: no "3 selection genes" info |

## pTEST2_mammalian.gb (8,166 bp, CMV / SV40 cassettes + AmpR / ori)

| Planted error | Result | What the tool said |
|---|---|---|
| NeoR with a weak Kozak (T at -3, C at +4) | CAUGHT | Likely: "weak Kozak context" |
| CMV-mCherry on the minus strand with no polyA | CAUGHT | Unlikely: "no polyA signal downstream" |
| NeoR as 2nd gene on the mRNA of mCherry, no IRES / 2A | caught (since slice 3) | Unlikely: "no IRES between it and mCherry" |
| ATG in the 5' UTR opening an upstream ORF in front of EGFP | ignored on purpose | Expressed: its context (tCCATGC) is weak, and the checkup notes an upstream ATG only when its Kozak context is adequate or strong |
| Controls: CMV-EGFP-bGH, SV40-NeoR-SV40 pA, AmpR + ori | passed | Expressed / Likely |

## pTEST3_origins.gb (5,355 bp, numbering starts inside a gene)

| Planted error | Result | What the tool said |
|---|---|---|
| araBAD promoter with no araC on the plasmid | CAUGHT | note: "the host must provide the regulator" |
| An AT-rich stretch annotated as terminator | CAUGHT, but only in the window | unit "rho-dependent?" (not in the CLI JSON) |
| RBS annotated on the wrong strand | CAUGHT | Unlikely: no RBS |
| Two ColE1-type origins + a p15A | CAUGHT | "2 origins of the ColE1 group: one is enough" |
| mCherry with a 1-base deletion cancelled by a 1-base insertion 14 bases later (5 wrong residues, no stop) | MISSED | Expressed |
| No antibiotic resistance gene at all | not reachable | the file does carry CmR (and the control CmR across position 1 is Expressed), so the plasmid is rightly not warned; the plant needs a build without any resistance gene |
| Control: cat promoter -> CmR spanning position 1 | passed | Expressed |

## Noise seen on correct parts (false alarms)

- `lacI` (constitutive promoter) gets "IPTG-inducible": the pattern `\blac` also matches "lacI promoter".
- Real terminators flagged "rho-dependent?": the T7 terminator (48 bp) and rrnB T2 alone, because only perfect hairpins are found.
- Native AmpR / lacI ribosome binding sites are found in phase 2 (Find Elements) as predicted RBS (4 of 6 bases of AGGAGG is accepted) and, accepted, give an Expressed verdict with no doubt (before the phases: Likely, "weak RBS ... relies on predicted elements").
