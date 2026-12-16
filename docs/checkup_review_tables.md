# Plasmid Checkup: tables to review

Made 2026-12-15 for issue #77. Source of the names: pLannotate 2.0.0's `snapgene` database (every name below is one pLannotate can annotate). The proposed columns are my classification from each name and pLannotate's own description, nothing more: **review them**. A `?` marks a guess. "Today" is what the checkup does now with the same label. Write your decision in the last column (or just strike the row).

Expression hosts, bundled by default (a separate host only where the rules differ significantly): bacteria, phage polymerase (needs a phage RNAP), animal (mammalian, insect: Drosophila and baculovirus, worm: C. elegans; the organism is shown for information), yeast/fungi (budding and fission yeast, Pichia, Kluyveromyces, Ashbya, Aspergillus), plant.

## 1. Promoters (130 names)

| pLannotate name | Proposed host | Organism | Polymerase | Needs / regulation | Today | Today is wrong? | Your decision |
|---|---|---|---|---|---|---|---|
| 35SPPDK promoter | plant |  | Pol II |  | bacterial | yes | |
| ADE2 promoter | yeast/fungi |  | Pol II |  | bacterial | yes | |
| ADH1 promoter | yeast/fungi |  | Pol II |  | eukaryotic |  | |
| AOX1 promoter | yeast/fungi |  | Pol II | methanol | eukaryotic |  | |
| ARG4 promoter | yeast/fungi |  | Pol II |  | bacterial | yes | |
| Ac5 promoter | animal | insect | Pol II |  | bacterial | yes | |
| Act1 promoter | plant |  | Pol II |  | bacterial | yes | |
| AmpR promoter | bacteria |  | bacterial |  | bacterial |  | |
| AtU6 promoter | plant |  | Pol III |  | bacterial | yes | |
| AtU6-1 promoter | plant |  | Pol III |  | bacterial | yes | |
| CMV IE94 promoter | animal | mammalian (simian CMV) | Pol II |  | eukaryotic |  | |
| CMV promoter | animal | mammalian | Pol II |  | eukaryotic |  | |
| CMVd1 promoter | animal | mammalian | Pol II | truncated CMV | bacterial | yes | |
| CMVd2 promoter | animal | mammalian | Pol II | truncated CMV | bacterial | yes | |
| CMVd3 promoter | animal | mammalian | Pol II | truncated CMV | bacterial | yes | |
| CUP1 promoter | yeast/fungi |  | Pol II | copper | bacterial | yes | |
| CaMKII promoter | animal | mammalian | Pol II | neuron-specific | eukaryotic |  | |
| CaMV 35S promoter | plant |  | Pol II |  | bacterial | yes | |
| CaMV 35S promoter (enhanced) | plant |  | Pol II |  | bacterial | yes | |
| CeU6 promoter | animal | worm | Pol III |  | bacterial | yes | |
| EF-1α core promoter | animal | mammalian | Pol II |  | eukaryotic |  | |
| EF-1α promoter | animal | mammalian | Pol II |  | eukaryotic |  | |
| EM7 promoter | bacteria |  | bacterial |  | bacterial |  | |
| FLD1 promoter | yeast/fungi |  | Pol II | methanol / methylamine | bacterial | yes | |
| GAL1 promoter | yeast/fungi |  | Pol II | galactose (Gal4) | eukaryotic |  | |
| GAL1,10 promoter | yeast/fungi |  | Pol II | galactose, divergent | eukaryotic |  | |
| GAL10 promoter | yeast/fungi |  | Pol II | galactose (Gal4) | eukaryotic |  | |
| GAP promoter | yeast/fungi | two entries: S. cerevisiae TDH3 and Pichia GAP | Pol II |  | bacterial | yes | |
| H1 promoter | animal | mammalian | Pol III |  | Pol III (eukaryotic) |  | |
| H1-2O2 promoter | animal | mammalian | Pol III | doxycycline (Tet-regulated Pol III) | Pol III (eukaryotic) |  | |
| HIS3 promoter | yeast/fungi |  | Pol II |  | bacterial | yes | |
| HSV TK promoter | animal | mammalian | Pol II |  | bacterial | yes | |
| IE0 promoter | animal | insect | Pol II |  | bacterial | yes | |
| IE1 promoter | animal | insect | Pol II |  | bacterial | yes | |
| IL-2 promoter | animal | mammalian | Pol II | T-cell (minimal promoter) | bacterial | yes | |
| J23119 promoter | bacteria |  | bacterial |  | bacterial |  | |
| J23119(SpeI) promoter | bacteria |  | bacterial |  | bacterial |  | |
| LAC4 promoter (3') | yeast/fungi |  | Pol II | partial promoter (3' half) | bacterial; note: IPTG-inducible | yes | |
| LAC4 promoter (5') | yeast/fungi |  | Pol II | partial promoter (5' half) | bacterial; note: IPTG-inducible | yes | |
| LEU2 promoter | yeast/fungi |  | Pol II |  | bacterial | yes | |
| LYS2 promoter | yeast/fungi |  | Pol II |  | bacterial | yes | |
| MAS promoter | plant |  | Pol II |  | bacterial | yes | |
| MET17 promoter | yeast/fungi |  | Pol II | repressed by methionine | bacterial | yes | |
| MT promoter | animal | insect | Pol II | copper / cadmium (Drosophila) | bacterial | yes | |
| Mecp2 promoter | animal | mammalian | Pol II | neuron-specific | bacterial | yes | |
| Mini-TK promoter | animal | mammalian | Pol II |  | bacterial | yes | |
| NOS promoter | plant |  | Pol II |  | bacterial | yes | |
| OpIE-1 promoter | animal | insect | Pol II |  | bacterial | yes | |
| OpIE-2 promoter | animal | insect | Pol II |  | bacterial | yes | |
| OsU3 promoter | plant |  | Pol III |  | bacterial | yes | |
| PGK promoter | animal | mammalian | Pol II |  | eukaryotic |  | |
| PLtetO-1 promoter | bacteria |  | bacterial | aTc (TetR) | bacterial |  | |
| Pc promoter | bacteria |  | bacterial |  | bacterial |  | |
| Pm promoter | bacteria |  | bacterial | benzoate (XylS) | bacterial |  | |
| PpADE2 HC promoter | yeast/fungi |  | Pol II | weak 13-bp fragment: needs high-copy integration | bacterial | yes | |
| PpADE2 LC promoter | yeast/fungi |  | Pol II | strong 82-bp fragment: low-copy integration is enough | bacterial | yes | |
| PpTRP2 promoter | yeast/fungi |  | Pol II |  | bacterial | yes | |
| RPR1 promoter | yeast/fungi |  | Pol III |  | bacterial | yes | |
| RSV promoter | animal | mammalian | Pol II |  | eukaryotic |  | |
| SFFV promoter | animal | mammalian | Pol II |  | bacterial | yes | |
| SNR52 promoter | yeast/fungi |  | Pol III |  | bacterial | yes | |
| SP6 promoter | phage |  | phage RNAP | needs SP6 RNA polymerase | bacterial; note: needs its phage RNA polymerase |  | |
| SRα promoter | animal | mammalian | Pol II |  | bacterial | yes | |
| SV40 promoter | animal | mammalian | Pol II |  | eukaryotic |  | |
| T3 promoter | phage |  | phage RNAP | needs T3 RNA polymerase | bacterial; note: needs its phage RNA polymerase |  | |
| T5 promoter | bacteria |  | bacterial | IPTG (lac operators; LacI) | bacterial |  | |
| T7 promoter | phage |  | phage RNAP | needs T7 RNA polymerase (DE3 host) | bacterial; note: needs T7 RNA polymerase |  | |
| T7 Φ3.8 promoter | phage |  | phage RNAP | needs T7 RNA polymerase | bacterial; note: needs T7 RNA polymerase |  | |
| TBG promoter | animal | mammalian | Pol II | liver-specific | bacterial | yes | |
| TEF promoter | yeast/fungi |  | Pol II |  | eukaryotic |  | |
| TEF1 promoter | yeast/fungi |  | Pol II |  | eukaryotic |  | |
| TPGI promoter | yeast/fungi |  | Pol II | tet operators (TetR-repressed) | bacterial | yes | |
| TRE3G BI promoter | animal | mammalian | Pol II | doxycycline (Tet-On / Tet-Off), bidirectional | bacterial | yes | |
| TRE3G promoter | animal | mammalian | Pol II | doxycycline (Tet-On 3G / Tet-Off) | bacterial | yes | |
| TRE3GS promoter | animal | mammalian | Pol II | doxycycline (Tet-On / Tet-Off) | bacterial | yes | |
| TRE3GV promoter | animal | mammalian | Pol II | doxycycline (Tet-On / Tet-Off) | bacterial | yes | |
| TREmod/U6 promoter | animal | mammalian | Pol III | doxycycline (Tet-regulated Pol III) | Pol III (eukaryotic) |  | |
| TRP1 promoter | yeast/fungi |  | Pol II |  | bacterial | yes | |
| U6 promoter | animal | mammalian | Pol III |  | Pol III (eukaryotic) |  | |
| URA3 promoter | yeast/fungi |  | Pol II |  | bacterial | yes | |
| UbC promoter | animal | mammalian | Pol II |  | eukaryotic |  | |
| Ubi promoter | plant |  | Pol II |  | bacterial | yes | |
| adh1 promoter | yeast/fungi |  | Pol II |  | eukaryotic |  | |
| araBAD promoter | bacteria |  | bacterial | arabinose (AraC); glucose-repressed | bacterial; note: arabinose-inducible, glucose-repressed |  | |
| basic protein promoter | animal | insect | Pol II | late baculovirus promoter (the same p6.9 basic protein gene) | bacterial | yes | |
| bidirectional TRE promoter | animal | mammalian | Pol II | doxycycline (Tet-On / Tet-Off), bidirectional | bacterial; note: anhydrotetracycline-inducible | yes | |
| cat promoter | bacteria |  | bacterial |  | bacterial |  | |
| chicken β-actin promoter | animal | mammalian | Pol II |  | bacterial | yes | |
| copia promoter | animal | insect | Pol II |  | bacterial | yes | |
| cspA promoter | bacteria |  | bacterial |  | bacterial |  | |
| dU6-1 promoter | animal | insect | Pol III |  | bacterial | yes | |
| dU6-2 promoter | animal | insect | Pol III |  | bacterial | yes | |
| dU6-3 promoter | animal | insect | Pol III |  | bacterial | yes | |
| dsbA promoter | bacteria |  | bacterial |  | bacterial |  | |
| eft-3 promoter | animal | worm | Pol II |  | bacterial | yes | |
| gapdh promoter | bacteria |  | bacterial | Eggerthella lenta (a bacterium): Gram-positive | bacterial |  | |
| gp64 promoter | animal | insect | Pol II |  | bacterial | yes | |
| gpdA promoter | yeast/fungi |  | Pol II |  | bacterial | yes | |
| hPGK promoter | animal | mammalian | Pol II |  | bacterial | yes | |
| hSyn promoter | animal | mammalian | Pol II | neuron-specific | eukaryotic |  | |
| hsp16-48 promoter | animal | worm | Pol II | heat shock | bacterial | yes | |
| hsp70 promoter | animal | insect | Pol II | heat shock | bacterial | yes | |
| lac UV5 promoter | bacteria |  | bacterial | IPTG (LacI) | bacterial; note: IPTG-inducible |  | |
| lac promoter | bacteria |  | bacterial | IPTG (LacI) | bacterial; note: IPTG-inducible |  | |
| lacI promoter | bacteria |  | bacterial | constitutive (drives lacI itself) | bacterial; note: IPTG-inducible | yes | |
| lacIq promoter | bacteria |  | bacterial | constitutive, strong (drives lacI) | bacterial; note: IPTG-inducible | yes | |
| mCMV promoter | animal | mammalian | Pol II |  | bacterial | yes | |
| mEF-1α promoter | animal | mammalian | Pol II |  | eukaryotic |  | |
| minP | animal ? | mammalian ? | Pol II | minimal promoter: host not stated, usually mammalian reporters | bacterial | yes | |
| minimal CMV promoter | animal | mammalian | Pol II |  | eukaryotic |  | |
| minimal CaMV 35S promoter | plant |  | Pol II |  | bacterial | yes | |
| nmt1 P41 promoter | yeast/fungi |  | Pol II | repressed by thiamine (medium) | bacterial | yes | |
| nmt1 P81 promoter | yeast/fungi |  | Pol II | repressed by thiamine (weak) | bacterial | yes | |
| nmt1 promoter | yeast/fungi |  | Pol II | repressed by thiamine | bacterial | yes | |
| p10 promoter | animal | insect | Pol II | very late baculovirus promoter | bacterial | yes | |
| p6.9 promoter | animal | insect | Pol II | late baculovirus promoter | bacterial | yes | |
| polyhedrin promoter | animal | insect | Pol II | very late baculovirus promoter | eukaryotic |  | |
| recA (ΔLexA) promoter | bacteria |  | bacterial |  | bacterial |  | |
| rhaB promoter | bacteria |  | bacterial | rhamnose (RhaS/RhaR) | bacterial; note: rhamnose-inducible |  | |
| rpsL promoter | bacteria |  | bacterial | Cellulomonas flavigena / Xylanimonas cellulosilytica (actinobacteria), not E. coli | bacterial |  | |
| rrk1 promoter/leader | yeast/fungi |  | Pol II |  | bacterial | yes | |
| sacB promoter | bacteria |  | bacterial | sucrose | bacterial |  | |
| tac promoter | bacteria |  | bacterial | IPTG (LacI) | bacterial; note: IPTG-inducible |  | |
| tet promoter | bacteria |  | bacterial | aTc (TetR) | bacterial; note: anhydrotetracycline-inducible |  | |
| tetA promoter | bacteria |  | bacterial | aTc (TetR) | bacterial; note: anhydrotetracycline-inducible |  | |
| tetR/tetA promoters | bacteria |  | bacterial |  | bacterial; note: anhydrotetracycline-inducible |  | |
| tight TRE promoter | animal | mammalian | Pol II | doxycycline (Tet-On / Tet-Off) | bacterial; note: anhydrotetracycline-inducible | yes | |
| trc promoter | bacteria |  | bacterial | IPTG (LacI) | bacterial; note: IPTG-inducible |  | |
| trpC promoter | yeast/fungi |  | Pol II |  | bacterial | yes | |
| urg1 promoter | yeast/fungi |  | Pol II | induced by uracil | bacterial | yes | |

Today's rules judge 77 of 130 promoter names in the wrong host or the wrong polymerase. `Today is wrong?` counts only the host and the polymerase, not a missing note: `T5 promoter` and `PLtetO-1 promoter` land in the right host but lose their inducer (IPTG, aTc), and are not flagged.

## 2. Terminators and polyA signals

A unit of a host ends only at an ending of that host (a bacterial polymerase reads through polyA signals and yeast terminators; a eukaryotic one ignores bacterial terminators). Of the three phage names only `T7 terminator` stops the phage polymerase ("transcription terminator for bacteriophage T7 RNA polymerase"); `T7Te` and `T3Te` are those phages' *early* terminators, read by E. coli RNA polymerase, so today's `bacterial` is already right for them.

| pLannotate name | Type | Proposed host | Organism | Today | Your decision |
|---|---|---|---|---|---|
| ADH1 terminator | terminator | yeast/fungi |  | eukaryotic | |
| ADH2 terminator | terminator | yeast/fungi |  | bacterial ✗ | |
| AOX1 terminator | terminator | yeast/fungi |  | eukaryotic | |
| CYC1 terminator | terminator | yeast/fungi |  | eukaryotic | |
| E9 terminator | terminator | plant |  | bacterial ✗ | |
| HSP terminator | terminator | plant |  | bacterial ✗ | |
| IE1 terminator | terminator | animal | insect | bacterial ✗ | |
| LAC4 terminator | terminator | yeast/fungi |  | bacterial ✗ | |
| MAS terminator | terminator | plant |  | bacterial ✗ | |
| NOS terminator | terminator | plant |  | bacterial ✗ | |
| OCS terminator | terminator | plant |  | bacterial ✗ | |
| PGK1 terminator | terminator | yeast/fungi |  | bacterial ✗ | |
| RPR1 terminator | terminator | yeast/fungi (Pol III) |  | bacterial ✗ | |
| SUP4 terminator | terminator | yeast/fungi (Pol III) |  | bacterial ✗ | |
| T3Te terminator | terminator | bacteria (phage T3 early terminator, read by E. coli RNAP) |  | bacterial | |
| T7 terminator | terminator | phage |  | bacterial | |
| T7Te terminator | terminator | bacteria (phage T7 early terminator, read by E. coli RNAP) |  | bacterial | |
| TEF terminator | terminator | yeast/fungi |  | eukaryotic | |
| bacterial terminator | terminator | bacteria |  | bacterial | |
| fd terminator | terminator | bacteria |  | bacterial | |
| gene 7 terminator | terminator | plant |  | bacterial ✗ | |
| his operon terminator | terminator | bacteria |  | bacterial | |
| lambda t0 terminator | terminator | bacteria |  | bacterial | |
| rrnB T1 terminator | terminator | bacteria |  | bacterial | |
| rrnB T2 terminator | terminator | bacteria |  | bacterial | |
| rrnG terminator | terminator | bacteria |  | bacterial | |
| soxR terminator | terminator | bacteria |  | bacterial | |
| tbb-2 terminator | terminator | animal | worm | bacterial ✗ | |
| tonB terminator | terminator | bacteria |  | bacterial | |
| trpC terminator | terminator | yeast/fungi |  | bacterial ✗ | |
| λ tL3 terminator | terminator | bacteria |  | bacterial | |
| CaMV poly(A) signal | polyA | plant |  | always eukaryotic (any polyA ends a eukaryotic unit) | |
| EF-1α poly(A) signal | polyA | animal | mammalian | always eukaryotic (any polyA ends a eukaryotic unit) | |
| HSV TK poly(A) signal | polyA | animal | mammalian | always eukaryotic (any polyA ends a eukaryotic unit) | |
| OpIE-2 poly(A) signal | polyA | animal | insect | always eukaryotic (any polyA ends a eukaryotic unit) | |
| PGK poly(A) signal | polyA | animal | mammalian | always eukaryotic (any polyA ends a eukaryotic unit) | |
| SV40 poly(A) signal | polyA | animal | mammalian | always eukaryotic (any polyA ends a eukaryotic unit) | |
| bGH poly(A) signal | polyA | animal | mammalian | always eukaryotic (any polyA ends a eukaryotic unit) | |
| hGH poly(A) signal | polyA | animal | mammalian | always eukaryotic (any polyA ends a eukaryotic unit) | |
| hsp70 poly(A) | polyA | animal | insect | always eukaryotic (any polyA ends a eukaryotic unit) | |
| poly(A) signal | polyA | animal (synthetic) | mammalian (synthetic) | always eukaryotic (any polyA ends a eukaryotic unit) | |
| β-globin poly(A) | polyA | animal | mammalian | always eukaryotic (any polyA ends a eukaryotic unit) | |
| β-globin poly(A) signal | polyA | animal | mammalian | always eukaryotic (any polyA ends a eukaryotic unit) | |

## 3. Replication origins (type rep_origin in pLannotate)

| pLannotate name | Proposed name | Replicates in | Incompatibility group | Copies | Note | Today | Today is wrong? | Your decision |
|---|---|---|---|---|---|---|---|---|
| 2μ ori | 2µ | yeast |  | ~40 |  | 2µ |  | |
| AMA1 | AMA1 | Aspergillus |  |  | autonomous replication in Aspergillus | not recognised | yes | |
| ARS1 | ARS / CEN | yeast |  | 1-2 | ARS1 alone is not a centromere | ARS / CEN |  | |
| CloDF13 ori | CloDF13 (CDF) | E. coli | CloDF13 | 20-40 ? | pCDF Duet vectors | pMB1 / ColE1 | yes | |
| ColA ori | ColA | E. coli | ColA | 20-40 ? | pCOLA Duet vectors | pMB1 / ColE1 | yes | |
| M13 ori | f1 / M13 phage origin | phage |  |  | same | f1 / M13 |  | |
| N15 ori | N15 (linear prophage) | E. coli | N15 |  | linear plasmid vectors | pMB1 / ColE1 | yes | |
| R6K γ ori | R6K γ | E. coli (pir+) | R6K | 15-20 | needs the π initiator protein (the *pir* gene) | R6K |  | |
| RSF ori | RSF1030 | E. coli | RSF1030 ? | 100 ? | pRSF Duet vectors; not the broad-host-range RSF1010 | pMB1 / ColE1 | yes | |
| RSF1010 oriV | RSF1010 (IncQ) | broad host range | IncQ | 10-12 | needs RepA, RepB, RepC | RK2 (IncP) | yes | |
| SV40 ori | SV40 ori | mammalian |  |  | needs SV40 large T (COS-7, HEK293T) | SV40 ori |  | |
| ars1 | ars1 (S. pombe) | fission yeast |  |  |  | ARS / CEN |  | |
| f1 ori | f1 / M13 phage origin | phage |  |  | single-stranded DNA with a helper phage | f1 / M13 |  | |
| mini-oriP | EBV oriP (truncated) | mammalian |  |  | needs EBNA1 | EBV oriP |  | |
| ori | pUC-type (ColE1 / pMB1) | E. coli | ColE1 | high copy |  | pMB1 / ColE1 |  | |
| ori2 | F plasmid ori2 (also called oriS) | E. coli | IncF | 1 | secondary F origin (pLannotate's own wording; much of the literature calls ori2 the primary mini-F origin and oriS the secondary one) | not recognised | yes | |
| oriP | EBV oriP | mammalian |  |  | needs EBNA1 | EBV oriP |  | |
| oriV | F oriV or RK2 oriV (two pLannotate entries share this name) | E. coli / broad host range | IncF or IncP | 1 or 4-7 | the name cannot tell: pLannotate describes one as the F plasmid origin, the other as the incP origin | RK2 (IncP) | ambiguous | |
| p15A ori | p15A | E. coli | p15A | 10-12 | compatible with ColE1-type | p15A |  | |
| pBBR1 oriV | pBBR1 | broad host range | pBBR1 | ~30 | needs Rep | RK2 (IncP) | yes | |
| pRO1600 oriV | pRO1600 | broad host range (from Pseudomonas aeruginosa) | pRO1600 ? |  | needs its rep gene | RK2 (IncP) | yes | |
| pSC101 ori | pSC101 | E. coli | pSC101 | ~5 | needs Rep101 | pSC101 |  | |
| pSa ori | pSa (IncW) | broad host range ? | IncW ? |  | needs RepA | pMB1 / ColE1 | yes | |
| pVS1 oriV | pVS1 | Pseudomonas / Agrobacterium ? | pVS1 ? |  | needs its rep gene | RK2 (IncP) | yes | |

11 of 24 origin names are named wrongly or not recognised today. The oriT entries (origin of transfer) are not replication origins and stay out: three rows under two names, `RSF1010 oriT` and `oriT`, the latter ambiguous in the same way as `oriV` (one row is the F plasmid's, the other incP's).

## 4. Selection genes (what counts as one)

Recognised by: the pLannotate / library name below (or its aliases: bla, cat, aph, nptII, aadA, hph, pac, bsd, ble, kanMX...), the file's own label or gene, or the start of its product ("beta-lactamase", "aminoglycoside phosphotransferase", "chloramphenicol acetyltransferase"...), or the sequence match to one of these. Nothing else is read: a note, a drug's name or the word "resistance" never makes a selection gene, so an unusual resistance gene needs its label or product to name it. Auxotrophy genes count only when yeast is an expression host of the plasmid.

| Name | Selects with | Selects in | Your decision |
|---|---|---|---|
| AmpR | ampicillin, carbenicillin | bacteria | |
| KanR | kanamycin | bacteria | |
| NeoR/KanR | neomycin, kanamycin, G418 | bacteria, mammalian, plant, yeast | |
| CmR | chloramphenicol | bacteria | |
| TcR | tetracycline (tetA efflux) | bacteria | |
| SmR | spectinomycin, streptomycin | bacteria | |
| GmR | gentamicin | bacteria | |
| TpR | trimethoprim | bacteria | |
| ApmR | apramycin | bacteria | |
| BSD | blasticidin | mammalian (bacteria ?) | |
| BleoR | bleomycin, phleomycin, zeocin | bacteria, mammalian, yeast ? | |
| HygR | hygromycin B | mammalian, yeast, bacteria ? | |
| PuroR | puromycin | mammalian | |
| BlpR | bialaphos, phosphinothricin | plant | |
| NrsR | nourseothricin | yeast/fungi | |
| AurR | aureobasidin A | yeast/fungi | |
| aur1-R | aureobasidin A | yeast/fungi | |
| aurA-R | aureobasidin A | yeast/fungi | |
| kanMX | G418 (yeast cassette) | yeast | |
| hphMX6 | hygromycin (yeast cassette) | yeast | |
| natMX6 | nourseothricin (yeast cassette) | yeast | |
| bleMX6 | phleomycin (yeast cassette) | yeast | |
| patMX4 | bialaphos (yeast cassette) | yeast | |
| (product "pyrithiamine..." only: the E. coli gene ptrA is protease III) | pyrithiamine | Aspergillus | |
| URA3 | uracil auxotrophy | yeast | |
| LEU2 | leucine auxotrophy | yeast | |
| HIS3 | histidine auxotrophy | yeast | |
| TRP1 | tryptophan auxotrophy | yeast | |
| ADE2 | adenine auxotrophy | yeast | |
| LYS2 | lysine auxotrophy | yeast | |
| ARG4 | arginine auxotrophy | yeast | |
| PpADE2 | adenine auxotrophy | Pichia | |
| PpHIS4 | histidine auxotrophy | Pichia | |
| PpTRP2 | tryptophan auxotrophy | Pichia | |
| S. pombe his3 | histidine auxotrophy | fission yeast | |
| S. pombe his5 | histidine auxotrophy | fission yeast | |
| S. pombe ura4 | uracil auxotrophy | fission yeast | |

Seen in pLannotate's database and **not** counted: TetR (a repressor: "TetR binds to the tetracycline operator tetO to inhibit transcription"), mEos4a / mEos4b ("fixation-resistant"), Peredox, SacB (negative selection: sucrose), HSV TK (negative selection: ganciclovir), DHFR / ecDHFR (methotrexate / trimethoprim selection or a destabilisation domain: your call), vermilion (a Drosophila eye-colour marker: your call).

## 5. Elements for polycistronic and fusion rules

| pLannotate name | pLannotate type | Role in the rule | Your decision |
|---|---|---|---|
| IRES | misc_feature | lets the next CDS start on the same mRNA | |
| IRES2 | misc_feature | same | |
| FMDV IRES | misc_feature | same | |
| T2A | CDS | joins two CDSs in frame; no stop between them; not itself judged as a gene | |
| P2A | CDS | same | |
| E2A | CDS | same | |
| F2A | CDS | same | |

(pLannotate's `IRES` and `IRES2` are both the EMCV IRES; there is no entry named "EMCV IRES", so that label alone is matched by label.)

## 6. Inducer notes (what REGULATED becomes)

The `Needs / regulation` column of section 1 is the whole replacement: a promoter's note comes from the table, not from a pattern on its label, and the note names the regulator gene when the plasmid carries it (as today). Constitutive promoters (lacI, lacIq) get no inducer note.
