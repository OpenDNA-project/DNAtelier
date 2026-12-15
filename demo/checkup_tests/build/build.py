"""Builds three flawed plasmids from real pLannotate (snapgene database) parts, and the answer key of what is planted."""
import json, sys, textwrap
from pathlib import Path
from Bio.Seq import Seq

HERE = Path(__file__).parent  # run: python build.py OUTPUT_FOLDER (needs biopython)
OUT = Path(sys.argv[1])
P = {k: v.upper() for k, v in (l.strip().split("|") for l in (HERE / "allparts.txt").open() if l.strip())}
rc = lambda s: str(Seq(s).reverse_complement())
LINK = "GAATTCGAGCTCGGTACCCGGGGATCCTCTAGAGTCGACCTGCAGGCATGCAAGCTT"   # the pUC19 multiple cloning site, used as neutral spacer


class Plasmid:
    def __init__(self, name):
        self.name, self.seq, self.feats, self.key = name, "", [], []

    def add(self, part, label=None, kind=None, strand=1, seq=None, note=None, feature=True):
        """Append `part` (a pLannotate database entry, or `seq` for a modified copy) and annotate it."""
        s = seq if seq is not None else P[part]
        a = len(self.seq)
        self.seq += s if strand > 0 else rc(s)
        if feature:
            self.feats.append(dict(kind=kind, label=label or part, start=a, end=len(self.seq), strand=strand,
                                   note=note or f"pLannotate (snapgene database): {part}" + ("" if seq is None else ", modified here")))

    def raw(self, s):
        self.seq += s

    def plant(self, where, error, expect, caught):
        """Answer key: `where` (a CDS or element label), what is wrong, what a perfect checkup would say, and whether this
        tool is expected to catch it (the real outcome is filled in by run_checks.py)."""
        self.key.append(dict(where=where, error=error, expect=expect, tool_should_catch=caught))

    def flip_from(self, a):
        """Reverse-complement everything added since base `a`: the same cassette on the other strand."""
        L = len(self.seq)
        self.seq = self.seq[:a] + rc(self.seq[a:])
        for f in self.feats:
            if f["start"] >= a:
                f["start"], f["end"], f["strand"] = a + L - f["end"], a + L - f["start"], -f["strand"]

    def rotate(self, k):
        """Move the origin of numbering k bases along (features that cross it become joins)."""
        L = len(self.seq)
        self.seq = self.seq[k:] + self.seq[:k]
        for f in self.feats:
            f["start"] -= k
            f["end"] -= k
            if f["end"] <= 0:
                f["start"] += L
                f["end"] += L

    def genbank(self):
        L = len(self.seq)
        out = [f"LOCUS       {self.name:<16}{L:>11} bp    DNA     circular SYN 15-DEC-2026",
               f"DEFINITION  {self.name}: test plasmid with planted design errors (built from pLannotate snapgene-database parts).",
               "FEATURES             Location/Qualifiers"]
        for f in sorted(self.feats, key=lambda f: f["start"] % L):
            s, e = f["start"], f["end"]
            if s < 0:   # starts before position 1: wraps
                loc = f"join({s + L + 1}..{L},1..{e})"
            elif e > L:
                loc = f"join({s + 1}..{L},1..{e - L})"
            else:
                loc = f"{s + 1}..{e}"
            if f["strand"] < 0:
                loc = f"complement({loc})"
            out.append(f"     {f['kind']:<16}{loc}")
            out.append(f'                     /label="{f["label"]}"')
            out.append(f'                     /note="{f["note"]}"')
        out.append("ORIGIN")
        s = self.seq.lower()
        for i in range(0, L, 60):
            out.append(f"{i + 1:>9} " + " ".join(s[i + j:i + j + 10] for j in range(0, 60, 10) if s[i + j:i + j + 10]))
        out.append("//")
        return "\n".join(out) + "\n"


def mut(seq, pos, new):
    return seq[:pos] + new + seq[pos + len(new):]


def find_codon(gene, motif_aa):
    """Index (in bases) of the first codon of the protein motif `motif_aa` in `gene`."""
    prot = str(Seq(gene).translate())
    return prot.index(motif_aa) * 3


def compensated_frameshift(gene, start=60):
    """Delete one base near `start`, insert one a few codons later: the codons between are read in another frame. Choose the
    pair whose shifted stretch holds no stop codon, so a stop-codon scan cannot see it (the length stays a multiple of 3)."""
    for i in range(start, len(gene) - 90):
        for gap in range(14, 36):
            j = i + gap
            mutant = gene[:i] + gene[i + 1:j] + "G" + gene[j:]
            if len(mutant) != len(gene):
                continue
            shifted = mutant[(i // 3) * 3:(j // 3 + 1) * 3 + 3]
            codons = [shifted[k:k + 3] for k in range(0, len(shifted) - 2, 3)]
            if not any(c in ("TAA", "TAG", "TGA") for c in codons) and str(Seq(mutant).translate()).count("*") == 1:
                return mutant, i, j
    raise SystemExit("no compensated frameshift found")


RBS = "AAAGAGGAGAAA"      # pLannotate's RBS entry
SPACER = "ATACAT"         # between the RBS and the ATG (pET-like)

# =====================================================================================================================
# 1. a bacterial expression plasmid
# =====================================================================================================================
A = Plasmid("pTEST1_bacterial")
A.add("lacI_promoter", "lacI promoter", "promoter")
A.add("lacI", "lacI", "CDS")
A.add("rrnB_T1_terminator", "rrnB T1 terminator", "terminator")
A.raw(LINK[:20])
# C2: T7 cassette whose EGFP lost one base: the frame is lost
egfp = P["EGFP"]
egfp_fs = egfp[:300] + egfp[301:]
A.add("T7_promoter", "T7 promoter", "promoter")
A.add("lac_operator", "lac operator", "protein_bind")
A.raw("G")
A.add("RBS", "RBS", "RBS")
A.raw(SPACER)
A.add("EGFP", "EGFP", "CDS", seq=egfp_fs)
A.add("T7_terminator", "T7 terminator", "terminator")
A.plant("EGFP", "one base deleted at codon 101 (frameshift, annotated over the whole gene)", "Not expressed / truncated protein", True)
A.raw(LINK[20:40])
# C3: terminator between the promoter and the CDS
A.add("trc_promoter", "trc promoter", "promoter")
A.add("RBS", "RBS", "RBS")
A.add("rrnB_T1_terminator", "rrnB T1 terminator", "terminator")
A.raw(LINK[40:44])
A.add("RBS", "RBS", "RBS")
A.raw(SPACER)
A.add("mCherry", "mCherry", "CDS")
A.add("rrnB_T2_terminator", "rrnB T2 terminator", "terminator")
A.plant("mCherry", "rrnB T1 terminator sits between trc promoter and the CDS", "Not expressed (stopped by the terminator)", True)
A.raw(LINK[44:])
# C4: start codon destroyed
tetr = "ATA" + P["TetR"][3:]
A.add("tet_promoter", "tet promoter", "promoter")
A.add("RBS", "RBS", "RBS")
A.raw(SPACER)
A.add("TetR", "TetR", "CDS", seq=tetr)
A.add("lambda_t0_terminator", "lambda t0 terminator", "terminator")
A.plant("TetR", "start codon ATG changed to ATA", "Unlikely / not translated (no start codon)", True)
# C5: CmR on the wrong strand for its promoter
A.add("cat_promoter", "cat promoter", "promoter")
A.raw("GGATCC")
A.add("CmR", "CmR", "CDS", strand=-1)
A.add("rrnB_T1_terminator", "rrnB T1 terminator", "terminator")
A.plant("CmR", "gene inserted backwards: the cat promoter points the other way", "Not expressed (no promoter on its strand)", True)
A.raw("GCATGCGGTAC")
# C6: RBS 45 bp before the start codon (too far)
A.add("araBAD_promoter", "araBAD promoter", "promoter")
A.add("RBS", "RBS", "RBS")
A.raw("CACAACCACAACACCAACACAACCACAACACCAACACAACCACAAC"[:45])
A.add("KanR", "KanR", "CDS")
A.add("rrnB_T2_terminator", "rrnB T2 terminator", "terminator")
A.plant("KanR", "RBS 45 bp before the start codon instead of 5-10", "Unlikely (RBS too far)", True)
A.raw("GGTACCGAG")
# C7: a dead promoter that is still annotated
dead = P["trc_promoter"].replace("TTGACA", "CCCGGG").replace("TATAAT", "GCGCGC")
A.add("trc_promoter", "trc promoter", "promoter", seq=dead, note="pLannotate (snapgene database): trc_promoter, -35 and -10 boxes destroyed here")
A.add("RBS", "RBS", "RBS")
A.raw(SPACER)
A.add("araC", "araC", "CDS")
A.add("rrnB_T2_terminator", "rrnB T2 terminator", "terminator")
A.plant("trc promoter (dead)", "-35 TTGACA and -10 TATAAT replaced; the feature is still called promoter", "Not expressed (no working promoter)", False)
A.raw("GGTACCGAG")
# the two selection markers (AmpR with its catalytic serine mutated)
amp = P["AmpR"]
i = find_codon(amp, "STFK")
amp_dead = amp[:i] + "GCC" + amp[i + 3:]
A.add("AmpR_promoter_(3)", "AmpR promoter", "promoter")
A.add("AmpR", "AmpR", "CDS", seq=amp_dead, note="pLannotate (snapgene database): AmpR, Ser70 changed to Ala here")
A.plant("AmpR", "Ser70 -> Ala in the active site (the protein is made but does nothing)", "Expressed (a protein-level error nobody can see from DNA design)", False)
A.plant("AmpR + KanR + CmR", "three antibiotic resistance genes on one plasmid", "a warning: several selection markers", False)
A.add("ori", "ori", "rep_origin")

# =====================================================================================================================
# 2. a mammalian expression plasmid
# =====================================================================================================================
B = Plasmid("pTEST2_mammalian")
B.raw(LINK[:12])
B.add("CMV_enhancer", "CMV enhancer", "enhancer")
B.add("CMV_promoter", "CMV promoter", "promoter")
B.raw("GGTACCGGATCC")
B.add("Kozak_sequence", "Kozak sequence", "misc_feature", seq="GCCACC")
B.add("EGFP", "EGFP", "CDS", seq="ATGG" + P["EGFP"][4:])
B.add("bGH_poly(A)_signal", "bGH poly(A) signal", "polyA_signal")
B.raw(LINK[12:24])
# (the no-polyA cassette comes last, on the other strand: a polyA anywhere downstream on the same strand would end it)
# C3: weak Kozak
B.add("SV40_promoter", "SV40 promoter", "promoter")
B.raw("GGATCTTT")
B.add("NeoR___KanR", "NeoR/KanR", "CDS", seq="ATGC" + P["NeoR___KanR"][4:])
B.add("SV40_poly(A)_signal", "SV40 poly(A) signal", "polyA_signal")
B.plant("NeoR/KanR", "T at -3 and C at +4: a weak Kozak context", "Likely (weak Kozak)", True)
B.raw(LINK[36:48])
B.raw(LINK[48:])
# C5: two genes on one eukaryotic mRNA, no IRES or 2A: only the first is translated
B.add("CMV_promoter", "CMV promoter", "promoter")
B.raw("GGATCC")
B.add("Kozak_sequence", "Kozak sequence", "misc_feature", seq="GCCACC")
B.add("mCherry", "mCherry", "CDS", seq="ATGG" + P["mCherry"][4:])
B.raw("GCTAGC" + "GCCACC")
B.add("NeoR___KanR", "NeoR/KanR", "CDS", seq="ATGG" + P["NeoR___KanR"][4:])
B.add("SV40_poly(A)_signal", "SV40 poly(A) signal", "polyA_signal")
B.plant("NeoR/KanR (after mCherry)", "second gene on a eukaryotic mRNA with no IRES / 2A: not translated", "Not expressed in mammalian cells", False)
# C6: an upstream ATG in another frame
B.raw(LINK[:10])
B.add("CMV_promoter", "CMV promoter", "promoter")
B.raw("GGATCCATGCCTAAGCTTGCC")
B.add("EGFP", "EGFP", "CDS", seq="ATGG" + P["EGFP"][4:])
B.add("bGH_poly(A)_signal", "bGH poly(A) signal", "polyA_signal")
B.plant("EGFP (uATG)", "an ATG in the 5' UTR (ATGCCTAAGCTTGCC) opens an upstream ORF in another frame, overlapping EGFP", "Likely/Unlikely (uORF)", False)
B.raw(LINK[10:20])
B.add("SV40_ori", "SV40 ori", "rep_origin")
a = len(B.seq)
B.add("CMV_promoter", "CMV promoter", "promoter")
B.raw("GGATCC")
B.add("Kozak_sequence", "Kozak sequence", "misc_feature", seq="GCCACC")
B.add("mCherry", "mCherry (no polyA)", "CDS", seq="ATGG" + P["mCherry"][4:])
B.flip_from(a)
B.plant("mCherry (no polyA)", "CMV cassette on the minus strand with no polyA signal after it", "Unlikely (no polyA: the mRNA is not polyadenylated)", True)
# bacterial part: correct controls
B.add("AmpR_promoter_(3)", "AmpR promoter", "promoter")
B.add("AmpR", "AmpR", "CDS")
B.add("ori", "ori", "rep_origin")

# =====================================================================================================================
# 3. a plasmid with origin problems, a gene across position 1 and a frame trap
# =====================================================================================================================
C = Plasmid("pTEST3_origins")
C.add("araBAD_promoter", "araBAD promoter", "promoter")
C.add("RBS", "RBS", "RBS")
C.raw(SPACER)
C.add("EGFP", "EGFP", "CDS")
C.plant("EGFP", "araBAD promoter without araC on the plasmid", "Expressed, with a note that the host must provide araC", True)
C.raw("GGTACC")                     # no terminator: the unit runs on
# a terminator that is not one
C.add("T7_terminator", "T7 terminator", "terminator", seq="AGCTTTAAATATTTAAAGCATTAATTTAATAATTTTAAAGAACATAATA", note="an AT-rich stretch annotated as terminator (no hairpin)")
C.plant("terminator (AT-rich)", "annotated terminator without a hairpin: rho-dependent at best", "warning: not an intrinsic terminator", True)
C.raw(LINK[:30])
# mCherry with a compensated frameshift
mc, fi, fj = compensated_frameshift(P["mCherry"])
C.add("tet_promoter", "tet promoter", "promoter")
C.add("RBS", "RBS", "RBS")
C.raw(SPACER)
C.add("mCherry", "mCherry", "CDS", seq=mc, note=f"pLannotate (snapgene database): mCherry, base {fi + 1} deleted and a G inserted at {fj + 1}: the codons between are read in another frame")
C.add("lambda_t0_terminator", "lambda t0 terminator", "terminator")
C.plant("mCherry", f"1-base deletion at {fi + 1} compensated by an insertion at {fj + 1}: a few wrong amino acids, no stop", "Expressed, but with a wrong stretch of protein", False)
C.raw(LINK[30:])
# RBS annotated on the wrong strand
C.add("lac_UV5_promoter", "lac UV5 promoter", "promoter")
C.add("RBS", "RBS", "RBS", strand=-1)
C.raw(SPACER)
C.add("CmR", "CmR", "CDS")
C.add("rrnB_T1_terminator", "rrnB T1 terminator", "terminator")
C.plant("CmR", "RBS annotated on the opposite strand (the sequence is also the wrong way round)", "Unlikely (no RBS)", True)
C.raw("GCATGC")
# origins: two ColE1-type origins and a p15A
C.add("ori", "ori", "rep_origin")
C.raw("GGTACC")
C.add("ori", "pMB1 ori", "rep_origin", note="a second ColE1-type origin pasted in")
C.add("p15A_ori", "p15A ori", "rep_origin")
C.plant("ori + pMB1 ori + p15A ori", "two ColE1-type origins (and a p15A one)", "warning: incompatible origins", True)
C.plant("whole plasmid", "no antibiotic resistance gene at all", "warning: no selection marker", False)
# a CDS across position 1 (cat promoter -> CmR) then the file is rotated
C.raw("GCATGCGGTAC")
C.add("cat_promoter", "cat promoter", "promoter")
C.add("RBS", "RBS", "RBS")
C.raw(SPACER)
C.add("CmR", "CmR (across the origin)", "CDS")
C.add("rrnB_T2_terminator", "rrnB T2 terminator", "terminator")
C.plant("CmR (across the origin)", "control: a correct gene across position 1", "Expressed", True)
C.rotate(len(C.seq) - 400)

for p, fname in ((A, "pTEST1_bacterial.gb"), (B, "pTEST2_mammalian.gb"), (C, "pTEST3_origins.gb")):
    (OUT / fname).write_text(p.genbank(), encoding="utf-8", newline="\n")
    print(fname, len(p.seq), "bp", len(p.feats), "features")
(OUT / "answer_key.json").write_text(json.dumps({p.name: p.key for p in (A, B, C)}, indent=1), encoding="utf-8")
