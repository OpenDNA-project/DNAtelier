"""Primer melting temperature (SantaLucia, against Biopython) and hairpin / dimer energies."""

import math
import random
from itertools import product
from pathlib import Path
import pytest
from Bio.SeqUtils import MeltingTemp as mt

ROOT = Path(__file__).resolve().parents[2]

import opendna_core as core
from opendna_core import tm, tm_range

COMP = str.maketrans("ACGTacgt", "TGCAtgca")


def rc(s):
    return s.translate(COMP)[::-1]


def rand_dna(rng, n, alphabet="ACGT"):
    return "".join(rng.choice(alphabet) for _ in range(n))

# ---- Tm ------------------------------------------------------------------------------------------------------------------

# SantaLucia 1998 "unified" nearest-neighbour parameters (Table 1 of the paper): dH kcal/mol, dS cal/(K mol), copied here from
# the paper so the hand calculation below shares no code with the Rust one.
SL98 = {"AA": (-7.9, -22.2), "TT": (-7.9, -22.2), "AT": (-7.2, -20.4), "TA": (-7.2, -21.3), "CA": (-8.5, -22.7), "TG": (-8.5, -22.7),
        "GT": (-8.4, -22.4), "AC": (-8.4, -22.4), "CT": (-7.8, -21.0), "AG": (-7.8, -21.0), "GA": (-8.2, -22.2), "TC": (-8.2, -22.2),
        "CG": (-10.6, -27.2), "GC": (-9.8, -24.4), "GG": (-8.0, -19.9), "CC": (-8.0, -19.9)}
SL98_INIT = {"GC": (0.1, -2.8), "AT": (2.3, 4.1)}   # initiation, per duplex end


def tm_by_hand_1m_nacl(seq, primer_nm):
    """Tm (C) at 1 M NaCl straight from the SantaLucia 1998 formula: dH / (dS + R ln(CT / 4)), CT / 4 for a non-self-complementary
    strand (no salt correction at 1 M: that is the reference condition of the parameters)."""
    dh = ds = 0.0
    for end in (seq[0], seq[-1]):
        h, s = SL98_INIT["AT" if end in "AT" else "GC"]
        dh, ds = dh + h, ds + s
    for pair in zip(seq, seq[1:]):
        h, s = SL98["".join(pair)]
        dh, ds = dh + h, ds + s
    return dh * 1000 / (ds + 1.987 * math.log(primer_nm * 1e-9 / 4)) - 273.15

# Three well-known primers (M13 forward, lac promoter primer, T7 promoter primer).
LITERATURE_PRIMERS = ["GTAAAACGACGGCCAGT", "AGCGGATAACAATTTCACACAGGA", "TAATACGACTCACTATAGGG"]


def biopython_tm(seq, na, mg, dntp, primer_nm):
    # dnac1 = dnac2 = C/2 makes Biopython use C/4, Primer3's convention for our formula.
    return mt.Tm_NN(seq, nn_table=mt.DNA_NN3, saltcorr=5, Na=na, Mg=mg, dNTPs=dntp,
                    dnac1=primer_nm / 2, dnac2=primer_nm / 2)


def test_06_01_melting_temperature_matches_santalucia_and_biopython():
    """Tm: three known primers against the SantaLucia 1998 formula and Biopython; random primers under several salt
    conditions and self-complementary primers against Biopython; the direction of length, GC, salt, Mg, dNTP and primer
    concentration; the Tm range of a degenerate primer brackets every expanded oligo."""
    # --- tm three known primers against the santalucia 1998 formula and biopython ---
    for seq in LITERATURE_PRIMERS:
        hand = tm_by_hand_1m_nacl(seq, 250)
        ours = core.tm(seq, na_mm=1000, mg_mm=0, dntp_mm=0, primer_nm=250)
        assert ours == pytest.approx(hand, abs=0.5), seq
        assert ours == pytest.approx(hand, abs=1e-6), seq   # same formula: in fact equal to rounding
        # Biopython with no salt correction and the same concentrations (dnac1 = dnac2 = C / 2 gives C / 4)
        bio = mt.Tm_NN(seq, nn_table=mt.DNA_NN3, saltcorr=0, Na=1000, dnac1=125, dnac2=125)
        assert ours == pytest.approx(bio, abs=0.5), seq
        # The same primer at the default PCR conditions is a few degrees lower and in the usual 45-70 C range.
        assert 45 < core.tm(seq) < 70
    # --- tm rises with length and gc ---
    rng = random.Random(3)
    base = rand_dna(rng, 40)
    tms = [core.tm(base[:n]) for n in range(10, 41)]
    assert all(b > a for a, b in zip(tms, tms[1:])), "each added base raises Tm (random seq, nearest-neighbour terms all negative dH)"
    # Same length, more G/C: AT-only < mixed < GC-only
    at, mixed, gc = "ATTATAATTATAATATTAAT" * 1, "ATGCATGCATGCATGCATGC", "GCGCCGGCGCCGGCGCCGGC"
    assert core.tm(at) < core.tm(mixed) < core.tm(gc)
    # Case does not matter, U reads as T
    assert core.tm("acgtacgtacgtacgt") == core.tm("ACGTACGTACGTACGT")
    assert core.tm("ACGUACGUACGUACGU") == core.tm("ACGTACGTACGTACGT")
    # --- tm salt magnesium dntp and primer concentration directions ---
    seq = "AGCGGATAACAATTTCACACAGGA"
    base = core.tm(seq, na_mm=50, mg_mm=1.5, dntp_mm=0.6, primer_nm=50)
    assert core.tm(seq, na_mm=100, mg_mm=1.5, dntp_mm=0.6, primer_nm=50) > base       # more Na+ stabilises
    assert core.tm(seq, na_mm=20, mg_mm=1.5, dntp_mm=0.6, primer_nm=50) < base
    assert core.tm(seq, na_mm=50, mg_mm=3.0, dntp_mm=0.6, primer_nm=50) > base         # more Mg2+ stabilises
    assert core.tm(seq, na_mm=50, mg_mm=1.5, dntp_mm=1.0, primer_nm=50) < base         # dNTPs bind Mg2+: less free Mg2+, lower Tm
    assert core.tm(seq, na_mm=50, mg_mm=1.5, dntp_mm=0.6, primer_nm=500) > base        # more primer: higher Tm
    # With dNTPs >= Mg2+ there is no free Mg2+ to correct for, so it is the same as none at all.
    assert core.tm(seq, na_mm=50, mg_mm=0.5, dntp_mm=0.6) == core.tm(seq, na_mm=50, mg_mm=0, dntp_mm=0)
    # --- random primers under several conditions against Biopython; non-bases give None ---
    for conditions in [(50, 1.5, 0.6, 50), (50, 0, 0, 250), (100, 2, 0.8, 500)]:
        rng = random.Random(1)
        for _ in range(200):
            seq = "".join(rng.choice("ACGT") for _ in range(rng.randint(12, 40)))
            if seq == seq[::-1].translate(str.maketrans("ACGT", "TGCA")):
                continue  # palindromes: Biopython and Primer3 use different concentrations
            assert tm(seq, *conditions) == pytest.approx(biopython_tm(seq, *conditions), abs=0.01), (conditions, seq)
    assert tm("ACGTNACGT") is None
    # --- self-complementary primers: whole concentration and the symmetry term, as Biopython's selfcomp mode ---
    palindromes = ["GAATTCGAATTC", "ACGTACGTACGT", "GGATCCGGATCC", "CGCGAATTCGCG", "AAGCTTAAGCTT", "GCGGCCGCGCGGCCGC"]
    for seq in palindromes:
        assert seq == seq[::-1].translate(str.maketrans("ACGT", "TGCA")), seq
        for na, mg, dntp, primer_nm in [(50, 1.5, 0.6, 50), (50, 0, 0, 250), (100, 2, 0.8, 500)]:
            expected = mt.Tm_NN(seq, nn_table=mt.DNA_NN3, saltcorr=5, Na=na, Mg=mg, dNTPs=dntp, dnac1=primer_nm, dnac2=0,
                                selfcomp=True)
            assert tm(seq, na, mg, dntp, primer_nm) == pytest.approx(expected, abs=0.01), (seq, na, mg, dntp, primer_nm)
            # ... and visibly different from the non-self-complementary formula, so the branch matters
            assert abs(expected - biopython_tm(seq, na, mg, dntp, primer_nm)) > 1, seq
    # --- a degenerate primer: tm_range brackets the Tm of every expanded oligo ---
    degenerate = "AGCGGRTAACAATYTCACACNGGA"
    codes = dict(R="AG", Y="CT", N="ACGT")
    oligos = ["".join(p) for p in product(*[codes.get(c, c) for c in degenerate])]
    tms = [tm(o) for o in oligos]
    lo, hi = tm_range(degenerate)
    assert len(oligos) == 16
    assert lo == pytest.approx(min(tms), abs=1e-6) and hi == pytest.approx(max(tms), abs=1e-6)
    assert lo < hi
    assert tm(degenerate) is None, "tm itself stays for one plain oligo"
    plain = "AGCGGATAACAATTTCACACAGGA"
    assert tm_range(plain) == pytest.approx((tm(plain), tm(plain)))
    assert tm_range("ACGTX") is None


# ---- hairpins and dimers -------------------------------------------------------------------------------------------------


def test_06_02_hairpins_and_dimers():
    """Hairpin and self-dimer of palindromes, none for poly-A or too-short primers; energy signs, symmetry and ordering
    (stem length, GC, loop size, 3' end, salt)."""
    # --- hairpin and self dimer of palindromes and none for poly a ---
    # GGATCC is its own reverse complement: stem GGATCC, loop TTTT, stem GGATCC.
    hp_any, hp_3p = core.hairpin("GGATCCTTTTGGATCC")
    assert hp_any < -1 and hp_3p == hp_any, "the stem includes the 3' end here"
    # A palindromic primer pairs with a copy of itself.
    pal = "GAATTCGAATTC"
    any_dg, three_dg = core.dimer(pal, pal)
    assert any_dg < -5 and three_dg == any_dg
    # Poly-A pairs with nothing; neither does a primer that is too short for a stem.
    assert core.hairpin("A" * 20) == (0.0, 0.0)
    assert core.dimer("A" * 20, "A" * 20) == (0.0, 0.0)
    assert core.hairpin("AC") == (0.0, 0.0) and core.hairpin("") == (0.0, 0.0)
    assert core.dimer("", "ACGT") == (0.0, 0.0)
    # --- dimer and hairpin energy signs and ordering ---
    rng = random.Random(5)
    for _ in range(300):
        a, b = rand_dna(rng, rng.randint(8, 30)), rand_dna(rng, rng.randint(8, 30))
        for any_dg, three_dg in (core.dimer(a, b), core.hairpin(a)):
            assert any_dg <= 0.0 and three_dg <= 0.0          # stable pairing has a negative dG, none is exactly 0
            assert any_dg <= three_dg                         # the best of all dimers is at least as good as the best 3'-end one
        assert core.dimer(a, b) == pytest.approx(core.dimer(b, a))   # the pair is symmetric
    # A longer perfectly paired stretch is more stable than a shorter one; GC pairs more than AT.
    p = "AGCGGATAACAATTTCACACAGGA"
    assert core.dimer(p, rc(p))[0] < core.dimer(p[:12], rc(p[:12]))[0] < core.dimer(p[:8], rc(p[:8]))[0] < 0
    assert core.dimer("GCGCGCGC", rc("GCGCGCGC"))[0] < core.dimer("ATATATAT", rc("ATATATAT"))[0]
    # Same stem, longer loop: less stable (loop term grows with its size); more GC in the stem: more stable
    short_loop, long_loop = core.hairpin("GCGCGCTTTTGCGCGC")[0], core.hairpin("GCGCGC" + "T" * 12 + "GCGCGC")[0]
    assert short_loop < long_loop < 0
    assert core.hairpin("GCGCGCTTTTGCGCGC")[0] < core.hairpin("ATATATTTTTATATAT")[0]
    # A hairpin away from the 3' end does not count as a 3' hairpin
    inner = core.hairpin("GCGCGCTTTTGCGCGC" + "A" * 10)
    assert inner[0] < -3 and inner[1] == 0.0
    # More salt: more stable (more negative)
    assert core.hairpin("GCGCGCTTTTGCGCGC", na_mm=200)[0] < core.hairpin("GCGCGCTTTTGCGCGC", na_mm=20)[0]
    assert core.dimer(pal := "GAATTCGAATTC", pal, na_mm=200)[0] < core.dimer(pal, pal, na_mm=20)[0]
    # --- pinned energies of the full model (ported from Primer3 thal; the two hand calculations from its tables are the Rust test
    # `hairpin_and_dimer_energies_by_hand_from_the_primer3_tables`, the comparison with primer3-py is in test_primer_design) ---
    salt = dict(mg_mm=0, dntp_mm=0)
    assert core.dimer("GCGCGCGC", "GCGCGCGC", na_mm=1000, **salt) == pytest.approx((-13.05007, -13.05007), abs=1e-4)
    assert core.hairpin("GCGCGCTTTTGCGCGC", na_mm=1000, **salt) == pytest.approx((-8.884833, -8.884833), abs=1e-4)
    assert core.hairpin("GCGCGCTTTTGCGCGC", na_mm=50, **salt)[0] == pytest.approx(-7.17524, abs=1e-4)   # less salt, less stable
    # 3' flag: unpairable bases after the stem leave no 3' hairpin; a CC tail that can pair makes a weaker one; a GC tail a stronger one
    for tail, three in (("A", 0.0), ("A" * 10, 0.0), ("CC", -3.75259)):
        assert core.hairpin("GCGCGCTTTTGCGCGC" + tail, na_mm=1000, **salt) == pytest.approx((-8.884833, three), abs=1e-4), tail
    assert core.hairpin("GCGCGCTTTTGCGCGCGC", na_mm=1000, **salt) == pytest.approx((-8.884833, -7.63944), abs=1e-4)
