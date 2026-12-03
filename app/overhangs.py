"""Four-base Golden Gate overhangs: which sets are known to ligate faithfully, and a check for
the ones you pick.

Data: Potapov V, Ong JL, Kucera RB, et al. "Comprehensive Profiling of Four Base Overhang
Ligation Fidelity by T4 DNA Ligase and Application to DNA Assembly", ACS Synth Biol 2018, 7(11),
2665-2674, doi:10.1021/acssynbio.8b00333. The sets below are typed from the supplementary
Tables 3 and 4 of its bioRxiv version (doi:10.1101/322297): the junction overhangs of the
12-fragment (high and low fidelity) and 24-fragment lac cassettes that the authors built and
counted blue/white colonies for. The paper's full 256 x 256 ligation matrix is NOT included
(it is only in the supplementary spreadsheets); the check below is a rule of thumb built on
what the paper reports (mismatch ligation, most of all G:T pairs), not a measured fidelity.
"""
from editor import reverse_complement as rc

# 25 overhangs used for the high-fidelity 24-fragment cassette (Table S4); the 12-fragment
# high-fidelity set (Table S3) is a subset of it.
VALIDATED = ["GGAG", "GATA", "GGCA", "GGTC", "TCGC", "GAGG", "CAGT", "GTAA", "TCCA", "CACA", "GAAT", "ATAG",
             "AGTA", "ATCA", "TCTT", "AGGT", "CAAA", "AAGC", "GCAC", "CAAC", "AACG", "CGAA", "GTCT", "TCAG",
             "CCAT"]

TRANSITIONS = {("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")}   # mismatches that can pair as G:T wobble


def is_weak(o):
    """All one base, all G/C or all A/T."""
    return len(set(o)) == 1 or set(o) <= set("GC") or set(o) <= set("AT")


def mismatches(a, b):
    """(count, wobble count) of the bases where overhang `a` differs from `b`. A mismatch is
    wobble-capable when it is a transition (A<->G, C<->T): the two then pair as G:T."""
    diff = [(x, y) for x, y in zip(a, b) if x != y]
    return len(diff), sum(p in TRANSITIONS for p in diff)


def pair_risk(a, b):
    """How likely overhangs a and b are to be joined to each other by mistake: 'bad' (equal or
    reverse complements: certain), 'warn' (one base apart: allowed when both are in the published
    set) or None. Compared as written and as reverse complement (b could also pair with a's
    complement). The published fidelity data beats the rule of thumb: two overhangs from VALIDATED
    pass even when one base apart, since the paper built one assembly from all 25 of them."""
    risk = None
    for other in (b, rc(b)):
        m, _ = mismatches(a, other)
        if m == 0:
            return "bad"
        if m == 1 and not (a in VALIDATED and b in VALIDATED):
            risk = "warn"
    return risk


def junction_checks(overhang, others):
    """The checks of one overhang among the `others` of the same assembly, for its junction's card:
    [(short name, level, text)]."""
    out = []
    equal = [q for q in others if q == overhang]
    out.append(("unique", "bad" if equal else "ok", "another junction has the same overhang" if equal else "no other junction has it"))
    out.append(("not palindromic", "bad" if overhang == rc(overhang) else "ok",
                "a palindrome ligates to itself" if overhang == rc(overhang) else "not its own reverse complement"))
    certain = [q for q in others if q != overhang and rc(q) == overhang]
    near = [q for q in others if q != overhang and rc(q) != overhang and pair_risk(overhang, q) == "warn"]
    out.append(("orthogonal", "bad" if certain else "warn" if near else "ok",
                f"reverse complement of {', '.join(certain)}: they will ligate" if certain else
                f"one base from {', '.join(near)} (allowed only when both are published): a mismatched pair (often G:T) can ligate" if near else
                "no other overhang is equal or complementary, or one base apart unless both are published"))
    weak = is_weak(overhang)
    out.append(("GC mix", "warn" if weak else "ok", "all G/C or all A/T (weak or sticky)" if weak else "mixed"))
    if len(overhang) == 4:
        known = overhang in VALIDATED or rc(overhang) in VALIDATED
        out.append(("validated", "ok" if known else "info", "one of the 25 overhangs of Potapov et al. 2018" if known else
                    "not one of the 25 overhangs of Potapov et al. 2018 (no verdict, only a preference)"))
    return out


def preference(overhang, chosen):
    """Penalty for picking `overhang` after the ones in `chosen` (lower is better): used when
    DNAtelier chooses overhangs itself."""
    pen = 100 * (overhang == rc(overhang)) + 5 * is_weak(overhang)
    pen += 0 if (len(overhang) != 4 or overhang in VALIDATED) else 3
    for q in chosen:
        pen += {"bad": 100, "warn": 10}.get(pair_risk(overhang, q), 0) + 100 * (overhang == q)
    return pen


if __name__ == "__main__":
    assert pair_risk("ACCA", "ACCT") == "warn", "the one-base rule still flags a pair that is not published"
    print("ok")
