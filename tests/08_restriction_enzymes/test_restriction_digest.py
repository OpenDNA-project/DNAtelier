"""Restriction cuts and digests against Biopython."""

import random
from pathlib import Path
from Bio import Restriction
from Bio.Seq import Seq

ROOT = Path(__file__).resolve().parents[2]

from dnatelier_core import Document
import enzymes
import tools
from enzymes import Enzyme
from sample_files import PLASMID   # a copy (see sample_files.py)

COMP = str.maketrans("ACGTacgt", "TGCAtgca")


def rc(s):
    return s.translate(COMP)[::-1]


def rand_dna(rng, n, alphabet="ACGT"):
    return "".join(rng.choice(alphabet) for _ in range(n))


def _digest_fragments(cut_positions, n, circular):
    """Fragment sizes from the top-strand cut positions of one digest."""
    cuts = sorted(set(cut_positions))
    if not cuts:
        return [n]
    if circular:
        return sorted([b - a for a, b in zip(cuts, cuts[1:])] + [cuts[0] + n - cuts[-1]])
    edges = [0] + [c for c in cuts if 0 < c < n] + [n]
    return sorted(b - a for a, b in zip(edges, edges[1:]))


def _biopython_cuts(name, seq, circular):
    from Bio import Restriction
    n = len(seq)
    found = getattr(Restriction, name).search(Seq(seq), linear=not circular)
    # Biopython: 1-based position of the first base after the cut; ours: the 0-based gap, the same number minus one
    return sorted({(p - 1) % n if circular else p - 1 for p in found})


def test_08_03_restriction_cuts_and_digests_match_biopython():
    """Restriction cuts: overhangs on a hand-made sequence and every common enzyme planted in both orientations; both
    strands, sites across the origin, degenerate (IUPAC) sites; digests of the real plasmid and of random circles with every
    enzyme planted equal Biopython's Restriction module."""
    # --- cuts and overhangs on a hand made sequence ---
    common = {e.name: e for e in enzymes.COMMON}
    # EcoRI G^AATTC: 5' overhang AATT; KpnI GGTAC^C: 3' overhang GTAC; EcoRV GAT^ATC: blunt
    s = "A" * 10 + "GAATTC" + "A" * 10 + "GGTACC" + "A" * 10 + "GATATC" + "A" * 10
    cuts = enzymes.find_cuts(s, False)
    assert cuts["EcoRI"] == [(11, 15)] and s[11:15] == "AATT"      # top cut after G, bottom cut 4 further: the overhang between
    assert cuts["KpnI"] == [(31, 27)] and s[27:31] == "GTAC"       # top cut after GGTAC, bottom 4 earlier: a 3' overhang
    assert cuts["EcoRV"] == [(45, 45)] and common["EcoRV"].blunt
    # Every common enzyme on a planted site, in both orientations: the cut offsets declared for it, mirrored for the other strand
    pad = "A" * 80   # room for the cuts of an enzyme that cuts far from its site, on both sides
    for e in enzymes.COMMON:
        L = len(e.site)
        site = "".join(enzymes._IUPAC[c][0] for c in e.site)   # a degenerate site (GGYRCC, CCANNNNNTGG) planted as one of its readings
        assert enzymes.find_cuts(pad + site + pad, False, [e])[e.name] == sorted((80 + top, 80 + bottom) for top, bottom in e.cuts), e.name
        # the site read the other way round: for a palindrome that is the same site, so the mirrored cuts must be the declared ones
        assert enzymes.find_cuts(pad + rc(site) + pad, False, [e])[e.name] == sorted((80 + L - bottom, 80 + L - top) for top, bottom in e.cuts), e.name
        # the overhang the two cuts leave is the one Biopython names, base for base (`ovhgseq`: independent of the cut offsets we read)
        bio = next((getattr(Restriction, n) for n in (e.name,) + tuple(e.aliases) if hasattr(Restriction, n)), None)
        if bio is not None and bio.ovhgseq and len(e.cuts) == 1:
            assert abs(e.cuts[0][0] - e.cuts[0][1]) == len(bio.ovhgseq), e.name
    # --- both strands and sites across the origin ---
    bsai = next(e for e in enzymes.COMMON if e.name == "BsaI")
    pad = "A" * 20
    # BsaI GGTCTC(1/5): cuts 1 base after the site on the top strand, 5 on the bottom
    fwd = pad + "GGTCTC" + pad
    rev = pad + rc("GGTCTC") + pad               # GAGACC: the site on the bottom strand, cut upstream, mirrored
    assert enzymes.find_cuts(fwd, False, [bsai])["BsaI"] == [(27, 31)]   # a 4 base 5' overhang
    assert enzymes.find_cuts(rev, False, [bsai])["BsaI"] == [(15, 19)]
    # BsaI: the cuts of the bottom-strand site are mirrored copies of the top-strand ones
    # Across the origin of a circle (GAATTC split) the site is found, on a line it is not
    circ = "ATTC" + "A" * 20 + "GA"
    assert enzymes.find_cuts(circ, True)["EcoRI"] == [(25, 3)]   # the top cut is just after the G at the end of the file
    assert "EcoRI" not in enzymes.find_cuts(circ, False)
    # site_spans: both strands, once for a palindrome, across the origin the end passes the length
    ecori = next(e for e in enzymes.COMMON if e.name == "EcoRI")
    assert enzymes.site_spans(circ, True, ecori) == [(24, 30, 1)]
    spans = enzymes.site_spans(fwd + rev, False, bsai)
    assert [(a, b - a, st) for a, b, st in spans] == [(20, 6, 1), (66, 6, -1)]
    # a type IIS cut that falls beyond the end of a linear sequence is not a cut; on a circle it wraps round
    assert "BsaI" not in enzymes.find_cuts("GGTCTC", False, [bsai])
    assert enzymes.find_cuts("GGTCTCA", True, [bsai])["BsaI"] == [(0, 4)], "on a circle it wraps (7 mod 7 = 0, 11 mod 7 = 4)"
    # --- degenerate sites and both sided cutters ---
    # BsmBI CGTCTC(1/5) like BsaI; AccI GT^MKAC (M = A/C, K = G/T); a degenerate N spacer
    bsmbi = next(e for e in enzymes.COMMON if e.name == "BsmBI")
    assert bsmbi.site == "CGTCTC" and bsmbi.cuts == ((7, 11),)
    s = "T" * 10 + "CGTCTC" + "T" * 10
    assert enzymes.find_cuts(s, False, [bsmbi])["BsmBI"] == [(17, 21)]
    acci = Enzyme("AccI", "GTMKAC", ((2, 4),), False)
    ok = ["GTAGAC", "GTCGAC", "GTATAC", "GTCTAC"]
    notok = ["GTGGAC", "GTTGAC", "GTAGCC"]
    for site in ok:
        assert enzymes.find_cuts("AAA" + site + "AAA", False, [acci]) == {"AccI": [(5, 7)]}, site
    for site in notok:
        assert enzymes.find_cuts("AAA" + site + "AAA", False, [acci]) == {}, site
    # The degenerate site is read on the other strand too
    assert enzymes.find_cuts("AAA" + rc("GTAGAC") + "AAA", False, [acci]) != {}
    # N in the middle of a site: BglI GCCNNNN^NGGC (3' overhang)
    bgli = Enzyme("BglI", "GCCNNNNNGGC", ((7, 4),), False)
    assert enzymes.find_cuts("TT" + "GCCATCGTGGC" + "TT", False, [bgli]) == {"BglI": [(9, 6)]}
    # --- the fragment sizes the app shows (tools.fragments) ---
    # One cut in a circle opens it: one fragment of the whole length, from the cut back round to it
    assert tools.fragments(100, True, {10: ["A"]}) == [(100, 10, 10, ["A"], ["A"])]
    assert tools.fragments(100, True, {10: ["A"], 60: ["B"]}) == [(50, 10, 60, ["A"], ["B"]), (50, 60, 10, ["B"], ["A"])]
    assert tools.fragments(100, True, {90: ["A"], 20: ["B"]}) == [(70, 20, 90, ["B"], ["A"]), (30, 90, 20, ["A"], ["B"])]
    # Two cuts in a line: three pieces, the ends of the line bounding the outer two
    assert tools.fragments(100, False, {10: ["A"], 60: ["B"]}) == [(10, 0, 10, [], ["A"]), (50, 10, 60, ["A"], ["B"]),
                                                                   (40, 60, 100, ["B"], [])]
    assert tools.fragments(100, False, {}) == [(100, 0, 100, [], [])]

    def digest_sizes(seq, circular, e):
        """Fragment sizes of a single digest, as the Digest tool builds them: {top-strand cut: [enzyme]} into tools.fragments."""
        cuts = {t: [e.name] for t, _ in enzymes.find_cuts(seq, circular, [e]).get(e.name, [])}
        return sorted(size for size, *_ in tools.fragments(len(seq), circular, cuts))

    def biopython_digest(name, seq, circular):
        from Bio import Restriction
        return sorted(len(f) for f in getattr(Restriction, name).catalyse(Seq(seq), linear=not circular))

    # --- the real plasmid, every common enzyme, against Biopython ---
    doc = Document(str(PLASMID))
    seq, n = doc.sequence(0, None), doc.length
    assert doc.circular
    checked = 0
    for e in enzymes.COMMON:        # every common enzyme, 20-odd of which cut this plasmid
        ours = sorted({t for t, _ in enzymes.find_cuts(seq, True, [e]).get(e.name, [])})
        theirs = _biopython_cuts(e.name, seq, True)
        assert ours == theirs, e.name
        assert _digest_fragments(ours, n, True) == _digest_fragments(theirs, n, True)
        assert sum(_digest_fragments(ours, n, True)) == n
        checked += bool(ours)
        assert digest_sizes(seq, True, e) == biopython_digest(e.name, seq, True), e.name
    assert checked >= 10, "at least 10 enzymes actually cut this plasmid"
    # Opened as a line (cut positions only inside the sequence)
    lin = seq
    for e in enzymes.COMMON[:20]:
        ours = sorted({t for t, _ in enzymes.find_cuts(lin, False, [e]).get(e.name, [])})
        assert ours == _biopython_cuts(e.name, lin, False), e.name
        assert digest_sizes(lin, False, e) == biopython_digest(e.name, lin, False), e.name
    # --- every enzyme planted in random circles, one across the origin, against Biopython ---
    rng = random.Random(33)
    n = 4000
    for circle in range(5):
        seq = rand_dna(rng, n)
        # plant every enzyme's site in a random orientation at a random place
        for e in enzymes.COMMON:
            site = "".join(rng.choice(enzymes._IUPAC[c]) for c in e.site)   # one reading of a degenerate site
            site = site if rng.random() < .5 else rc(site)
            p = rng.randrange(n - len(site))
            seq = seq[:p] + site + seq[p + len(site):]
        # and one across the origin: the end of the file holds the start of the site, the start of the file its end. EcoRI and
        # BsaI take turns: both at the same origin, the second would overwrite the first.
        e, k = ((enzymes.COMMON[14], 3), (enzymes.COMMON[9], 2))[circle % 2]   # EcoRI, BsaI
        assert e.name == ("EcoRI", "BsaI")[circle % 2]
        seq = e.site[k:] + seq[len(e.site) - k:n - k] + e.site[:k]
        assert len(seq) == n and seq[-k:] + seq[:len(e.site) - k] == e.site
        across = (n - k + e.cuts[0][0]) % n   # the top-strand cut of the site that starts k bases before the end
        assert across in {t for t, _ in enzymes.find_cuts(seq, True, [e])[e.name]}, (e.name, "cut across the origin")
        cutting = 0
        for e in enzymes.COMMON:
            for circular in (True, False):
                ours = sorted({t for t, _ in enzymes.find_cuts(seq, circular, [e]).get(e.name, [])})
                assert ours == _biopython_cuts(e.name, seq, circular), (e.name, circular)
                # the sizes the app shows, against the hand formula on Biopython's cuts (not catalyse: on a ring whose
                # site crosses the origin Biopython's catalyse returns nonsense, e.g. [0, 4517] for a 4000 bp BsaI digest)
                assert digest_sizes(seq, circular, e) == _digest_fragments(_biopython_cuts(e.name, seq, circular), n, circular)
                if circular:
                    assert sum(_digest_fragments(ours, n, True)) == n
                    cutting += bool(ours)
        assert cutting >= 40, "nearly every planted enzyme cuts (a later planting can cover part of an earlier one)"
