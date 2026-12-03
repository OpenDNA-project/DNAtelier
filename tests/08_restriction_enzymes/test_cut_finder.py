"""The restriction cut finder: the common list, the filter, and what a cut says about itself."""

import json
import os
import random
import re
from pathlib import Path

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from dnatelier_core import Document
import cut_sites as cs
import enzymes
import fileio
import inventory
from editor import Editor, reverse_complement
from enzymes import Enzyme, EnzymeFilter, wanted

ENZ = {e.name: e for e in enzymes.COMMON}
rng = random.Random(7)
FIRST_BASE = dict(R="A", Y="C", S="C", W="A", K="G", M="A", B="C", D="A", H="A", V="A", N="A")   # one base each ambiguity code allows


def plain(html):
    """A tooltip as the reader sees it."""
    return re.sub(r"<[^>]+>", "", html.replace("<br>", "\n"))


def tip(name, seq, circular=False, which=0):
    top, bottom = enzymes.find_cuts(seq, circular, [ENZ[name]])[name][which]
    return plain(cs.enzyme_tip(ENZ[name], seq, circular, top, bottom))


# ---- restriction enzymes -------------------------------------------------------------------------------------------


def test_08_01_cut_finder_the_common_list_and_the_filter():
    """Degenerate sites, enzymes that cut on both sides, both strands and the origin of a circle; the common list cuts
    where it always did and describes itself the way suppliers write it; and the filter keeps an enzyme only when every
    criterion holds; the map draws no sites at all when the filter lets through more than MAX_DRAWN_CUTS, and says how many it held back."""
    # Enzymes written the way a longer list would hold them: site (IUPAC) and the cuts as offsets from the site's start.
    acci = Enzyme("AccI", "GTMKAC", ((2, 4),), False)               # GT^MKAC, M = A/C, K = G/T
    bgli = Enzyme("BglI", "GCCNNNNNGGC", ((7, 4),), False)          # GCCNNNN^NGGC: a 3' overhang
    bcgi = Enzyme("BcgI", "CGANNNNNNTGC", ((-10, -12), (24, 22)), False)   # cuts on both sides of its site
    bsai = Enzyme("BsaI", "GGTCTC", ((7, 11),), False)
    ecori = Enzyme("EcoRI", "GAATTC", ((1, 5),), False)
    flank = "AT" * 20   # 40 bases that hold no site of these enzymes on either strand

    # --- AccI GT^MKAC: M is A or C, K is G or T.
    s = "AAA" + "GTAGAC" + "TTT" + "GTCTAC" + "AAA" + "GTGGAC"
    assert enzymes.find_cuts(s, False, [acci])["AccI"] == [(5, 7), (14, 16)], "GTAGAC and GTCTAC match; GTGGAC does not"
    # --- BglI leaves a 3' overhang: the top cut is after the bottom one on the top strand's numbering.
    assert enzymes.find_cuts("TT" + "GCCAAGTTGGC" + "TT", False, [bgli])["BglI"] == [(9, 6)]
    # --- BcgI cuts on both sides of CGANNNNNNTGC: two cut pairs per site, 2 nt 3' overhangs.
    assert enzymes.find_cuts(flank + "CGAGGGGGGTGC" + flank, False, [bcgi])["BcgI"] == [(30, 28), (64, 62)]
    # --- a site that is not its own reverse complement is found on the other strand, with the cuts mirrored.
    fwd = enzymes.find_cuts("AA" + "GGTCTC" + "A" * 20, False, [bsai])["BsaI"]
    rev = enzymes.find_cuts("A" * 20 + "GAGACC" + "AA", False, [bsai])["BsaI"]
    assert fwd == [(9, 13)] and rev == [(15, 19)] and rev[0][1] - rev[0][0] == 4
    # --- across the origin of a circle.
    assert enzymes.find_cuts("ATTCAAAAAAGA", True, [ecori])["EcoRI"] == [(11, 3)]

    # --- the common list ---
    assert ENZ["EcoRI"].cuts == ((1, 5),) and ENZ["KpnI"].cuts == ((5, 1),) and ENZ["EcoRV"].blunt
    assert ENZ["BsaI"].cuts == ((7, 11),) and ENZ["SapI"].cuts == ((8, 11),)
    assert enzymes.find_cuts("TTGAATTCAA", False)["EcoRI"] == [(3, 7)]
    assert enzymes.find_cuts("AAGATATCAA", False)["EcoRV"] == [(5, 5)], "a blunt cutter cuts both strands in the same place"
    sites = enzymes.find_sites("TTGAATTCAA" + "GAGACCTTTTT" + "TCAA", False)   # (the longer list has more enzymes that cut this)
    assert sites["EcoRI"] == [3] and sites["BsaI"] == [5]
    assert enzymes.describe(ENZ["EcoRI"]) == "GAATTC: G^AATTC, 5′ overhang 4 nt"
    assert enzymes.describe(ENZ["KpnI"]).endswith("3′ overhang 4 nt") and "blunt" in enzymes.describe(ENZ["EcoRV"])
    assert "more place" in enzymes.describe(bcgi)
    # A Type IIS enzyme cuts outside its site: written the way suppliers do, GGTCTC(1/5), so it is clear that the
    # overhang's sequence is whatever the user puts between the site and the cut (the point of Golden Gate).
    assert enzymes.describe(ENZ["BsaI"]).startswith("GGTCTC: GGTCTC(1/5), 5′ overhang 4 nt")
    assert enzymes.describe(ENZ["BbsI"]).startswith("GAAGAC: GAAGAC(2/6),")
    assert enzymes.describe(ENZ["SapI"]).startswith("GCTCTTC: GCTCTTC(1/4), 5′ overhang 3 nt")
    # Isoschizomers are one entry with the other names kept (MfeI = MunI); DpnI cuts only methylated DNA and is hidden by default.
    assert ENZ["MfeI"].aliases == ("MunI",) and "MunI" not in ENZ and "Eco31I" in ENZ["BsaI"].aliases
    assert ENZ["DpnI"].methyl and not ENZ["EcoRI"].methyl and "also sold as MunI" in enzymes.describe(ENZ["MfeI"])
    assert not wanted(EnzymeFilter(1, None, 1), ENZ["DpnI"], 1) and wanted(EnzymeFilter(1, None, 1, methylated=None), ENZ["DpnI"], 1)
    assert wanted(EnzymeFilter(1, None, 1, methylated=True), ENZ["DpnI"], 1) and not wanted(EnzymeFilter(1, None, 1, methylated=True), ENZ["EcoRI"], 1)
    assert enzymes.is_owned(ENZ["MfeI"], {"MunI"}) and not enzymes.is_owned(ENZ["MfeI"], {"EcoRI"})
    # The freezer list is saved whole or not at all: a write that cannot finish leaves the list that was on disk, and no stray file.
    inventory.set_owned("EcoRI", True)
    assert json.loads(inventory._file().read_text(encoding="utf-8")) == ["EcoRI"]

    def locked(tmp, target, *a, **k):
        raise PermissionError(13, "being used by another process")
    with pytest.MonkeyPatch.context() as m:
        m.setattr(fileio, "replace", locked)
        inventory.set_owned("BamHI", True)
    assert json.loads(inventory._file().read_text(encoding="utf-8")) == ["EcoRI"] and not list(inventory._file().parent.glob("*.saving"))
    assert inventory.owned() == {"EcoRI", "BamHI"}   # (still held until the program closes)
    # The commercial enzymes beyond the first 47 (enzyme_table.py), with cuts worked out from the suppliers' notation:
    # Acc65I G^GTACC; SfiI GGCCNNNN^NGGCC (3' overhang 3 nt); BstEII G^GTNACC; BcgI cuts on both sides.
    assert ENZ["Acc65I"].cuts == ((1, 5),) and ENZ["SfiI"].cuts == ((8, 5),) and ENZ["BstEII"].cuts == ((1, 6),)
    assert ENZ["BcgI"].cuts == ((-10, -12), (24, 22)) and len(enzymes.COMMON) > 200
    assert [e.name for e in enzymes.COMMON[:3]] == ["AatII", "AflII", "AgeI"] and enzymes.COMMON[14].name == "EcoRI"
    assert len({e.name for e in enzymes.COMMON}) == len(enzymes.COMMON) and all(len(e.site) >= 4 for e in enzymes.COMMON)

    # --- the filter: how often it cuts, site size, palindromic, Type IIS, kind of end; all of them must hold ---
    anything = dict(min_sites=1, max_sites=None)
    assert EnzymeFilter() == EnzymeFilter(1, 1, 6), "the default is the unique cutters of 6+ bp"
    assert not wanted(EnzymeFilter(), ENZ["AluI"], 1) and wanted(EnzymeFilter(), ENZ["EcoRI"], 1)
    assert wanted(EnzymeFilter(palindromic=True, **anything), ENZ["EcoRI"], 1)
    assert not wanted(EnzymeFilter(palindromic=True, **anything), ENZ["BsaI"], 1), "GGTCTC is not its own reverse complement"
    assert wanted(EnzymeFilter(type_iis=True, **anything), ENZ["BsaI"], 1)
    assert not wanted(EnzymeFilter(type_iis=True, **anything), ENZ["EcoRI"], 1)
    assert wanted(EnzymeFilter(type_iis=False, **anything), ENZ["EcoRI"], 1)
    # an enzyme that cuts on both sides of its site, outside it each time, is Type IIS too (its tooltip says so)
    assert ENZ["BcgI"].cuts == ((-10, -12), (24, 22)) and wanted(EnzymeFilter(type_iis=True, **anything), ENZ["BcgI"], 1)
    assert enzymes.is_type_iis(ENZ["BaeI"]) and not enzymes.is_type_iis(ENZ["KpnI"])
    assert wanted(EnzymeFilter(ends="5", **anything), ENZ["EcoRI"], 1) and wanted(EnzymeFilter(ends="3", **anything), ENZ["KpnI"], 1)
    assert wanted(EnzymeFilter(ends="blunt", **anything), ENZ["EcoRV"], 1)
    assert not wanted(EnzymeFilter(ends="blunt", **anything), ENZ["EcoRI"], 1)
    assert wanted(EnzymeFilter(min_size=8, **anything), ENZ["NotI"], 1) and not wanted(EnzymeFilter(min_size=8, **anything), ENZ["EcoRI"], 1)
    both = EnzymeFilter(palindromic=True, ends="5", min_size=6, **anything)
    assert wanted(both, ENZ["EcoRI"], 1) and not wanted(both, ENZ["KpnI"], 1) and not wanted(both, ENZ["EcoRV"], 1), "all criteria must hold"
    # How often it cuts is a criterion too: 2 to 3 sites of at most 4 bp.
    narrow = EnzymeFilter(2, 3, 1, 4)
    assert wanted(narrow, ENZ["AluI"], 3) and not wanted(narrow, ENZ["AluI"], 1) and not wanted(narrow, ENZ["EcoRI"], 2)
    # --- what the Display filter lets through is drawn only up to MAX_DRAWN_CUTS sites: beyond, none, and how many were held back ---
    rng = random.Random(17)
    bases = "".join(rng.choice("ACGT") for _ in range(8000))
    ed = Editor(Document.new_sequence("x", bases, False), Path("x.gb"))
    ed.set_display(enzymes=True, enzyme_filter=EnzymeFilter(1, None, 1))   # every enzyme, every site (thousands on 8 kb)
    assert ed.shown_sites() == [] and ed.withheld_sites() > enzymes.MAX_DRAWN_CUTS
    ed.set_display(enzyme_filter=EnzymeFilter())   # the unique cutters of 6+ bp: drawn
    assert 0 < len(ed.shown_sites()) <= enzymes.MAX_DRAWN_CUTS and ed.withheld_sites() == 0


def test_08_02_what_a_cut_says_about_itself(monkeypatch):
    """The tooltip of a 5' overhang, a 3' overhang, a blunt and a Type IIS enzyme, of a site on the bottom strand and of
    one across the origin of a circle; every common enzyme has one at each of its cuts, and what it says (cut positions, overhang,
    Type IIS) agrees with the enzyme's own cuts, on a built sequence and on its other strand."""
    # --- 5' overhang ---
    t = tip("EcoRI", "TTGAATTCAA")
    assert "EcoRI" in t and "G^AATTC" in t and "bases 3–8" in t and "Type IIS" not in t
    assert "Cuts after base 3 on the top strand and after base 7 on the bottom strand." in t
    assert "5′ overhang of 4 nt: AATT" in t
    assert "top strand)" in t, "a palindromic enzyme has one site, listed as the top strand"

    # --- 3' overhang and blunt ---
    t = tip("KpnI", "TTGGTACCAA")
    assert "GGTAC^C" in t and "Cuts after base 7 on the top strand and after base 3 on the bottom strand." in t
    assert "3′ overhang of 4 nt: GTAC" in t
    t = tip("EcoRV", "TTGATATCAA")
    assert "GAT^ATC" in t and "Cuts after base 5 on the top strand and after base 5 on the bottom strand." in t
    assert "Blunt ends" in t and "overhang of" not in t

    # --- a Type IIS enzyme says how far from its site it cuts ---
    t = tip("BsaI", "TTGGTCTCAAGGAATTTT")   # GGTCTC at bases 3-8; cuts 1 nt after on the top strand, 5 after on the bottom
    assert "GGTCTC(1/5)" in t and "5′ overhang of 4 nt: AGGA" in t
    assert "Cuts after base 9 on the top strand and after base 13 on the bottom strand." in t
    assert "Type IIS: it cuts outside its site, 1 nt after the site on the top strand and 5 nt after the site on the bottom strand." in t

    # --- a site on the bottom strand ---
    t = tip("BsaI", "TTTTAAAAGGAAGAGACCTT")   # GAGACC = GGTCTC on the bottom strand, at bases 13-18; the cuts are before it
    assert "bases 13–18, on the bottom strand, where it reads GGTCTC; GAGACC on the top strand" in t
    assert "Type IIS" in t and "before the site" in t
    top, bottom = enzymes.find_cuts("TTTTAAAAGGAAGAGACCTT", False, [ENZ["BsaI"]])["BsaI"][0]
    assert (top, bottom) == (7, 11) and f"after base {top} on the top strand and after base {bottom} on the bottom" in t

    # --- a site across the origin of a circle ---
    t = tip("EcoRI", "ATTCAAAAAAGA", circular=True)   # GAATTC = GA at the end + ATTC at the start
    assert "bases 11–4" in t and "Cuts after base 11 on the top strand and after base 3 on the bottom strand." in t
    assert "5′ overhang of 4 nt: AATT" in t

    # --- every common enzyme has a tooltip at each cut ---
    seq = "".join(e.site.replace("N", "A") for e in enzymes.COMMON) * 2
    for name, cuts in enzymes.find_cuts(seq, True, enzymes.COMMON).items():
        for top, bottom in cuts:
            t = plain(cs.enzyme_tip(ENZ[name], seq, True, top, bottom))
            assert name in t and "Cuts after base" in t and "Recognition site" in t

    # --- what every common enzyme's tooltip says agrees with the enzyme's own definition, on a sequence built so the answer is known:
    # the site (each ambiguity code read as its first base) placed at base 70 of an otherwise plain sequence, then the same sequence
    # as its other strand. The cuts, as offsets from the site's start, say where the strands are cut (after base start + offset) and which bases
    # hang over (those between the two cuts); the tooltip must say the same, whatever the enzyme (Type IIS, both sides, 3' or 5').
    start = 70
    for e in enzymes.COMMON:
        site = "".join(FIRST_BASE.get(c, c) for c in e.site)
        flank = "".join(random.Random(e.name).choice("ACGT") for _ in range(150))   # (mixed bases: an overhang outside the site is not "AAAA")
        top_seq = flank[:start] + site + flank[start:]
        for strand, seq in ((1, top_seq), (-1, reverse_complement(top_seq))):
            n = len(seq)
            for a, b in e.cuts:
                lo, hi = start + min(a, b), start + max(a, b)
                # the gaps as numbered on `seq`: on the other strand the picture is mirrored
                top, bottom = (start + a, start + b) if strand > 0 else (n - (start + b), n - (start + a))
                t = plain(cs.enzyme_tip(e, seq, False, top, bottom))
                assert f"Cuts after base {top} on the top strand and after base {bottom} on the bottom strand." in t, (e.name, strand, t)
                if a == b:
                    assert "Blunt ends" in t and "overhang of" not in t, (e.name, strand)
                else:
                    kind = "5′" if a < b else "3′"
                    held = top_seq[lo:hi] if strand > 0 else seq[n - hi:n - lo]
                    assert f"{kind} overhang of {hi - lo} nt: {held} " in t, (e.name, strand, t)
                outside = min(a, b) >= len(site) or max(a, b) <= 0
                assert ("Type IIS: it cuts outside its site" in t) == outside, (e.name, strand, t)
                # (TscAI CASTG, cutting 7 / -3, reads as its own reverse complement: find_cuts looks for it in one orientation only, so the
                # mirrored cut is not there; the tooltip of that cut is checked above all the same. Recorded in docs/KNOWN_ISSUES.md.)
                mirrored = sorted((len(site) - y, len(site) - x) for x, y in e.cuts) != sorted(e.cuts)
                if strand > 0 or not (enzymes.is_palindromic(e) and mirrored):
                    assert (top, bottom) in enzymes.find_cuts(seq, False, [e])[e.name], (e.name, strand, "find_cuts lacks this cut")

    # --- the cuts made from the sites are what find_cuts gives, and a tooltip scans the sequence once, not twice ---
    for circular in (True, False):
        every = enzymes.find_cuts(seq, circular, enzymes.COMMON)
        assert every and all(enzymes.cut_pairs(seq, circular, e) == every.get(e.name, []) for e in enzymes.COMMON)
    flip = reverse_complement(seq)   # (every site on the other strand)
    assert all(enzymes.cut_pairs(flip, False, e) == enzymes.find_cuts(flip, False, [e]).get(e.name, []) for e in enzymes.COMMON)
    # the hover tooltip of a drawn enzyme name (it finds the cut, then the site) reads the sequence once, and says what it said
    seq = ("TTGGTCTCAAGGAATTTT" * 3) + "GAGACCTTGAATTCAA"   # a fresh string: BsaI three times on the top strand, once on the bottom
    editor = type("E", (), {"doc": type("D", (), {"sequence": lambda self: seq, "circular": False})()})()
    calls = []
    real = enzymes.find_motifs
    monkeypatch.setattr(enzymes, "find_motifs", lambda *a: calls.append(a) or real(*a))
    monkeypatch.setattr(cs, "_rich", cs.enzyme_tip)   # (no picture here: the words are the same)
    top, bottom = enzymes.find_cuts(seq, False, [ENZ["BsaI"]])["BsaI"][0]
    calls.clear()
    tipped = cs.unique_site_tip(editor, "BsaI", top)
    assert len(calls) == 1, "one scan for the cut and the site together"
    assert tipped == cs.enzyme_tip(ENZ["BsaI"], seq, False, top, bottom)
    calls.clear()
    assert cs.hover_site(editor, ("site", "BsaI", top)) == (2, 8, top, bottom) and len(calls) <= 1
