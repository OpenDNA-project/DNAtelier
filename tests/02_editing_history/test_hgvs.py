"""Mutations named in HGVS (app/mutation.py, what the KLD batch and the command line take): each form becomes the change it names,
on either strand and through the origin of a circle, and a mistake says what to fix while an ambiguity only warns."""

import re

import pytest
import mutation
from dnatelier_core import Document
from made_sequences import CDS, dna, plasmid
from user_error import UserError


def change(doc, spec):
    r = mutation.resolve(doc, spec)
    return r.start, r.end, r.text, r.hgvs_dna, r.hgvs_protein, r.effect


def test_02_19_hgvs_mutations_become_the_change_they_name():
    doc, seq = plasmid()
    # hand-computed: gx is bases 101..121, codon 2 (GCT) at 104..106, codon 3 (GAA) at 107..109, c.4 = base 104
    assert change(doc, "gx:c.4G>A") == (103, 104, "A", "o.104G>A", "p.(Ala2Thr)", "missense")
    assert change(doc, "gx:p.Ala2Thr")[:4] == (103, 104, "A", "o.104G>A")       # the protein form picks the codon with the fewest changes
    assert change(doc, "gx:A2T")[:3] == (103, 104, "A") and change(doc, "o.104G>A")[:3] == (103, 104, "A")   # one letter; plasmid numbers
    assert change(doc, "gx:p.Glu3del") == (106, 109, "", "o.107_109del", "p.(Glu3del)", "in-frame deletion")
    assert change(doc, "gx:c.9_10insCCC") == (109, 109, "CCC", "o.109_110insCCC", "p.(Glu3_Lys4insPro)", "in-frame insertion")
    assert change(doc, "gx:c.9_10insC")[5] == "frameshift"
    assert change(doc, "gx:c.7_9dup") == (109, 109, "GAA", "o.109_110insGAA", "p.(Glu3dup)", "in-frame duplication")
    assert change(doc, "gx:p.Glu3_Lys4delinsGln")[:3] == (106, 110, "C") and change(doc, "gx:c.7_12delinsCAA")[:3] == (106, 110, "C")   # (GAAAAA -> CAA: only GAAA -> C differs)
    assert change(doc, "gx:p.Ala2Ter")[5] == "nonsense"
    # the sender's own design is applied without comment: a lost stop codon is named for what it is, a changed start codon is not warned about
    r = mutation.resolve(doc, "gx:p.Ter7Gln")
    assert (r.effect, r.hgvs_protein, r.warnings) == ("stop lost", "p.(Ter7Glnext*?)", [])
    assert mutation.resolve(doc, "gx:p.Met1Val").warnings == []
    # the reverse-strand copy: c. numbers and bases are read on the gene's own strand, the plasmid change is on the forward one
    assert change(doc, "gy:c.4G>A") == (417, 418, "T", "o.418C>T", "p.(Ala2Thr)", "missense")
    assert change(doc, "gy:p.Ala2Thr")[:3] == (417, 418, "T")
    assert change(doc, "gy:p.Glu3del")[:3] == (412, 415, "")
    assert change(doc, "gy:c.9_10insCCC")[:3] == (412, 412, "GGG")


def test_02_20_hgvs_changes_at_the_origin_wrap_and_every_cds_a_change_falls_in_is_reported():
    """On a circle: c.-N wraps round the origin, a CDS through the origin is read across it and an insertion exactly at the origin of one
    is coding; a change in two CDSs gives one effect per CDS (`effects`, joined by "; "), the single `effect` being the first."""
    # a ring that holds the CDS across the origin: CDS[9:] (12 bases), 50 other bases, CDS[:9]; it starts at base 63 and runs through base 71
    other = dna(50, 6)
    seq = CDS[9:] + other + CDS[:9]
    n = len(seq)
    doc = Document.new_sequence("t", seq, True)
    doc.add_features([("CDS", "join(63..71,1..12)", [("label", "oc")]), ("CDS", "join(63..71,1..12)", [("label", "twin")])])
    # c.10 is the first base of codon 4 (AAA), which lies after the origin; hand-computed AAA -> GAA is Lys4Glu
    r = mutation.resolve(doc, "oc:c.10A>G")
    assert (r.start, r.end, r.text, r.hgvs_dna) == (0, 1, "G", "o.1A>G") and r.effect == "missense"
    # the same change reaches both CDSs: one effect each, the first as `effect`
    assert [e.feature for e in r.effects] == ["oc", "twin"] and r.hgvs_protein == "oc:p.(Lys4Glu); twin:p.(Lys4Glu)"
    # an insertion between the last base before the origin and the first after it is inside the CDS: in frame, between codons 3 and 4
    r = mutation.resolve(doc, "oc:c.9_10insCCC")
    assert (r.start, r.end, r.text, r.effect, r.effects[0].hgvs_protein) == (n, n, "CCC", "in-frame insertion", "p.(Glu3_Lys4insPro)")
    assert mutation.resolve(doc, "o.71_1insCCC").effect == "in-frame insertion"
    # residues on both sides of the origin: codon 3 (GAA) is bases 69..71, codon 4 (AAA) bases 1..3; the protein form gives the c. change
    r = mutation.resolve(doc, "oc:p.Glu3_Lys4del")
    assert (r.hgvs_dna, r.effect, r.effects[0].hgvs_protein) == ("o.69_3del", "in-frame deletion", "p.(Glu3_Lys4del)")
    r = mutation.resolve(doc, "oc:p.Glu3_Lys4delinsGln")   # GAAAAA -> CAA: the first base and the last two go, G -> C
    assert (r.effect, r.effects[0].hgvs_protein) == ("in-frame deletion-insertion", "p.(Glu3_Lys4delinsGln)")
    # c.-N: a CDS that starts at base 3 has c.-3 on the last base of the plasmid (the plasmid is a circle)
    ring = Document.new_sequence("t", "TT" + CDS + dna(30, 7), True)
    ring.add_features([("CDS", "3..23", [("label", "gx")])])
    last = ring.sequence(0, None).upper()[-1]
    r = mutation.resolve(ring, f"gx:c.-3{last}>{'A' if last != 'A' else 'C'}")
    assert (r.start, r.end) == (len(ring.sequence(0, None)) - 1, len(ring.sequence(0, None))) and r.effect == "non-coding"
    assert mutation.resolve(ring, "gx:c.-2T>C").start == 0, "c.-2 is the first base of the plasmid"


def test_02_21_hgvs_mistakes_say_what_to_fix_and_ambiguities_only_warn():
    doc, _ = plasmid()
    for spec, words in [("gx:c.4C>A", "not C"), ("gx:p.Lys2Thr", "is Ala (GCT), not Lys"), ("gx:p.Ala2Ala", "already"), ("o.600A>T", "outside the plasmid"),
                        ("gx:c.50G>A", "past the end"), ("nope:c.1A>T", "No feature called"), ("gx:c.9_11insA", "neighbouring"),
                        ("gx:c.0A>T", "no position 0"), ("c.4G>A", "name the feature"), ("lacZ del 5", "Cannot read"), ("gx:c.*3A>T", "stop codon")]:
        with pytest.raises(UserError, match=re.escape(words)):
            mutation.resolve(doc, spec)
    r = mutation.resolve(doc, "gx:p.Ala2Gly")   # GCT -> GGT is one change; GGC, GGA, GGG are two: no tie, no warning
    assert (r.start, r.end, r.text) == (104, 105, "G") and not any("chosen" in w for w in r.warnings)
    r = mutation.resolve(doc, "gx:p.Ala2Ser")   # GCT -> TCT is one change; TCC, TCA, TCG, AGT, AGC need two: TCT is nearest
    assert (r.start, r.end, r.text) == (103, 104, "T")
    r = mutation.resolve(doc, "gx:p.Glu3Asp")   # GAA -> GAT or GAC: two codons one change apart: a default (alphabetical without a usage table) and a warning naming the other
    assert r.text == "C" and any("GAC chosen" in w and "GAT" in w for w in r.warnings)   # (no usage table: alphabetical)
