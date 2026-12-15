"""Protein properties (app/protein.py): mass, isoelectric point, charge, and the numbered layout of the letters."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest
import protein


def test_05_01_mass_pi_charge_and_numbered_layout():
    """Mass, isoelectric point, charge, the protein up to its stop, the numbered layout and the residue index <-> text offset
    round trip, with one letter and with three letters a residue."""
    # --- Gly-Gly: 2 x 57.0519 + water; a lysine-only chain is basic, an aspartate-only chain acidic
    assert protein.mass("GG") == pytest.approx(132.1191, abs=1e-3)
    assert protein.isoelectric_point("KKKKKK") > 10 and protein.isoelectric_point("DDDDDD") < 4
    assert protein.charge("KKKKKK", 7.0) > 5 > 0 > protein.charge("DDDDDD", 7.0)
    assert protein.until_stop("MK*AA") == "MK"

    # --- the layout (one letter or three a residue), the names of the three-letter table, and the index round trip
    gap = protein.GAP
    for cell, name, unit in ((1, "A", "A"), (3, "Ala", "Ala" + gap)):   # (unit: what a residue takes in the text)
        lines = protein.layout("A" * 120, cell=cell).split("\n")
        assert len(lines) == 3 and lines[0] == "     1  " + " ".join([unit * 10] * 5) and lines[1].lstrip().startswith("51"), cell
        assert [l.count(name) for l in lines] == [50, 50, 20], cell   # (residues a row)
        for i in range(120):   # every character of a residue gives the residue back, whichever of its characters it is
            line, off = protein.offset_of(i, cell=cell)
            assert lines[line][off:off + cell] == name, (cell, i)
            assert all(protein.index_at(off + k, line, cell=cell) == i for k in range(len(unit))), (cell, i)
        for per_line in (10, 30):   # another row width: the same round trip, rows of per_line residues
            rows = protein.layout("A" * 95, per_line, cell).split("\n")
            assert [r.count(name) for r in rows] == [per_line] * (95 // per_line) + [95 % per_line], (cell, per_line)
            assert all(protein.index_at(*reversed(protein.offset_of(i, per_line, cell)), per_line, cell) == i for i in range(95)), (cell, per_line)
    assert protein.layout("M*XUOZ", cell=3) == "     1  " + gap.join(["Met", "Ter", "Xaa", "Sec", "Pyl", "Xaa", ""])   # stop, unknown, selenocysteine, pyrrolysine
    assert protein.layout("M*XUOZ") == "     1  M*XUOZ"

    # --- every residue's mass against Biopython's ProtParam (independent table), alone and in one chain
    from Bio.SeqUtils.ProtParam import ProteinAnalysis
    all20 = "ACDEFGHIKLMNPQRSTVWY"
    assert protein.mass(all20) == pytest.approx(ProteinAnalysis(all20).molecular_weight(), abs=0.05)
    for a in all20:
        assert protein.mass(a) - 18.0153 == pytest.approx(ProteinAnalysis(a).molecular_weight() - 18.015, abs=0.01), a

    # --- charge at each side chain's own pKa, by hand from the EMBOSS iep table typed here (not read from the module):
    # the side chain is half charged there; the termini (N 8.6, C 3.6) add their own Henderson-Hasselbalch terms
    def n_term(ph):
        return 1 / (1 + 10 ** (ph - 8.6))

    def c_term(ph):
        return 1 / (1 + 10 ** (3.6 - ph))
    for aa, pka in (("K", 10.8), ("R", 12.5), ("H", 6.5)):
        assert protein.charge(aa, pka) == pytest.approx(n_term(pka) + 0.5 - c_term(pka), abs=1e-6), aa
    for aa, pka in (("D", 3.9), ("E", 4.1), ("C", 8.5), ("Y", 10.1)):
        assert protein.charge(aa, pka) == pytest.approx(n_term(pka) - 0.5 - c_term(pka), abs=1e-6), aa
    assert protein.isoelectric_point("G") == pytest.approx((8.6 + 3.6) / 2, abs=0.01)

    # --- offset_of by hand: a block of ten takes 10 characters (30 with three letters) and a space
    assert [protein.offset_of(i) for i in (0, 10, 50)] == [(0, 8), (0, 19), (1, 8)]
    assert [protein.offset_of(i, cell=3) for i in (0, 1, 10, 50)] == [(0, 8), (0, 12), (0, 49), (1, 8)]
    assert [protein.index_at(o, 0, cell=3) for o in (46, 47, 48, 49)] == [9, 9, 10, 10]   # (the gap is its name's; the space is the next block's)  # (the space is the next block's)
