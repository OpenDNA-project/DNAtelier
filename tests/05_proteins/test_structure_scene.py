"""The 3D view's rules, below the window: the binding site of a ligand, and what the scene draws for a model and a view state."""
import structure
from structure import Model, Molecule, Residue


def residue(chain, number, aa, x, atoms=(), kind="protein", ss="-", b=50.0):
    """A residue with its alpha carbon at (x, 0, 0) and `atoms` [(name, element, (dx, dy, dz))] placed from it."""
    ca = (float(x), 0.0, 0.0)
    return Residue(chain, str(number), aa, b, ca, [("CA", "C", ca)] + [(n, e, (x + d[0], d[1], d[2])) for n, e, d in atoms], ss, kind)


def test_05_11_the_binding_site_of_a_ligand_is_what_lies_within_the_radius_split_by_chain():
    """Any atom within the radius of any atom of the ligand counts, alpha carbon or side chain; a residue of the protein, one of a
    partner chain and another ligand are found, those just beyond are not."""
    model = Model(
        [residue("A", 1, "M", 0),                                          # CA 10.8 Å from PG: out
         residue("A", 2, "K", 10, [("NZ", "N", (0, 0, 5.0))]),            # its NZ 4.9 Å from the ligand: in
         residue("A", 3, "G", 20),
         residue("B", 1, "D", 6, [("OD1", "O", (0, 0, 4.0))]),           # partner chain, its OD1 at 5.0 Å: in (the limit counts)
         residue("B", 2, "E", 30)],
        [Molecule("ATP", "A", "900", [("PG", "P", (6.0, 0.0, 9.0)), ("O1G", "O", (10.0, 0.0, 9.9))]),
         Molecule("MG", "A", "901", [("MG", "MG", (6.0, 0.0, 13.9))]),    # 4.9 Å from PG: in
         Molecule("CL", "A", "902", [("CL", "CL", (6.0, 0.0, 14.1))])],   # 5.1 Å: out
        [], {})
    assert structure.binding_site(model, "ATP A900", 5.0) == ({1, 3}, {"MG A901"})
    assert structure.binding_site(model, "ATP A900", 11.0)[0] == {0, 1, 3}, "a wider radius takes more"


# ---- the scene: a chain A of three residues (a helix, a lysine, a serine), a partner chain B, a ligand, an ion and a water ----
from structure_scene import GREY, State, scene  # noqa: E402

BACKBONE = [("N", "N", (-1.2, 0.8, 0)), ("O", "O", (1.0, 1.2, 0)), ("CB", "C", (0, -1.5, 0))]   # 1.4-1.6 Å from the CA: bonded


def model_():
    res = [residue("A", 1, "M", 0, BACKBONE, ss="H", b=95), residue("A", 2, "K", 3.8, BACKBONE, ss="H", b=60),
           residue("A", 3, "S", 7.6, BACKBONE, b=30), residue("B", 1, "D", 20, BACKBONE), residue("B", 2, "E", 23.8, BACKBONE)]
    ligands = [Molecule("HEM", "A", "900", [("C1", "C", (0, 9, 0)), ("FE", "FE", (1.5, 9, 0))], [(0, 1)]),
               Molecule("ZN", "A", "901", [("ZN", "ZN", (5, 9, 0))])]
    return Model(res, ligands, [Molecule("HOH", "A", "902", [("O", "O", (9, 9, 0))])], {})


def kinds(sc, owner):
    return {p[0] for p in sc.pieces if p[-1] == owner}


def atom_colours(sc, k):
    return {name: colour for owner, name, _, _, colour in sc.atoms if owner == k}


def test_05_12_each_style_draws_its_own_kind_of_parts_and_ligands_keep_theirs():
    """Cartoon: ribbons on the helix, a tube on the coil; Tube and Lines: the backbone only; Sticks and Ball-and-stick: atoms and
    bonds; Spacefill: atoms as large as their element; the ligand stays ball-and-stick and the ion one sphere in every style;
    the water only when it is shown."""
    m = model_()
    cartoon = scene(m, State(style="Cartoon"))
    assert kinds(cartoon, 0) == {"ribbon"} and kinds(cartoon, 2) == {"tube"} and not cartoon.atoms
    assert kinds(scene(m, State(style="Tube")), 0) == {"tube"}
    assert kinds(scene(m, State(style="Lines")), 0) == {"line"}
    sticks = scene(m, State(style="Sticks"))
    assert kinds(sticks, 1) == {"stick", "ball"} and len(atom_colours(sticks, 1)) == 4
    balls = {p[2] for p in scene(m, State(style="Ball-and-stick")).pieces if p[0] == "ball" and p[-1] == 1}
    assert balls == {0.4}
    spacefill = scene(m, State(style="Spacefill"))
    assert kinds(spacefill, 1) == {"ball"}
    assert {round(p[2], 2) for p in spacefill.pieces if p[-1] == 1} == {1.7, 1.55, 1.52}, "C, N and O at their van der Waals radii"
    for style in ("Cartoon", "Spacefill"):
        sc = scene(m, State(style=style))
        assert kinds(sc, "HEM A900") == {"ball", "stick"}
        assert [p[2] for p in sc.pieces if p[-1] == "ZN A901"] == [1.0]
        assert kinds(sc, "HOH A902") == set()
    assert kinds(scene(m, State(water=True)), "HOH A902") == {"ball"}
    assert kinds(scene(m, State(hidden=frozenset({"B", "HEM A900"}))), 3) == set() and \
        kinds(scene(m, State(hidden=frozenset({"HEM A900"}))), "HEM A900") == set(), "hidden chains and ligands are not drawn"


def test_05_13_each_colouring_gives_its_colour_to_a_known_residue():
    """Confidence: AlphaFold's bands (rainbow when there is no pLDDT); Rainbow from blue (first) to red (last); Chain; Secondary
    structure; B-factor from blue (lowest) to red (highest); the amino-acid schemes; a single colour picked."""
    m = model_()
    colour = lambda colouring, k, **kw: scene(m, State(colouring=colouring, **kw)).trace[k]
    assert (colour("Confidence", 0, plddt=True), colour("Confidence", 1, plddt=True), colour("Confidence", 2, plddt=True)) == \
        ("#0053D6", "#FFDB13", "#FF7D45")
    assert colour("Confidence", 0) == colour("Rainbow", 0) == "#6746eb", "hue 252° (blue), 70 % saturation, 92 % value"
    assert colour("Rainbow", 4) == "#eb4646", "the last residue red"
    assert (colour("Chain", 0), colour("Chain", 3)) == ("#4E79A7", "#F28E2B")
    assert (colour("Secondary structure", 0), colour("Secondary structure", 2)) == ("#D6457A", "#9AA0A6")
    assert (colour("B-factor", 2), colour("B-factor", 0)) == ("#2c7bb6", "#d7191c"), "B 30 is the lowest, 95 the highest"
    assert (colour("Property", 1), colour("Charge", 0)) == ("#7B7BFF", "#C8C8C8")
    assert colour("Single colour", 1, single="#123456") == "#123456"
    assert colour("Single colour", 1, single="not a colour") == State().single


def test_05_14_by_element_recolours_nitrogen_oxygen_and_sulphur_but_not_carbon():
    m = model_()
    on = atom_colours(scene(m, State(style="Sticks", colouring="Chain")), 0)
    assert on == {"CA": "#4E79A7", "CB": "#4E79A7", "N": "#3050F8", "O": "#E03030"}
    off = atom_colours(scene(m, State(style="Sticks", colouring="Chain", by_element=False)), 0)
    assert set(off.values()) == {"#4E79A7"}


def test_05_15_the_highlight_greys_only_the_rest_and_changes_no_width():
    m = model_()
    plain, lit = scene(m, State(colouring="Chain")), scene(m, State(colouring="Chain", highlight=frozenset({1})))
    assert lit.trace == {0: GREY, 1: "#4E79A7", 2: GREY, 3: GREY, 4: GREY}
    assert {p[0] for p in lit.pieces if p[-1] == "HEM A900"} == {"ball", "stick"} and \
        all(p[-2] == GREY for p in lit.pieces if p[-1] == "HEM A900"), "a ligand not highlighted is grey too"
    shape = lambda sc: [p[:-2] for p in sc.pieces]   # everything but the colour and the owner
    assert shape(plain) == shape(lit) and not lit.atoms, "same parts, same widths; no atoms appear"
    both = scene(m, State(colouring="Chain", highlight=frozenset({1, 4}), ligands_lit=frozenset({"HEM A900"})))
    assert both.trace[4] == "#F28E2B" and GREY not in {p[-2] for p in both.pieces if p[-1] == "HEM A900"}


def test_05_16_side_chains_add_the_atoms_of_the_highlighted_residues_only():
    m = model_()
    sc = scene(m, State(highlight=frozenset({1}), side_chains=True))
    assert {owner for owner, *_ in sc.atoms} == {1} and kinds(sc, 1) == {"ribbon", "stick", "ball"}
    assert not scene(m, State(side_chains=True)).atoms, "nothing highlighted, no atoms"


def test_05_17_labels_name_the_highlighted_residues_and_ligands_and_thin_out_past_30():
    m = model_()
    sc = scene(m, State(highlight=frozenset({0, 1, 3}), ligands_lit=frozenset({"HEM A900"}), labels=True,
                        partners=frozenset({"B"})))
    assert sorted(text for _, text in sc.labels) == ["B:D1", "HEM A900", "K2", "M1"]
    assert not scene(m, State(highlight=frozenset({0}))).labels, "only with the Labels switch"
    long = Model([residue("A", n + 1, "G", 3.8 * n) for n in range(40)], [], [], {})
    picked = frozenset(range(40)) - {20}   # two runs of 20 and 19 residues
    assert sorted(t for _, t in scene(long, State(highlight=picked, labels=True)).labels) == ["G1", "G20", "G22", "G40"]
    few = frozenset(range(10)) | frozenset(range(15, 30))   # 25 labels: each one
    assert len(scene(long, State(highlight=few, labels=True)).labels) == 25


def test_05_18_past_the_atom_limit_sticks_still_draw_with_a_warning():
    m = model_()
    sc = scene(m, State(style="Sticks", atom_limit=10))
    assert "20 atoms" in sc.warning and "slow" in sc.warning and len(sc.atoms) == 20
    assert scene(m, State(style="Sticks")).warning == "" and scene(m, State(atom_limit=10)).warning == "", \
        "under the limit, or a style without atoms: no warning"
