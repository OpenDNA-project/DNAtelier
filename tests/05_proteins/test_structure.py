"""3D structure: sources and cache, the viewer page's safety, and reading a PDB text."""

import json
import math
import os
import sys
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
ROOT = Path(__file__).resolve().parents[2]

import pytest
import structure
from structure import StructureError

PROTEIN = "TTCCPSIVARSNFNVCRLPGTPEALCATYTGCIIIPGATCPGDYAN"


def atom(i, b):
    return f"ATOM  {i:5d}  CA  THR A{i:4d}      -8.418  -7.381   3.408  1.00{b:6.2f}           C  "


def line(serial, res, chain, num, xyz, b=50.0, name="CA", record="ATOM  ", element="C"):
    """One atom record, in the PDB's columns."""
    return (f"{record}{serial:5d}  {name:<3s} {res} {chain}{num:4d}    {xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}  1.00{b:6.2f}"
            f"          {element:>2s}")


def pdb(b):
    return "\n".join(atom(i, b) for i in range(1, 4)) + "\n"


class Net:
    """A fake of structure.fetch: answers by address, and remembers what was asked."""

    def __init__(self, esm=0.5, pdb_hits=True):
        self.calls, self.esm, self.pdb_hits = [], esm, pdb_hits

    def __call__(self, url, data=None, headers=None, timeout=30):
        self.calls.append(url)
        if "alphafold.ebi.ac.uk/api" in url:
            if url.endswith("/BADACC1"):
                raise StructureError("alphafold.ebi.ac.uk answered 404 Not Found.")
            return json.dumps([{"modelEntityId": "AF-P1-F1", "globalMetricValue": 91.5, "pdbUrl": "https://alphafold.ebi.ac.uk/files/x.pdb"}]).encode()
        if url.endswith("x.pdb"):
            return pdb(91.5).encode()
        if "search.rcsb.org" in url and json.loads(data)["query"]["type"] == "group":   # the entries mapped to a UniProt accession
            nodes = json.loads(data)["query"]["nodes"]
            assert nodes[0]["parameters"]["value"] == "P12345" and nodes[1]["parameters"]["value"] == "UniProt"
            return json.dumps({"result_set": [{"identifier": "3DEF"}, {"identifier": "1ABC"}], "total_count": 7}).encode()
        if "data.rcsb.org/graphql" in url and "entity_poly" in json.loads(data)["query"]:   # the linked entries, with their chains
            asked = json.loads(data)["query"]
            assert "1ABC" in asked and "3DEF" in asked and asked.count("1ABC") == 1, "each entry asked about once"

            def entity(seq, chains, organism):
                return {"entity_poly": {"pdbx_seq_one_letter_code_can": seq}, "rcsb_entity_source_organism": [{"ncbi_scientific_name": organism}],
                        "rcsb_polymer_entity_container_identifiers": {"auth_asym_ids": chains}}
            return json.dumps({"data": {"entries": [
                {"rcsb_id": "1ABC", "struct": {"title": "Unrelated"}, "exptl": [{"method": "X-RAY DIFFRACTION"}],
                 "rcsb_entry_info": {"resolution_combined": [2.0]}, "polymer_entities": [entity("GGGGGGGG", ["A"], "Mus musculus")]},
                {"rcsb_id": "3DEF", "struct": {"title": "The protein in a complex"}, "exptl": [{"method": "ELECTRON MICROSCOPY"}],
                 "rcsb_entry_info": {"resolution_combined": [3.1]},
                 "polymer_entities": [entity("WWWWWWWWWW", ["X"], "Homo sapiens"), entity(PROTEIN[10:], ["B", "D"], "Crambe hispanica")]},
            ]}}).encode()
        if "search.rcsb.org" in url:
            body = json.loads(data)
            assert body["query"]["parameters"]["value"] == PROTEIN and body["query"]["parameters"]["identity_cutoff"] in (0.9, 0.5)
            match = {"sequence_identity": 0.95, "query_beg": 1, "query_end": len(PROTEIN) // 2}
            found = [{"identifier": "1ABC_1", "score": 1.0, "services": [{"nodes": [{"match_context": [match]}]}]},
                     {"identifier": "2XYZ_2", "score": 0.8},             # no match context: the score stands for the identity
                     {"identifier": "1ABC_2", "score": 0.7},             # the same entry again: listed once
                     {"identifier": "../etc_1", "score": 0.6}]           # not a PDB code: left out
            return json.dumps({"result_set": found, "total_count": 40}).encode() if self.pdb_hits else b""
        if "data.rcsb.org/graphql" in url:
            assert "1ABC" in json.loads(data)["query"]
            return json.dumps({"data": {
                "entries": [{"rcsb_id": "1ABC", "struct": {"title": "Crambin"}, "exptl": [{"method": "X-RAY DIFFRACTION"}],
                             "rcsb_entry_info": {"resolution_combined": [1.5]}}],
                "polymer_entities": [{"rcsb_id": "1ABC_1", "rcsb_entity_source_organism": [{"ncbi_scientific_name": "Crambe hispanica"}],
                                      "rcsb_polymer_entity_container_identifiers": {"auth_asym_ids": ["A", "B"]}}]}}).encode()
        if "files.rcsb.org" in url:
            return pdb(12.0).encode()
        if "esmatlas" in url:
            assert data.decode() == PROTEIN
            return pdb(self.esm).encode()
        raise AssertionError(url)


def clean_cache():
    for f in structure.cache_dir().iterdir():
        f.unlink()


@pytest.fixture
def net(monkeypatch):
    fake = Net()
    monkeypatch.setattr(structure, "fetch", fake)
    clean_cache()   # a clean cache for each test
    return fake


def test_05_02_structure_sources_cache_and_auto_order(net, monkeypatch, tmp_path):
    """Each structure source and its input checks, the cache, Auto's order (AlphaFold DB first; PDB then ESMFold without an
    accession), what the cache holds asked without the network, Auto reporting every failure, and the local command."""
    # --- each source ---
    af = structure.get(PROTEIN, "AlphaFold DB", "p12345")
    assert af.plddt and af.source == "AlphaFold DB" and "AF-P1-F1" in af.detail and not af.cached
    entry = structure.get(PROTEIN, "PDB")
    assert not entry.plddt and "1ABC" in entry.detail
    esm = structure.get(PROTEIN, "ESMFold")
    assert esm.plddt and structure.mean_bfactor(esm.pdb) == pytest.approx(50.0), "the 0-1 values are given as 0-100"
    atom = lambda bfactor: "ATOM".ljust(12) + " CA ".ljust(48) + bfactor   # (the name in columns 13-16, the B-factor in 61-66)
    assert structure.mean_bfactor("\n".join([atom(" 40.00"), atom("   n/a"), atom(" 60.00"), "ATOM      1  CA"])) == pytest.approx(50.0)
    assert structure.mean_bfactor(atom("   n/a")) is None, "a line with no number there is left out, not an error"
    with pytest.raises(StructureError, match="UniProt accession"):
        structure.get(PROTEIN, "AlphaFold DB", "")
    with pytest.raises(StructureError, match="25 amino acids"):
        structure.get("MKWV", "PDB")
    with pytest.raises(StructureError, match="up to 400"):
        structure.get("A" * 401, "ESMFold")
    with pytest.raises(StructureError, match="not amino acids"):
        structure.get("MKWV1*B", "ESMFold")
    with pytest.raises(StructureError, match="404"):
        structure.get(PROTEIN, "AlphaFold DB", "BADACC1")
    # --- cache and Auto's order ---
    clean_cache()
    net.calls.clear()
    first = structure.get(PROTEIN, "Auto", "P12345")          # AlphaFold DB comes first
    assert first.source == "AlphaFold DB" and net.calls[0].endswith("/P12345")
    net.calls.clear()
    again = structure.get(PROTEIN, "Auto", "P12345")
    assert again.cached and again.source == "AlphaFold DB" and not net.calls, "the cache answers without the network"
    assert not structure.get(PROTEIN, "Auto", "P12345", use_cache=False).cached and net.calls
    # --- the cache is keyed by protein, source and (for AlphaFold DB) accession: another request never gets this one's result ---
    other = PROTEIN[:-1] + "G"                                  # one amino acid different
    net.calls.clear()
    assert not structure.get(other, "AlphaFold DB", "P12345").cached and net.calls[0].endswith("/P12345"), "same source, other protein: asked afresh"
    net.calls.clear()
    assert structure.get(other, "AlphaFold DB", "P12345").cached and not net.calls, "the identical request hits the cache"
    assert structure.get(PROTEIN, "AlphaFold DB", "P12345").cached, "and the first protein's entry was not overwritten"
    net.calls.clear()
    assert not structure.get(PROTEIN, "AlphaFold DB", "Q99999").cached and net.calls[0].endswith("/Q99999"), "same protein, other accession"
    for name, plddt in (("PDB", False), ("ESMFold", True)):     # same protein, other source: the AlphaFold entry is not handed back
        net.calls.clear()
        fresh = structure.get(PROTEIN, name)
        assert not fresh.cached and fresh.source == name and fresh.plddt is plddt and net.calls, name
        net.calls.clear()
        assert structure.get(PROTEIN, name).cached and not net.calls, name
        assert structure.get(PROTEIN, "AlphaFold DB", "P12345").source == "AlphaFold DB"
    # --- Auto without an accession falls through ---
    clean_cache()
    net.calls.clear()
    net.pdb_hits = False
    result = structure.get(PROTEIN, "Auto")
    assert result.source == "ESMFold" and any("search.rcsb.org" in u for u in net.calls) and not any("alphafold" in u for u in net.calls)
    # --- what the cache already holds, asked without the network (the Protein panel shows it at once) ---
    net.calls.clear()
    assert structure.in_cache(PROTEIN, "").source == "ESMFold" and not net.calls
    structure.get(PROTEIN, "AlphaFold DB", "P12345")
    assert structure.in_cache(PROTEIN, "P12345").source == "AlphaFold DB", "in Auto's order"
    assert structure.in_cache(PROTEIN, "").source == "ESMFold", "an AlphaFold DB model needs its accession"
    assert structure.in_cache(PROTEIN[:-1] + "G", "P12345") is None and structure.in_cache("MKW1", "") is None, \
        "another protein, or letters that are not amino acids: nothing"
    # --- Auto reports every failure ---
    def down(url, data=None, headers=None, timeout=30):
        raise StructureError("no network")
    monkeypatch.setattr(structure, "fetch", down)
    clean_cache()
    with pytest.raises(StructureError) as error:
        structure.get(PROTEIN, "Auto")
    assert "No structure found" in str(error.value) and "PDB:" in str(error.value) and "ESMFold:" in str(error.value)
    # --- local command ---
    script = tmp_path / "fold.py"
    script.write_text("import sys\nopen(sys.argv[2], 'w').write(open(sys.argv[1]).read().count('A') * 'x' and "
                      f"{pdb(80.0)!r})\n")
    command = f'"{sys.executable}" "{script}" {{fasta}} {{pdb}}'
    result = structure.get(PROTEIN, "Local command", command=command)
    assert result.source == "Local command" and "ATOM" in result.pdb
    with pytest.raises(StructureError, match="needs {fasta}"):
        structure.get(PROTEIN, "Local command", command="echo hi")
    with pytest.raises(StructureError, match="wrote no PDB"):
        structure.get(PROTEIN, "Local command", command=f'"{sys.executable}" -c "pass" {{fasta}} {{pdb}}')


def test_05_03_structure_page_script_safety_and_alphafold_reply_not_followed(monkeypatch):
    """The 3D viewer page: names escaped, a stray </script> in the details or the PDB cannot end the page script; an AlphaFold
    reply pointing at another address is not followed. Also the UniProt accession read from a feature."""
    # --- accession and page ---
    assert structure.accession_of([("label", "x"), ("db_xref", "UniProtKB/Swiss-Prot:P69905")]) == "P69905"
    assert structure.accession_of([("db_xref", "GeneID:1")]) == ""
    s = structure.Structure(pdb(90.0), "AlphaFold DB", "detail </script> here", True)
    html = structure.viewer_html(s, "My <protein>")
    assert "$3Dmol" in html and "ATOM" in html and "My &lt;protein&gt;" in html
    assert html.count("</script>") == 2, "a stray </script> in the data cannot end a script early"
    # --- an AlphaFold reply pointing elsewhere is not followed ---
    # (another scheme, another host, a look-alike host, AlphaFold only in the query string, plain http)
    for elsewhere in ("file:///C:/Windows/win.ini", "https://evil.example.com/x.pdb", "http://alphafold.ebi.ac.uk/files/x.pdb",
                      "https://alphafold.ebi.ac.uk.evil.example.com/x.pdb", "https://evil.example.com/?https://alphafold.ebi.ac.uk/"):
        calls = []

        def fake(url, data=None, headers=None, timeout=30, elsewhere=elsewhere):
            calls.append(url)
            return json.dumps([{"modelEntityId": "AF-X", "pdbUrl": elsewhere}]).encode()
        monkeypatch.setattr(structure, "fetch", fake)
        with pytest.raises(StructureError, match="somewhere else"):
            structure.from_alphafold("P12345")
        assert len(calls) == 1, f"only the API address was fetched, never {elsewhere}"
    # --- a closing script tag in the PDB cannot end the page script ---
    s = structure.Structure(pdb(90.0) + "REMARK </script><script>alert(1)</script>\n", "ESMFold", "d", True)
    html = structure.viewer_html(s, "t")
    assert "<script>alert(1)" not in html and html.count("</script>") == 2


def test_05_04_pdb_entries_and_the_model_read_from_a_pdb_text(net):
    """PDB search lists each entry once with its identity, coverage and details and gets the one picked (requests say program and
    version); linked entries (feature links and UniProt mapping) compared on their best chain, closest first; the model of a PDB
    text (first model, ligands and water apart, helices and sheets from alpha carbons) and the protein's residues found on chains
    with their own numbering, a missing residue and a substitution."""
    # --- PDB search
    assert structure.USER_AGENT.startswith("DNAtelier/") and structure.USER_AGENT != "DNAtelier"
    hits = structure.search_pdb(PROTEIN)
    assert [h.entry for h in hits] == ["1ABC", "2XYZ"]
    assert hits.total == 38, "the PDB has 40 matches and sent 4: the 36 not sent are counted, so the window can say the list stopped"
    first = hits[0]
    assert (first.identity, round(first.covered, 2), first.title, first.organism, first.chains, first.resolution) == \
        (0.95, 0.5, "Crambin", "Crambe hispanica", "A, B", 1.5)
    assert hits[1].identity == 0.8 and hits[1].title == "", "an entry the data API did not describe is still listed"
    found = structure.pdb_entry(first)
    assert found.source == "PDB" and "PDB 1ABC: Crambin" in found.detail and "95% identity" in found.detail and "chains A, B" in found.detail
    assert found.info == {"Protein": "Crambin", "Source": "RCSB PDB (experimental)", "Entry": "1ABC", "Method": "X-ray diffraction",
                          "Resolution": "1.50 Å", "Organism": "Crambe hispanica", "Identity": "95%", "Chain covers": "50% of the protein",
                          "Chains": "A, B", "Link": "https://www.rcsb.org/structure/1ABC"}
    with pytest.raises(StructureError, match="25 amino acids"):
        structure.search_pdb("MKWV")

    # --- linked entries
    quals = [("db_xref", "PDB:1abc"), ("db_xref", "PDB:1ABC"), ("db_xref", "UniProtKB/Swiss-Prot:P12345"), ("db_xref", "PDB:2xyz_A"),
             ("db_xref", "PDB:bad"), ("note", "PDB:9ZZZ")]
    assert structure.pdb_links(quals) == ["1ABC", "2XYZ"]
    assert structure.similarity("MKWHLLEGRS", "KWHLLEGRS") == (1.0, 0.9)
    assert structure.similarity("MKWHLLEGRS", "") == (0.0, 0.0)
    hits = structure.linked_pdb(PROTEIN, ["1ABC"], "P12345")
    assert [h.entry for h in hits] == ["3DEF", "1ABC"], "the entry that holds the protein first"
    assert hits.total == 7, "the PDB maps 7 entries to the accession and sent 2: the 5 not sent are counted"
    best = hits[0]
    assert (best.identity, round(best.covered, 2), best.chains, best.organism, best.title) == \
        (1.0, round((len(PROTEIN) - 10) / len(PROTEIN), 2), "B, D", "Crambe hispanica", "The protein in a complex"), "its best chain counts"
    assert hits[1].identity < 0.5
    assert structure.linked_pdb(PROTEIN) == []
    with pytest.raises(StructureError, match="6 to 10"):
        structure.linked_pdb(PROTEIN, accession="P1")

    # --- the model of a PDB text
    helix = [(2.3 * math.cos(math.radians(100 * i)), 2.3 * math.sin(math.radians(100 * i)), 1.5 * i) for i in range(12)]   # ideal alpha helix

    def strand(z):   # an extended chain, zigzag along x
        return [(3.3 * i, 0.9 if i % 2 else -0.9, z) for i in range(6)]
    lines = [line(i + 1, "ALA", "A", i + 1, p) for i, p in enumerate(helix)]
    lines += [line(100 + i, "VAL", "B", i + 1, p) for i, p in enumerate(strand(30))]
    lines += [line(200 + i, "VAL", "C", i + 1, p) for i, p in enumerate(strand(34.8))]   # beside B: a sheet
    lines += [line(300 + i, "VAL", "D", i + 1, p) for i, p in enumerate(strand(80))]     # alone: a loop
    lines += [line(400, "HEM", "A", 900, (0, 0, 0), name="FE", record="HETATM", element="FE"),
              line(401, "HOH", "A", 901, (1, 1, 1), name="O", record="HETATM", element="O"),
              "ENDMDL", line(500, "ALA", "E", 1, (9, 9, 9))]
    model = structure.read_model("\n".join(lines))
    residues = model.residues
    assert [(m.key, m.atoms) for m in model.ligands] == [("HEM A900", [("FE", "FE", (0.0, 0.0, 0.0))])], "the second model is left out"
    assert [m.key for m in model.water] == ["HOH A901"], "water is kept apart from the ligands"
    ss = {c: "".join(r.ss for r in residues if r.chain == c) for c in "ABCDE"}
    assert ss == {"A": "H" * 12, "B": "EEEEEE", "C": "EEEEEE", "D": "------", "E": ""}
    # --- the protein on three chains: A numbered from 10 without its W and with an A for an L, B whole, C unrelated
    protein = "MKWHLLEGRS"
    three = {one: name for name, one in structure.THREE.items() if name != "MSE"}

    def chain(c, seq, start):
        return [line(i + 1, three[a], c, start + i, (3.8 * i, 0, 0)) for i, a in enumerate(seq)]
    model = structure.read_model("\n".join(chain("A", "MKHLAEGRS", 10) + chain("B", protein, 1) + chain("C", "GGGG", 1))).residues
    found = structure.residue_map(protein, model)
    names = {i: [model[k].chain + model[k].number for k in ks] for i, ks in found.items()}
    assert len(names) == 10 and names[0] == ["A10", "B1"]
    assert names[2] == ["B3"], "W is missing from chain A"
    assert names[5] == ["A14", "B6"], "a substitution keeps its place"
    assert not any(n.startswith("C") for ns in names.values() for n in ns), "a chain that does not match is left out"


def test_05_10_a_complex_is_read_whole_chains_modified_residues_ligands_water_and_partners():
    """A PDB entry of a complex: the protein with a modified residue kept in its chain, a copy of it, a DNA strand and an RNA
    base traced through their phosphorus (the first base of a strand, which has none, through its C4'), a pseudouridine the file's
    MODRES names kept in its RNA chain, a ligand as one molecule with its bonds, an ion, a water, and the names of the
    chains and the ligand from the header; the copy follows the protein, the DNA and RNA chains are its partners."""
    het = "HETATM"
    lines = ["COMPND    MOL_ID: 1;", "COMPND   2 MOLECULE: KINASE A;", "COMPND   3 CHAIN: A, D;", "COMPND   4 MOL_ID: 2;",
             "COMPND   5 MOLECULE: DNA (5'-D(*AP*C)-3');", "COMPND   6 CHAIN: B;",
             "HETNAM     ATP ADENOSINE-5'-TRIPHOSPHATE", "HETNAM     PTR O-PHOSPHOTYROSINE",
             "MODRES 1ABC PSU C " + "   2" + "  " + "  U" + "  PSEUDOURIDINE"]
    for c in "AD":   # M, a phosphotyrosine (a HETATM in the chain), K
        z = 0 if c == "A" else 40
        lines += [line(1, "MET", c, 1, (0, 0, z)), line(2, "MET", c, 1, (0.5, 1.4, z), name="O", element="O"),
                  line(3, "PTR", c, 2, (3.8, 0, z), record=het), line(4, "PTR", c, 2, (4.2, 1.4, z), name="P", record=het, element="P"),
                  line(5, "LYS", c, 3, (7.6, 0, z))]
    lines += [line(10, " DA", "B", 1, (0, 20, 0), name="P", element="P"), line(11, " DA", "B", 1, (1, 21, 0), name="O3'", element="O"),
              line(12, " DC", "B", 2, (6.5, 20, 0), name="P", element="P"),
              line(13, "  U", "C", 1, (0, 30, 0), name="P", element="P"),
              line(14, "PSU", "C", 2, (6, 30, 0), name="P", record=het, element="P"),
              line(15, " DG", "E", 1, (0, 50, 0), name="C4'"),
              line(20, "ATP", "A", 900, (0, 0, 10), name="PG", record=het, element="P"),
              line(21, "ATP", "A", 900, (1.5, 0, 10), name="O1G", record=het, element="O"),
              line(22, "ATP", "A", 900, (5, 0, 10), name="O2G", record=het, element="O"),
              line(23, " MG", "A", 901, (0, 3, 10), name="MG", record=het, element="MG"),
              line(24, "HOH", "A", 902, (0, 6, 10), name="O", record=het, element="O")]
    model = structure.read_model("\n".join(lines))
    rows = [(r.chain, r.number, r.aa, r.kind) for r in model.residues]
    assert rows == [("A", "1", "M", "protein"), ("A", "2", "Y", "protein"), ("A", "3", "K", "protein"),
                    ("D", "1", "M", "protein"), ("D", "2", "Y", "protein"), ("D", "3", "K", "protein"),
                    ("B", "1", "A", "dna"), ("B", "2", "C", "dna"), ("C", "1", "U", "rna"), ("C", "2", "U", "rna"), ("E", "1", "G", "dna")]
    assert model.residues[1].atoms[1] == ("P", "P", (4.2, 1.4, 0.0)), "the phosphotyrosine keeps its atoms"
    assert model.residues[6].ca == (0.0, 20.0, 0.0), "a nucleotide is placed at its phosphorus"
    assert model.residues[10].ca == (0.0, 50.0, 0.0), "a first base without its phosphorus is placed at its C4'"
    assert [len(run) for run in structure.segments(model.residues)] == [3, 3, 2, 2, 1], "6.5 Å from P to P is still one strand"
    atp, mg = model.ligands
    assert (atp.key, atp.full, [a[0] for a in atp.atoms], atp.bonds) == \
        ("ATP A900", "ADENOSINE-5'-TRIPHOSPHATE", ["PG", "O1G", "O2G"], [(0, 1)]), "bonded at 1.5 Å, not at 3.5 Å"
    assert (mg.key, mg.bonds, len(mg.atoms)) == ("MG A901", [], 1)
    assert [w.key for w in model.water] == ["HOH A902"]
    assert model.names == {"A": "KINASE A", "D": "KINASE A", "B": "DNA (5'-D(*AP*C)-3')"}
    to_model = structure.residue_map("MYK", model.residues)
    assert to_model == {0: [0, 3], 1: [1, 4], 2: [2, 5]}, "both copies follow the protein; the bases are not amino acids"
    assert structure.partner_chains(model, to_model) == ["B", "C", "E"]


CIF = """data_binder
loop_
_entity.id
_entity.pdbx_description
1 'Target kinase'
2
;Designed binder
;
loop_
_chem_comp.id
_chem_comp.name
ATP "ADENOSINE-5'-TRIPHOSPHATE"
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.B_iso_or_equiv
_atom_site.auth_seq_id
_atom_site.auth_asym_id
_atom_site.pdbx_PDB_model_num
ATOM   1 C CA . MET A 1 1 0.0 0.0 0.0 90.0 1 A 1
ATOM   2 C CA . LYS A 1 2 3.8 0.0 0.0 80.0 2 A 1
ATOM   3 C CA A GLY B 2 1 0.0 10.0 0.0 70.0 1 BB 1
ATOM   4 C CA B GLY B 2 1 5.0 10.0 0.0 70.0 1 BB 1
HETATM 5 P PG . ATP C . . 5.0 0.0 3.0 40.0 301 C 1
HETATM 6 O "O5'" . ATP C . . 6.5 0.0 3.0 40.0 301 C 1
ATOM   7 C CA . MET A 1 1 99.0 99.0 99.0 10.0 1 A 2
"""


def test_05_19_a_pdb_or_mmcif_file_is_read_to_look_at_with_no_protein_to_match(tmp_path):
    """A PDB file is kept as it is. An mmCIF file (what AlphaFold 3, Boltz and Chai write) becomes the same model: the author's chain names, a
    two-letter chain given a free letter, the names of its molecules (one in a ';' text block) and its ligand (the name quoted, its atom
    name quoted too), the first alternate location and the first model only. With no protein, no chain maps and every chain is a partner."""
    pdb = tmp_path / "one.pdb"
    pdb.write_text(pdb_text := line(1, "MET", "A", 1, (0, 0, 0)) + "\n")
    found = structure.from_file(pdb)
    assert (found.pdb, found.info["Format"], found.plddt, found.info["Protein"]) == (pdb_text, "PDB", False, "one.pdb")
    cif = tmp_path / "binder.cif"
    cif.write_text(CIF)
    found = structure.from_file(cif)
    assert found.info["Format"] == "mmCIF" and found.source == "File"
    model = structure.read_model(found.pdb)
    assert [(r.chain, r.number, r.aa, r.ca, r.b) for r in model.residues] == [
        ("A", "1", "M", (0.0, 0.0, 0.0), 90.0), ("A", "2", "K", (3.8, 0.0, 0.0), 80.0), ("B", "1", "G", (0.0, 10.0, 0.0), 70.0)], \
        "BB is B; alternate B and model 2 are left out"
    assert model.names == {"A": "Target kinase", "B": "Designed binder"}
    atp, = model.ligands
    assert (atp.key, atp.full, [a[:2] for a in atp.atoms]) == ("ATP C301", "ADENOSINE-5'-TRIPHOSPHATE", [("PG", "P"), ("O5'", "O")])
    assert structure.residue_map("", model.residues) == {} and structure.partner_chains(model, {}) == ["A", "B"]
    (tmp_path / "notes.txt").write_text("hello\n")
    with pytest.raises(StructureError, match="neither a PDB file"):
        structure.from_file(tmp_path / "notes.txt")
    wide = CIF.replace("ATOM   7 C CA . MET A 1 1 99.0 99.0 99.0 10.0 1 A 2\n", "") + \
        "HETATM 8 O O . HOH D . . -1234.5 5.0 6.0 30.0 10001 D 1\nHETATM 9 O O . HOH D . . 1.0 2.0 3.0 30.0 -1001 D 1\n"
    water = {w.key: w.atoms[0][2] for w in structure.read_model(structure.pdb_from_cif(wide)).water}
    assert water == {"HOH D10001": (-1234.5, 5.0, 6.0), "HOH D-1001": (1.0, 2.0, 3.0)}, "a number of 5 characters and a coordinate past -999 still fit"
    with pytest.raises(StructureError, match="too long"):
        structure.pdb_from_cif(wide.replace("10001", "100001"))
    (tmp_path / "ligand.pdb").write_text(line(1, "ATP", "A", 1, (0, 0, 0), record="HETATM"))
    assert structure.read_model(structure.from_file(tmp_path / "ligand.pdb").pdb).ligands[0].key == "ATP A1", "HETATM records alone are a structure"
    with pytest.raises(StructureError, match="no atoms"):
        structure.pdb_from_cif("data_x\n_entity.id 1\n")
    with pytest.raises(StructureError, match="not readable"):
        structure.pdb_from_cif("data_x\n_atom_site.id 1\n")
    many = "data_x\nloop_\n_atom_site.label_comp_id\n_atom_site.auth_asym_id\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n" + \
        "".join(f"GLY X{n} 0 0 0\n" for n in range(63))
    with pytest.raises(StructureError, match="63 chains"):
        structure.pdb_from_cif(many)
