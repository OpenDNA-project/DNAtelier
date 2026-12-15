"""Protein domains (app/domains.py): where a domain of amino acids lies on the DNA, and how one is written to a GenBank file and read back."""

import os
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest
from Bio import SeqIO
from dnatelier_core import Document
import domains as dm
import exports
import structure
import tool_settings
import units
from editor import Editor, reverse_complement as rc

# Biopython warns about the width of the LOCUS line we write for short names; the parse itself is right.
pytestmark = pytest.mark.filterwarnings("ignore::Bio.BiopythonParserWarning")

CODON = {"M": "ATG", "K": "AAA", "L": "CTG", "A": "GCT", "G": "GGT", "V": "GTT", "S": "TCT", "T": "ACT", "D": "GAT", "E": "GAA"}


def domain(start, end, name="d", source="UniProt", accession="P12345", type="Domain", xref=""):
    return dm.Domain(name, source, accession, type, start, end, xref=xref)


def test_05_07_a_domain_is_laid_over_the_bases_of_its_amino_acids():
    """Which bases a domain covers, on either strand, in a join, with a frame offset and over the origin of a circle, and in which lane each bar of
    overlapping domains is drawn."""
    # --- a forward CDS at 30..63 (10 amino acids and a stop): amino acids 3 to 5 are the bases 36..44 (0-based, end excluded 45)
    places = dm.codon_places([(30, 63)], 1)
    assert len(places) == 11 and places[0] == (30, 31, 32) and places[10] == (60, 61, 62)
    (bar,) = dm.bars([domain(3, 5)], places, 1)
    assert (bar.first, bar.last, bar.lane, bar.runs) == (2, 4, 0, [(36, 45)])
    assert units.location_text(bar.runs, 1, 200) == "37..45"

    # --- the same CDS on the reverse strand: the first amino acid is at the high end, so amino acids 3 to 5 are at 48..56
    places = dm.codon_places([(30, 63)], -1)
    assert places[0] == (62, 61, 60) and places[2] == (56, 55, 54)
    (bar,) = dm.bars([domain(3, 5)], places, -1)
    assert bar.runs == [(48, 57)] and units.location_text(bar.runs, -1, 200) == "complement(49..57)"

    # --- /codon_start 2: one base before the first codon
    places = dm.codon_places([(30, 64)], 1, 1)
    assert places[0] == (31, 32, 33) and len(places) == 11

    # --- a join: amino acids 2 and 3 are in two pieces; and a codon split between two exons
    places = dm.codon_places([(0, 6), (10, 16)], 1)
    assert dm.bars([domain(2, 3)], places, 1)[0].runs == [(3, 6), (10, 13)]
    assert units.location_text([(3, 6), (10, 13)], 1, 100) == "join(4..6,11..13)"
    places = dm.codon_places([(0, 4), (10, 15)], 1)
    assert places[1] == (3, 10, 11) and dm.bars([domain(2, 2)], places, 1)[0].runs == [(3, 4), (10, 12)]

    # --- across the origin of a 100-base circle: a part goes on past 100; one run is cut at the origin, one that starts past it moves back
    places = dm.codon_places([(90, 106)], 1)
    (bar,) = dm.bars([domain(4, 5)], places, 1, 100)
    assert bar.runs == [(99, 105)] and units.location_text(bar.runs, 1, 100) == "join(100..100,1..5)"
    (bar,) = dm.bars([domain(5, 5)], places, 1, 100)
    assert bar.runs == [(2, 5)] and units.location_text(bar.runs, 1, 100) == "3..5"
    places = dm.codon_places([(90, 106)], -1)
    (bar,) = dm.bars([domain(1, 2)], places, -1, 100)
    assert bar.runs == [(0, 6)], "bases 100..105 of the turned frame are 0..5 of the circle"
    assert units.location_text([(99, 105)], -1, 100) == "complement(join(100..100,1..5))"

    # --- a domain is cut to the protein, and one that starts after its end (or before its first amino acid) is left out
    places = dm.codon_places([(0, 60)], 1)    # 20 codons
    assert dm.bars([domain(18, 40)], places, 1)[0].last == 19 and dm.bars([domain(21, 30)], places, 1) == [] and dm.bars([domain(0, 3)], places, 1) == []

    # --- lanes: an overlapping domain goes in the first lane that is free, the longer of two that start together first
    got = dm.bars([domain(1, 10, "a"), domain(3, 5, "b"), domain(6, 8, "c"), domain(12, 14, "d"), domain(3, 9, "e")], places, 1)
    assert [(b.domain.name, b.lane) for b in got] == [("a", 0), ("e", 1), ("b", 2), ("c", 2), ("d", 0)] and dm.lane_count(got) == 3
    assert dm.lane_count([]) == 0


def circle(protein, strand, turn=30, early=False):
    """The circular plasmid Document with one CDS (labelled cdsX) for `protein` on `strand`, joined across the origin; `early`: a feature
    "early" is added first, so it comes before the CDS in the list (the CDS's index is 1 then)."""
    cds = "".join(CODON[a] for a in protein) + "TAA"
    line = "ATATTATAATTATATA" + (cds if strand > 0 else rc(cds)) + "TTAATATAATTATAAT"
    n = len(line)
    start = 16 - turn                  # the CDS's first base in the turned sequence (0-based)
    stop = start + len(cds)
    seq = line[turn:] + line[:turn]
    doc = Document.new_sequence("c", seq, True)
    if early:
        doc.add_features([("misc_feature", "1..3", [("label", "early")])])
    start %= n
    stop %= n
    where = f"join({start + 1}..{n},1..{stop})" if start > stop else f"{start + 1}..{stop}"
    doc.add_features([("CDS", f"complement({where})" if strand < 0 else where, [("label", "cdsX")])])
    return doc


def test_05_08_a_written_domain_is_a_plain_feature_and_is_recognised_again(tmp_path):
    """The domains of a CDS become misc_features with a label, a plain note, the standard cross-references and the program's own qualifier; the
    file they make is stable, plain to other readers and read back as the same domains; the exports leave out the program's qualifier; a domain
    of another CDS, a damaged one and a second fetch do not show up as extra ones; a fetch of a protein that has changed is hidden."""
    for strand in (1, -1):
        (tmp_path / str(strand)).mkdir()
        round_trip(tmp_path / str(strand), strand)
    previews_follow_their_cds()


def previews_follow_their_cds():
    """Deleting a feature before the CDS, and undoing or redoing that, renumbers the features: the fetched domains stay on their CDS (they
    were kept by its index: they then vanished, or an 'out of date' note appeared on the neighbour), and writing them still works."""
    protein = "MKLAGVSTDEKLAGV"
    ed = Editor(circle(protein, 1, early=True), Path("early.gb"))
    cds = lambda: next(f for f in ed.features if f.kind == "CDS")
    assert [f.label for f in ed.features] == ["early", "cdsX"] and cds().index == 1
    ed.set_domain_preview(cds().index, dm.Preview(protein, [domain(2, 5, "Kinase"), domain(1, 3, "Signal x", type="Signal peptide")]))
    shown = lambda: (len(ed.cds_domains(cds()).domains), ed.cds_domains(cds()).stale, len([i for i in ed.overlay_index if i < 0]))
    assert shown() == (2, False, 2)
    ed.delete_feature(0)
    assert cds().index == 0 and shown() == (2, False, 2), "the CDS is feature 0 now: its domains are still shown"
    ed.undo()
    assert cds().index == 1 and shown() == (2, False, 2)
    ed.redo()
    assert cds().index == 0 and shown() == (2, False, 2)
    ed.undo()
    assert ed.write_domains(cds().index) == 2 and sorted(f.label for f in ed.features) == ["Kinase", "Signal x", "cdsX", "early"] and not ed.domain_previews


def round_trip(tmp_path, strand):
    protein = "MKLAGVSTDEKLAGV"
    doc = circle(protein, strand)
    path = tmp_path / "d.gb"
    ed = Editor(doc, path)
    (cds,) = [f for f in ed.features if f.kind == "CDS"]
    assert protein in "".join(exports.protein_of(doc, cds)) and ed.cds_domains(cds).domains == []
    fetched = [domain(2, 5, "Kinase"), domain(4, 9, "Pfam name", "Pfam", "PF00069", "domain", xref="IPR000719"), domain(1, 3, "Signal x", type="Signal peptide")]
    ed.set_domain_preview(cds.index, dm.Preview(protein, fetched))
    assert len(ed.cds_domains(cds).domains) == 3 and len([i for i in ed.overlay_index if i < 0]) == 3, "shown, not yet in the file"

    # --- clicking a fetched domain in the sequence view selects exactly its bases (the codons of its amino acids), replacing the selection
    n, places = doc.length, dm.places_of(doc, cds)
    for i, over in ed.overlay_index.items():
        d = next(d for d in fetched if d.name == over.label)
        ed.select(0, 1)
        ed.select_feature(i)
        assert {p % n for p in range(ed.start, ed.end)} == {p % n for cod in places[d.start - 1:d.end] for p in cod} and ed.current_feature is None, over.label

    # --- written: one undo step, three features, the preview is gone and the CDS stays the selected feature (the Protein view stays on it)
    assert ed.write_domains(cds.index) == 3 and cds.label not in ed.domain_previews and ed.current_feature == cds.index
    marks = [f for f in ed.features if f.kind == "misc_feature"]
    assert sorted(f.label for f in marks) == ["Kinase", "Pfam name", "Signal x"] and all(f.strand == strand for f in marks)
    pf = next(f for f in marks if f.label == "Pfam name")
    q = dict((k, v) for k, v in pf.qualifiers if k != "db_xref")
    assert q[dm.DOMAIN_KEY] == "source=Pfam;acc=PF00069;type=domain;aa=4-9;cds=cdsX" and "amino acids 4-9 of CDS cdsX" in q["note"] and "data from Pfam, through InterPro" in q["note"]
    assert [v for k, v in pf.qualifiers if k == "db_xref"] == ["PFAM:PF00069", "InterPro:IPR000719"]
    want = sorted(g.key for g in fetched)
    assert sorted(d.key for d in ed.cds_domains(cds).domains) == want and all(d.written for d in ed.cds_domains(cds).domains)

    # --- the bases are the bases of those amino acids (read from the sequence: the domain's amino acids spell the protein's letters)
    for f in marks:
        d = next(d for d in ed.cds_domains(cds).domains if d.name == f.label)
        assert sum(e - s for s, e in f.spans) == 3 * d.length, f.label

    # --- the file: byte for byte, and a plain misc_feature to another reader
    doc.save_genbank(str(path))
    back = Document(str(path))
    again = tmp_path / "again.gb"
    back.save_genbank(str(again))
    assert path.read_bytes() == again.read_bytes(), "load and save again must not change the file"
    with open(path, encoding="utf-8") as fh:
        rec = SeqIO.read(fh, "genbank")
    plain = [f for f in rec.features if f.type == "misc_feature"]
    assert len(plain) == 3 and {f.location.strand for f in plain} == {strand}
    assert any(f.qualifiers.get("db_xref") == ["PFAM:PF00069", "InterPro:IPR000719"] for f in plain)
    ed2 = Editor(back, path)
    (cds2,) = [f for f in ed2.features if f.kind == "CDS"]
    assert sorted(d.key for d in ed2.cds_domains(cds2).domains) == want

    # --- the exports leave the program's own qualifier out and keep the cross-references and the note
    for text in (exports.tbl_text(ed2), exports.gff3_text(ed2)):
        assert dm.DOMAIN_KEY not in text and "PF00069" in text and "amino acids 4-9 of CDS cdsX" in text

    # --- a second fetch shows nothing twice; a fetch for a protein that has changed is hidden and said to be out of date
    again_fetched = dm.Preview(protein, fetched + [domain(6, 7, "New one")])
    ed2.set_domain_preview(cds2.index, again_fetched)
    got = ed2.cds_domains(cds2)
    assert sorted(d.name for d in got.domains) == ["Kinase", "New one", "Pfam name", "Signal x"] and not got.stale
    places = dm.places_of(back, cds2)
    shown, stale = dm.of_cds(ed2.features, cds2, places, back.length, protein[:-1], {cds2.label: again_fetched}, "cdsX")
    assert stale and sorted(d.name for d in shown) == ["Kinase", "Pfam name", "Signal x"], "the written ones stay, the fetched one is hidden"

    # --- what the window and the command line both say: which domains are new, why there is nothing to show, where the accession comes from
    found = dm.Found("P12345", fetched)
    assert [d.name for d in dm.new_domains(fetched, [fetched[0]])] == ["Pfam name", "Signal x"]
    assert dm.nothing_new(found, [], ["UniProt"]).startswith("Every domain listed") and dm.nothing_new(found, fetched, ["UniProt"]) == ""
    assert dm.nothing_new(dm.Found("P12345"), [], ["UniProt", "Pfam"]) == "P12345 has no domain of the sources used (UniProt and Pfam)."
    own = [("db_xref", "UniProtKB/Swiss-Prot:P1")]
    assert structure.accession_for(own) == ("P1", "the CDS's db_xref") and structure.accession_for(own, "q2") == ("q2", "command line")
    assert structure.accession_for([]) == ("", "none")

    # --- a domain of another CDS, and a damaged qualifier, are not this CDS's
    f = next(f for f in ed2.features if f.label == "Kinase")
    assert dm.feature_domain(f, places, back.length, "other") is None and dm.feature_domain(f, places, back.length, "cdsX").start == 2
    named = [("misc_feature", "1..3", [("label", "k"), (dm.DOMAIN_KEY, "source=UniProt;acc=P1;type=domain;aa=1-1;cds=eilR_x_1")])]
    back.add_features(named)
    (k,) = [g for g in back.features() if g.label == "k"]
    assert dm.feature_domain(k, [(1, 2, 3)], back.length, "eilR_x_1") is not None and dm.feature_domain(k, [(1, 2, 3)], back.length, "eilR_x 1") is not None
    assert dm.feature_domain(k, [(1, 2, 3)], back.length, "eilR_x") is None, "a CDS label with an underscore is found again (the qualifier holds it as one word)"
    for bad in ("nonsense", "", "source=Foo;acc=X;type=d;aa=1-2", "source=UniProt;acc=X;type=d;aa=5-2", "source=UniProt;acc=X;type=d;aa=0-2", "source=UniProt;type=d;aa=1-2"):
        assert dm.parse_qualifier(bad) is None, bad
    assert dm.parse_qualifier("source=UniProt;acc=P1;type=Zinc_finger;aa=3-9;cds=my_cds") == {"source": "UniProt", "acc": "P1", "type": "Zinc finger", "start": 3, "end": 9, "cds": "my_cds"}

    # --- a source switched off in Settings hides its fetched domains (the written ones stay)
    with tool_settings.override({(dm.TOOL, dm.KEY["Pfam"]): False}):
        assert [d.name for d in dm.of_cds([], cds2, places, back.length, protein, {cds2.label: again_fetched}, "cdsX")[0]] == ["Kinase", "Signal x", "New one"]
