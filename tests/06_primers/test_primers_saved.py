"""Primers survive a save and a reload."""

import os
import tempfile
from pathlib import Path
import pytest

os.environ["OPENDNA_DATA_DIR"] = tempfile.mkdtemp(prefix="opendna_test_")
ROOT = Path(__file__).resolve().parents[2]

from opendna_core import Document
import primer_db
from editor import Editor, primer_sequence
from sample_files import DNA_FILE as PLASMID_DNA

# Biopython warns about the width of the LOCUS line we write for short names; the parse itself is right.
pytestmark = pytest.mark.filterwarnings("ignore::Bio.BiopythonParserWarning")


@pytest.fixture(autouse=True)
def private_primer_db(tmp_path, monkeypatch):
    monkeypatch.setattr(primer_db, "_db", primer_db.PrimerDB(tmp_path / "primers.tsv"))


# ---- qualifiers ------------------------------------------------------------------------------------------------------------

def primer_features(doc):
    return [(f.label, primer_sequence(f), f.location) for f in doc.features() if f.kind == "primer_bind"]


def test_06_22_primers_survive_save(tmp_path):
    """primer_bind features keep name and sequence; the primers of a .dna file survive a save as GenBank; the primers of the
    database are written by the Editor (only those imported to the file) and read back, adding no undo step."""
    # --- primer_bind features keep name and sequence
    doc = Document.new_sequence("p", "ACGTTGCATGCCGATTAGCCAAGTTGCCATG" * 4, False)
    given = [
        ("primer_bind", "5..24", [("label", "fwd"), ("note", "sequence: TTTTTACGTTGCATGCCGATTAG")]),
        ("primer_bind", "complement(60..80)", [("label", "rev"), ("note", "sequence: cgatccggCATGGCAACTTGGCTAATC")]),
    ]
    out = tmp_path / "p.gb"
    doc.save_genbank(out, given)                                      # the app passes the current primer sites like this
    assert primer_features(Document(out)) == [("fwd", "TTTTTACGTTGCATGCCGATTAG", "5..24"),
                                              ("rev", "cgatccggCATGGCAACTTGGCTAATC", "complement(60..80)")]
    assert len(doc.features()) == 0, "the document itself does not get the primer sites"

    # --- Benchling writes a primer as the feature type `primer` (not a GenBank key): read as primer_bind, saved as primer_bind
    bench = tmp_path / "benchling.gb"
    bench.write_text("LOCUS       b                         40 bp ds-DNA     circular     08-OCT-2026\n"
                     "FEATURES             Location/Qualifiers\n"
                     "     primer          complement(21..40)\n"
                     "                     /label=\"rv\"\n"
                     "                     /note=\"sequence: aaaaGTACGTACGTACGTACGTAC\"\n"
                     "ORIGIN\n        1 acgtacgtac gtacgtacgt acgtacgtac gtacgtacgt\n//\n")
    assert primer_features(Document(bench)) == [("rv", "aaaaGTACGTACGTACGTACGTAC", "complement(21..40)")]
    saved = tmp_path / "benchling_saved.gb"
    Document(bench).save_genbank(saved)
    assert primer_features(Document(saved)) == primer_features(Document(bench))

    # --- the primers of a .dna file survive the save as GenBank
    if PLASMID_DNA.exists():
        doc = Document(PLASMID_DNA)
        named = dict(doc.primers())
        assert len(named) >= 5
        out = tmp_path / "pdna.gb"
        doc.save_genbank(out)
        back = primer_features(Document(out))
        assert back == primer_features(doc) and back
        assert {n: s for n, s, _ in back} == named                        # every primer of the .dna, name and full sequence

    # --- Editor.save writes a primer_bind for each exact site of a primer imported to the file; one only in the database is not
    doc = Document.new_sequence("pe", "GATTACAGGCTTAACCGGTACCATGGCCAATTGGCCTTAAGG" * 3 + "TTTT", True)
    primer = doc.sequence(5, 27)
    primer_db.add_primers(None, [("myprimer", primer)])
    ed = Editor(doc, tmp_path / "pe.gb")
    ed.save(tmp_path / "pe.gb")
    assert not primer_features(Document(tmp_path / "pe.gb")), "only in the database: not part of the file"
    assert ed.import_primers([("myprimer", primer)]) == 1
    ed.save(tmp_path / "pe.gb")
    found = primer_features(Document(tmp_path / "pe.gb"))
    assert found and all(n == "myprimer" and s == primer for n, s, _ in found)
    assert any(loc == "6..27" for _, _, loc in found)
    assert not doc.modified and len(doc.history()[0]) == 1, "writing the sites adds no undo step (the import is the one)"
