"""Exact UniProt match of a protein by its checksum: the selection rule and the lookup against canned replies of the two services."""

import json
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest
import structure
import uniprot_match as um
from structure import StructureError

PROTEIN = "MSIQHFRVALIPFFAAFCLPVFAHPETLVKVKDAEDQLGARVGYIELDLNSGKILESFRPEERFPMMSTFKVLLCGAVLSRVDAGQEQLGRRIHYSQNDLVEYSPVTEKHLTDGMTVRELCSAAITMSDNTAANLLLTTIGGPKELTAFLHNMGDHVTRLDRWEPELNEAIPNDERDTTMPAAMATTLRKLLTGELLTLASRQQLIDWMEADKVAGPLLRSALPAGWFIADKSGAGERGSRGIIAALGPDGKPSRIVVIYTTGSQATMDERNRQIAEIGASLIKHW"


def entry(acc, organism, reviewed):
    return um.Entry(acc, "Beta-lactamase", organism, reviewed)


def reply(*entries):
    """What UniProtKB's search answers for `entries` (accession, organism, reviewed, name or None)."""
    rows = []
    for acc, organism, reviewed, name in entries:
        names = {"recommendedName": {"fullName": {"value": name}}} if reviewed else {"submissionNames": [{"fullName": {"value": name}}]}
        rows.append({"entryType": "UniProtKB reviewed (Swiss-Prot)" if reviewed else "UniProtKB unreviewed (TrEMBL)", "primaryAccession": acc,
                     "uniProtkbId": f"{acc}_TEST", "organism": {"scientificName": organism}, "proteinDescription": names,
                     "genes": [{"geneName": {"value": "bla"}}], "sequence": {"length": 286}})
    return json.dumps({"results": rows}).encode()


class Net:
    """A fake of structure.fetch: UniParc knows `upi` for PROTEIN's checksum; UniProtKB answers `reviewed` for the reviewed search and `every` for the other."""

    def __init__(self, upi="UPI00000000E4", reviewed=(), every=()):
        self.upi, self.reviewed, self.every, self.calls = upi, reviewed, every, []

    def __call__(self, url, data=None, headers=None, timeout=30):
        self.calls.append(url)
        if "/uniparc/" in url:
            hit = f"checksum:{um.checksum(PROTEIN)}" in url and self.upi
            return json.dumps({"results": [{"uniParcId": hit}] if hit else []}).encode()
        return reply(*(self.reviewed if "reviewed:true" in url else self.every))


def test_05_05_uniprot_match_rule_and_lookup_with_canned_replies(monkeypatch):
    """The selection rule (one entry; reviewed first; the file's organism among several reviewed; else a list to pick from) and
    the lookup by checksum: the stored cross-reference, what is sent, and the reasons for storing nothing."""
    swiss = [entry("P1", "Escherichia coli (strain K12)", True), entry("P2", "Salmonella typhi", True)]
    trembl = [entry("Q1", "Klebsiella pneumoniae", False), entry("Q2", "Salmonella typhimurium", False)]
    assert um.choose(trembl[:1]).entry.xref == "UniProtKB/TrEMBL:Q1"
    assert um.choose(swiss + trembl).entries == swiss, "reviewed entries first, and only they are offered"
    assert um.choose([trembl[0], swiss[1]]).entry.xref == "UniProtKB/Swiss-Prot:P2", "one reviewed among unreviewed ones is the one"
    assert um.choose(swiss + trembl, "Escherichia coli str. K-12 substr. MG1655").entry.accession == "P1", "the file's organism breaks the tie"
    assert um.choose(swiss, "Bacillus subtilis").status == "choose" and um.choose(swiss).status == "choose"
    assert um.choose(trembl, "Klebsiella pneumoniae").status == "choose", "no tie-break among unreviewed entries"
    assert um.species("Escherichia coli (strain K12)") == um.species("Escherichia coli str. K-12") == "escherichia coli"

    assert um.checksum(PROTEIN.lower()) == um.checksum(PROTEIN) and len(um.checksum(PROTEIN)) == 32
    assert um.protein_problem("MK*A") == "an internal stop codon" and um.protein_problem("MKXA").startswith("unknown residues (X")
    assert um.protein_problem("") == "no amino acids" and um.protein_problem("MKA") == ""

    net = Net(reviewed=[("P62593", "Escherichia coli", True, "Beta-lactamase TEM")])
    monkeypatch.setattr(structure, "fetch", net)
    found = um.lookup(PROTEIN)
    assert found.status == "matched" and found.entry.xref == "UniProtKB/Swiss-Prot:P62593" and found.entry.name == "Beta-lactamase TEM"
    assert len(net.calls) == 2 and all(u.startswith("https://rest.uniprot.org/") for u in net.calls)
    assert PROTEIN not in "".join(net.calls), "only the checksum is sent, never the sequence"
    assert structure.accession_of(um.with_xref([("label", "bla")], found.entry)) == "P62593"

    net = Net(every=[("Q5QJI7", "Salmonella typhimurium", False, "Beta-lactamase"), ("Q7B899", "Klebsiella pneumoniae", False, "Beta-lactamase")])
    monkeypatch.setattr(structure, "fetch", net)
    found = um.lookup(PROTEIN)
    assert found.status == "choose" and [e.accession for e in found.entries] == ["Q5QJI7", "Q7B899"] and len(net.calls) == 3
    assert um.lookup(PROTEIN[:-1]).status == "none", "another sequence has another checksum: UniParc has no such record"
    monkeypatch.setattr(structure, "fetch", Net())
    assert um.lookup(PROTEIN).status == "obsolete", "a UniParc record with no active UniProtKB entry"
    monkeypatch.setattr(structure, "fetch", lambda *a, **k: b"<html>")
    with pytest.raises(StructureError, match="not understood"):
        um.lookup(PROTEIN)


# What UniProtKB really answers (trimmed from rest.uniprot.org for the TEM-1 beta-lactamase, UniParc UPI00000000E4, fields as asked by uniprot_match.FIELDS).
REAL = {"results": [
    {"entryType": "UniProtKB unreviewed (TrEMBL)", "primaryAccession": "B7L3U1", "uniProtkbId": "B7L3U1_ESCF3",
     "organism": {"scientificName": "Escherichia fergusonii (strain ATCC 35469 / DSM 13698 / CCUG 18766 / IAM 14443 / JCM 21226 / LMG 7866 / NBRC 102419 / NCTC 12128 / CDC 0568-73)", "taxonId": 585054},
     "proteinDescription": {"recommendedName": {"fullName": {"value": "beta-lactamase", "evidences": [{"evidenceCode": "ECO:0000256"}]}}},
     "genes": [{"geneName": {"value": "bla"}}], "sequence": {"length": 286}, "extraAttributes": {"uniParcId": "UPI00000000E4"}},
    {"entryType": "UniProtKB reviewed (Swiss-Prot)", "primaryAccession": "P62593", "uniProtkbId": "BLAT_ECOLX",
     "organism": {"scientificName": "Escherichia coli", "taxonId": 562},
     "proteinDescription": {"recommendedName": {"fullName": {"value": "Beta-lactamase TEM"}, "ecNumbers": [{"value": "3.5.2.6"}]},
                            "alternativeNames": [{"fullName": {"value": "Penicillinase"}}], "flag": "Precursor"},
     "genes": [{"geneName": {"value": "bla"}}, {"geneName": {"value": "blaT-3"}}], "sequence": {"length": 286}},
    {"entryType": "UniProtKB unreviewed (TrEMBL)", "primaryAccession": "A0AAP5VH30", "uniProtkbId": "A0AAP5VH30_ENTAS",
     "organism": {"scientificName": "Enterobacter asburiae"},
     "proteinDescription": {"submissionNames": [{"fullName": {"value": "Beta_lactamase  class A; "}}]},
     "genes": [{"orfNames": [{"value": "ORF1"}]}], "sequence": {"length": 285}},
    {"entryType": "Inactive", "primaryAccession": "X0XXXX"}]}


def test_05_06_entries_read_cleanly_from_the_real_shape_of_the_answer(monkeypatch):
    """The entries of a real UniProtKB answer (reviewed with alternative names and several genes, a lower-case submitted name, a strain in
    brackets, a name with underscores, a gene given only as an ORF, an inactive entry) are read into readable words, listed reviewed first
    and the file's organism first, and a batch is told in plain sentences."""
    monkeypatch.setattr(structure, "fetch", lambda url, **k: json.dumps(REAL).encode())
    found = um.choose(um._entries("UPI00000000E4", False), "Escherichia coli K-12")
    assert found.status == "matched" and found.entry.accession == "P62593", "one reviewed entry among unreviewed ones is the one"
    found = um.Match("choose", entries=um._entries("UPI00000000E4", False))
    entries = {e.accession: e for e in found.entries}
    assert sorted(entries) == ["A0AAP5VH30", "B7L3U1", "P62593"], "the inactive entry is left out"
    swiss, strain, odd = entries["P62593"], entries["B7L3U1"], entries["A0AAP5VH30"]
    assert (swiss.name, swiss.entry_name, swiss.gene, swiss.length) == ("Beta-lactamase TEM", "BLAT_ECOLX", "bla", 286)
    assert swiss.status == "Swiss-Prot, reviewed" and swiss.xref == "UniProtKB/Swiss-Prot:P62593"
    assert swiss.url == "https://www.uniprot.org/uniprotkb/P62593/entry"
    assert strain.name == "Beta-lactamase", "a lower-case name starts with a capital"
    assert strain.species == "Escherichia fergusonii" and strain.organism.startswith("Escherichia fergusonii (strain ATCC")
    assert strain.status == "TrEMBL, not reviewed" and strain.xref == "UniProtKB/TrEMBL:B7L3U1"
    assert (odd.name, odd.gene) == ("Beta lactamase class A", "ORF1"), "underscores, doubled spaces and trailing punctuation are gone"
    assert um.readable("  ABC_def;  ") == "ABC def" and um.readable("") == ""
    assert [e.accession for e in um.ordered(found.entries, "Escherichia fergusonii")] == ["P62593", "B7L3U1", "A0AAP5VH30"], "reviewed first, then the file's organism"
    assert [e.accession for e in um.ordered(found.entries)] == ["P62593", "A0AAP5VH30", "B7L3U1"], "then by accession"
    assert um.same_organism(swiss, "Escherichia coli (strain K12)") and not um.same_organism(strain, "Escherichia coli") and not um.same_organism(swiss, "")

    assert um.Match("matched", swiss).outcome() == "Stored" and um.Match("none").outcome() == "Not stored: no exact match in UniProt"
    assert um.Match("skipped", reason="an internal stop codon").outcome() == "Skipped: an internal stop codon"
    one = um.sentences([um.Match("choose"), um.Match("none")])
    assert one == ["1 CDS has several identical entries and none was chosen, so nothing was stored for it.", "1 CDS has no exact match in UniProt."]
    many = um.sentences([um.Match("matched", swiss)] * 3 + [um.Match("linked", reason="P1")] * 2 + [um.Match("skipped", reason="x")])
    assert many[0].startswith("3 CDS matched") and many[1] == "1 CDS was skipped because its translation cannot be searched (the table says why)."
    assert many[2].startswith("2 CDS already had a UniProt cross-reference and were left") and um.sentences([]) == ["There was nothing to match."]
