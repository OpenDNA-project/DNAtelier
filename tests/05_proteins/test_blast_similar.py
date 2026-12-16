"""Similar proteins by BLAST at EMBL-EBI: the reading of the answer, the search's ways to end, and the note a pick leaves on the CDS (no window, canned replies)."""

import json
import re
from types import SimpleNamespace

import blast
import pytest
import structure
from structure import StructureError

MAIL = "someone@example.org"


def hsp(identity, align_len, start, end, evalue, bits):
    return {"hsp_bit_score": bits, "hsp_expect": evalue, "hsp_identity": identity, "hsp_query_from": start, "hsp_query_to": end, "hsp_align_len": align_len}


def hit(number, accession, name, organism, *alignments):
    return {"hit_num": number, "hit_acc": accession, "hit_id": f"{accession}_TEST", "hit_desc": f"{name} OS={organism} OX=1 GN=bla PE=1 SV=1", "hit_uni_de": name,
            "hit_uni_os": organism, "hit_uni_gn": "bla", "hit_len": 286, "hit_hsps": list(alignments)}


def answer(query_len, hits):
    """EMBL-EBI's BLAST answer in JSON (the shape of a real one, trimmed)."""
    return json.dumps({"program": "blastp", "query_len": query_len, "hits": hits})


class Net:
    """A fake of structure.fetch for EMBL-EBI's BLAST: `states` are the answers of the successive "is it done?" questions (the last one repeats)."""

    def __init__(self, states=("FINISHED",), hits=None, job="ncbiblast-R1"):
        self.states, self.hits, self.job, self.calls, self.asked = list(states), hits, job, [], 0

    def __call__(self, url, data=None, headers=None, timeout=30):
        self.calls.append((url, data))
        if url.endswith("/run"):
            return self.job.encode()
        if "/status/" in url:
            state = self.states[min(self.asked, len(self.states) - 1)]
            self.asked += 1
            return state.encode()
        return self.hits.encode()


REAL = '''{"program":"blastp","query_len":82,"hits":[{"hit_num":4,"hit_def":"SP:P0AA00 BLA2_SALTM Beta-lactamase SHV-2 OS=Salmonella typhimurium OX=90371 GN=bla PE=3 SV=1","hit_db":"SP","hit_id":"BLA2_SALTM","hit_acc":"P0AA00","hit_desc":"Beta-lactamase SHV-2 OS=Salmonella typhimurium OX=90371 GN=bla PE=3 SV=1","hit_os":"Salmonella typhimurium","hit_uni_de":"Beta-lactamase SHV-2","hit_uni_os":"Salmonella typhimurium","hit_uni_ox":"90371","hit_uni_gn":"bla","hit_uni_pe":"3","hit_uni_sv":"1","hit_len":286,"hit_hsps":[{"hsp_num":1,"hsp_score":213,"hsp_bit_score":86.7,"hsp_expect":4.6e-21,"hsp_align_len":80,"hsp_identity":52.5,"hsp_positive":72.5,"hsp_gaps":0,"hsp_query_frame":"0","hsp_hit_frame":"0","hsp_strand":"none/none","hsp_query_from":3,"hsp_query_to":82,"hsp_hit_from":1,"hsp_hit_to":80}]},{"hit_num":5,"hit_def":"SP:P0A9Z8 BLA2_KLEPN Beta-lactamase SHV-2 OS=Klebsiella pneumoniae OX=573 GN=bla PE=3 SV=1","hit_db":"SP","hit_id":"BLA2_KLEPN","hit_acc":"P0A9Z8","hit_desc":"Beta-lactamase SHV-2 OS=Klebsiella pneumoniae OX=573 GN=bla PE=3 SV=1","hit_os":"Klebsiella pneumoniae","hit_uni_de":"Beta-lactamase SHV-2","hit_uni_os":"Klebsiella pneumoniae","hit_uni_ox":"573","hit_uni_gn":"bla","hit_uni_pe":"3","hit_uni_sv":"1","hit_len":286,"hit_hsps":[{"hsp_num":1,"hsp_score":213,"hsp_bit_score":86.7,"hsp_expect":4.6e-21,"hsp_align_len":80,"hsp_identity":52.5,"hsp_positive":72.5,"hsp_gaps":0,"hsp_query_frame":"0","hsp_hit_frame":"0","hsp_strand":"none/none","hsp_query_from":3,"hsp_query_to":82,"hsp_hit_from":1,"hsp_hit_to":80}]}]}'''   # two hits of a real answer (EMBL-EBI, 2026-12-15: 82 amino acids of TEM-1 beta-lactamase searched), trimmed


def test_05_09_blast_answer_is_read_into_the_best_hits_and_a_pick_is_kept_as_an_inference_note(monkeypatch):
    """What the Protein view's similar-proteins table and `match --similar` show for the BLAST service's answer, how a search ends when the service is busy, fails
    or the user cancels, and that a pick is an /inference qualifier replaced by the next pick and never a db_xref."""
    # the answer: best e-value first and at most ten; UniProt's name in readable words; the identity of the best alignment; the coverage counted once
    shuffled = [hit(i, f"P{i:05d}", f"Protein {i}", "Escherichia coli", hsp(50.0 + i, 100, 1, 100, 10.0 ** -i, 100.0 - i)) for i in range(1, 13)][::-1]
    shuffled.append(hit(13, "Q99999", "beta-lactamase_TEM", "Klebsiella pneumoniae (strain X)", hsp(90.0, 50, 1, 50, 0.0, 900.0), hsp(50.0, 20, 41, 60, 1e-4, 12.0)))
    got = blast.parse(answer(100, shuffled))
    assert len(got) == blast.SHOWN == 10 and got[0].accession == "Q99999" and [h.accession for h in got[1:4]] == ["P00012", "P00011", "P00010"]
    first = got[0]
    assert (first.name, first.organism, first.species, first.reviewed, first.length, first.entry_name) == (
        "Beta-lactamase TEM", "Klebsiella pneumoniae (strain X)", "Klebsiella pneumoniae", True, 286, "Q99999_TEST")
    assert (first.identity, first.coverage, first.evalue, first.evalue_text, first.bits) == (90.0, 60.0, 0.0, "0.0", 900.0), "50 and 20 positions of 100 overlap by 10"
    assert got[1].evalue_text == "1e-12" and got[1].url == "https://www.uniprot.org/uniprotkb/P00012/entry"
    real = blast.parse(REAL)
    assert [(h.accession, h.entry_name, h.name, h.organism, h.length, h.identity, round(h.coverage, 1), h.evalue_text) for h in real] == [
        ("P0A9Z8", "BLA2_KLEPN", "Beta-lactamase SHV-2", "Klebsiella pneumoniae", 286, 52.5, 97.6, "5e-21"),
        ("P0AA00", "BLA2_SALTM", "Beta-lactamase SHV-2", "Salmonella typhimurium", 286, 52.5, 97.6, "5e-21")]
    assert blast.parse(answer(100, [])) == [] and blast.parse(json.dumps({"query_len": 10})) == []
    nameless = hit(1, "P1", "Beta-lactamase TEM", "x", hsp(100.0, 10, 1, 10, 1.0, 1.0))
    del nameless["hit_uni_de"]
    assert blast.parse(answer(10, [nameless]))[0].name == "Beta-lactamase TEM", "without UniProt's name, the description up to the organism"
    for bad in ("<html>error</html>", "[]", answer(0, [hit(1, "P1", "x", "y", hsp(1.0, 1, 1, 1, 1.0, 1.0))]), answer(10, [{"hit_acc": "P1"}])):
        with pytest.raises(StructureError, match="not understood"):
            blast.parse(bad)

    # a search: the job id, the questions, the results; what it says on the way
    monkeypatch.setattr(blast.time, "sleep", lambda s: None)
    net = Net(("RUNNING", "QUEUED", "FINISHED"), answer(10, [hit(1, "P62593", "Beta-lactamase TEM", "Escherichia coli", hsp(100.0, 10, 1, 10, 1e-9, 30.0))]))
    monkeypatch.setattr(structure, "fetch", net)
    said = []
    found = blast.search("MKTAYIAKQR", MAIL, said.append)
    assert [h.accession for h in found] == ["P62593"] and net.asked == 3 and "ncbiblast-R1" in said[0] and any("still searching" in t for t in said)
    run = net.calls[0]
    assert run[0].endswith("/run") and run[1] is not None and MAIL.encode().replace(b"@", b"%40") in run[1] and b"MKTAYIAKQR" in run[1], "a POST: the address and the sequence are in its body"
    assert not any(MAIL in u or "MKTAYIAKQR" in u for u, _ in net.calls)

    # the ways it ends badly are one readable sentence; a cancel is None
    for net, words in ((Net(job="<error>no</error>"), "did not accept"), (Net(("FAILED",)), "failed to run"), (Net(("NOT_FOUND",)), "no longer knows"), (Net(("RUNNING",)), "has not finished")):
        monkeypatch.setattr(structure, "fetch", net)
        with pytest.raises(StructureError, match=words):
            blast.search("MKTAYIAKQR", MAIL, poll=60)
    assert blast.email_problem("nobody") and blast.email_problem("a@b") and not blast.email_problem(" a.b@c.example.org ")
    monkeypatch.setattr(structure, "fetch", net := Net())
    with pytest.raises(StructureError, match="contact email"):
        blast.search("MKTAYIAKQR", "nobody")
    assert net.calls == [], "no address, nothing sent"

    def refused(url, data=None, headers=None, timeout=30):
        raise StructureError("www.ebi.ac.uk answered 503 Service Unavailable.")
    monkeypatch.setattr(structure, "fetch", refused)
    with pytest.raises(StructureError, match="busy: try again"):
        blast.search("MKTAYIAKQR", MAIL)
    net = Net(("RUNNING",))
    monkeypatch.setattr(structure, "fetch", net)
    assert blast.search("MKTAYIAKQR", MAIL, cancelled=lambda: True) is None and net.asked == 0, "cancelled before the first question: none is asked"

    # a pick: an inference note in INSDC's form, one at a time, and never a UniProt cross-reference
    cds = SimpleNamespace(index=4, kind="CDS", location="1..30", qualifiers=[("label", "bla"), ("db_xref", "UniProtKB/Swiss-Prot:P00000"), ("note", "x")])
    (index, (kind, location, qualifiers)), = blast.change(cds, first)
    assert (index, kind, location) == (4, "CDS", "1..30") and qualifiers[:3] == cds.qualifiers and qualifiers[3:] == [("inference", "similar to AA sequence:UniProtKB:Q99999")]
    assert re.fullmatch(r"similar to AA sequence:UniProtKB:[A-Z0-9]+", first.inference) and structure.accession_of(qualifiers) == "P00000", "an accession is still only a db_xref"
    cds.qualifiers = qualifiers
    ((_, (_, _, replaced)),) = blast.change(cds, got[1])
    assert [q for q in replaced if q[0] == "inference"] == [("inference", "similar to AA sequence:UniProtKB:P00012")] and len(replaced) == len(qualifiers)
    cds.qualifiers = [("inference", "COORDINATES:profile:tRNAscan:2.1")] + qualifiers
    ((_, (_, _, kept)),) = blast.change(cds, got[2])
    assert ("inference", "COORDINATES:profile:tRNAscan:2.1") in kept, "an inference of another kind is left alone"
