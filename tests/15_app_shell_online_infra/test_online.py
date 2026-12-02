"""Online sources, with the network replaced by fakes: the NCBI client (search, records, its cache, its rate limit, errors) and
the 3D structure sources (AlphaFold DB, PDB, ESMFold, a local command; the cache and Auto's order), the viewer page's script
safety, PDB entry lists and the model read from a PDB text."""

import json
import os
import tempfile
import time
from pathlib import Path
from urllib.parse import parse_qs, urlparse

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ["DNATELIER_DATA_DIR"] = tempfile.mkdtemp(prefix="dnatelier_test_")
ROOT = Path(__file__).resolve().parents[2]

import pytest
import ncbi
from ncbi import NcbiError

GENBANK = (ROOT / "demo" / "demo_vector.gb").read_text(encoding="utf-8")
SUMMARY = {"uids": ["11"], "11": {"uid": "11", "caption": "U1", "title": "A made-up plasmid", "slen": 1834, "organism": "synthetic construct",
                                   "updatedate": "2026/01/02", "accessionversion": "U1.1", "topology": "circular", "sourcedb": "genbank"}}
PROTEIN_SUMMARY = {"uids": ["22"], "22": {"uid": "22", "caption": "P12345", "title": "RecName: Full=Tiny; AltName: Full=x", "slen": 6,
                                          "organism": "Nowhere", "updatedate": "2026/01/02", "accessionversion": "P12345.1",
                                          "moltype": "aa", "sourcedb": "swiss_prot"}}


class NcbiFake:
    """A fake of ncbi.fetch: answers by endpoint and remembers the requests."""

    def __init__(self):
        self.requests = []

    def __call__(self, url, timeout=60):
        parts = urlparse(url)
        q = {k: v[0] for k, v in parse_qs(parts.query).items()}
        self.requests.append((parts.path.split("/")[-1], q))
        endpoint = parts.path.split("/")[-1]
        if endpoint == "esearch.fcgi":
            if q["term"] == "nothing":
                return json.dumps({"esearchresult": {"idlist": []}})
            if q["term"] == "broken":
              raise NcbiError("eutils.ncbi.nlm.nih.gov answered 503 Service Unavailable.")
            return json.dumps({"esearchresult": {"idlist": ["22" if q["db"] == "protein" else "11"]}})
        if endpoint == "esummary.fcgi":
            return json.dumps({"result": PROTEIN_SUMMARY if q["db"] == "protein" else SUMMARY})
        if endpoint == "efetch.fcgi":
            return ">P12345.1 Tiny [Nowhere]\nMKWHAA\n" if q["db"] == "protein" else GENBANK
        raise AssertionError(url)


@pytest.fixture
def ncbi_net(monkeypatch):
    f = NcbiFake()
    monkeypatch.setattr(ncbi, "fetch", f)
    monkeypatch.setattr(ncbi, "_gap", {"last": 0.0})
    for p in (ncbi.local_dir() / "ncbi").glob("*"):
        p.unlink()
    return f


def test_15_14_ncbi_client_search_cache_rate_limit_and_errors(ncbi_net, monkeypatch):
    """NCBI E-utilities: search and records (the tool name and key sent, no e-mail), records cached and size-checked, at most 3
    requests a second without a key, a bad answer not kept in the cache, and a 429 retried."""
    # --- search and records ---
    records = ncbi.search("nuccore", "U1.1", key="K")
    assert [(r.accession, r.length, r.topology, r.title) for r in records] == [("U1.1", 1834, "circular", "A made-up plasmid")]
    first = ncbi_net.requests[0][1]
    assert first["tool"] == "DNAtelier" and first["api_key"] == "K" and "email" not in first and first["db"] == "nuccore"
    assert ncbi.search("nuccore", "nothing") == []
    with pytest.raises(NcbiError, match="Type an accession"):
        ncbi.search("nuccore", "  ")
    with pytest.raises(NcbiError, match="503"):
        ncbi.search("nuccore", "broken")
    protein = ncbi.search("protein", "P12345")[0]
    assert protein.uniprot == "P12345" and records[0].uniprot == ""
    # --- get is cached and checked ---
    record = ncbi.search("nuccore", "U1.1")[0]
    path, cached = ncbi.get(record)
    assert path.suffix == ".gb" and not cached and path.read_text(encoding="utf-8").startswith("LOCUS")
    ncbi_net.requests.clear()
    assert ncbi.get(record) == (path, True) and not ncbi_net.requests, "the second time comes from the cache"
    path.unlink()
    big = ncbi.Record("1", "NC_BIG.1", "huge", ncbi.MAX_BASES + 1, "x", "", "nuccore")
    with pytest.raises(NcbiError, match="too long"):
        ncbi.get(big)
    protein_path, _ = ncbi.get(ncbi.search("protein", "P12345")[0])
    assert ncbi.protein_of(protein_path) == ("P12345.1", "MKWHAA")
    # --- rate limit ---
    t = time.monotonic()
    for _ in range(3):
        ncbi.call("esearch.fcgi", {"db": "nuccore", "term": "x"})
    assert time.monotonic() - t >= 0.6, "at most 3 requests a second without a key"
    t = time.monotonic()
    for _ in range(3):
        ncbi.call("esearch.fcgi", {"db": "nuccore", "term": "x"}, key="K")
    assert time.monotonic() - t < 0.6
    # --- bad answer is not kept ---
    record = ncbi.Record("5", "X1.1", "t", 10, "x", "", "nuccore")
    monkeypatch.setattr(ncbi, "fetch", lambda url, timeout=60: "Error: nothing here")
    with pytest.raises(NcbiError, match="did not return"):
        ncbi.get(record)
    assert not ncbi.path_of(record).exists()
    # --- too many requests is retried ---
    answers = [NcbiError("eutils.ncbi.nlm.nih.gov answered 429 Too Many Requests."), "fine"]

    def flaky(url, timeout=60):
        answer = answers.pop(0)
        if isinstance(answer, Exception):
            raise answer
        return answer
    monkeypatch.setattr(ncbi, "fetch", flaky)
    monkeypatch.setattr(ncbi.time, "sleep", lambda seconds: None)
    assert ncbi.call("esearch.fcgi", {"db": "nuccore", "term": "x"}) == "fine"
