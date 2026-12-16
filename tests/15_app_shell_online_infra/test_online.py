"""Online sources, with the network replaced by fakes: the NCBI client (search, records, its cache, its rate limit, errors) and
the 3D structure sources (AlphaFold DB, PDB, ESMFold, a local command; the cache and Auto's order), the viewer page's script
safety, PDB entry lists and the model read from a PDB text."""

import io
import json
import os
import time
from pathlib import Path
from urllib.parse import parse_qs, urlparse

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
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


def test_15_31_hub_files_are_copied_four_at_a_time_and_a_silent_server_can_be_cancelled(tmp_path, monkeypatch):
    """Import > Track Hub copies several files at once, and its Cancel works when a server does not answer: without it, one dead
    server would freeze the import for minutes, or a stopped file would be loaded half copied."""
    import threading
    import time
    import track_hub
    tracks = [track_hub.HubTrack(f"t{i}", f"T{i}", f"https://example.org/t{i}.bw", "bigWig", "g", False) for i in range(8)]
    lock, now, most, silent, release = threading.Lock(), [0], [0], {"https://example.org/t5.bw"}, threading.Event()

    def open_url(url, timeout=60):
        if url in silent:
            release.wait(5)   # (a server that never answers, until the test lets it go)
            raise TimeoutError()
        with lock:
            now[0] += 1
            most[0] = max(most[0], now[0])
        time.sleep(0.05)
        with lock:
            now[0] -= 1
        return io.BytesIO(url.encode())
    monkeypatch.setattr(track_hub, "open_url", open_url)
    transfers = track_hub.track_transfers(tracks, tmp_path / "out")
    threads = track_hub.start(transfers)
    deadline = time.time() + 5
    while sum(t.state == "done" for t in transfers) < 7 and time.time() < deadline:
        time.sleep(0.01)
    assert most[0] == 4 and [t.state for t in transfers].count("done") == 7   # (the silent one holds a worker; the others pass it)
    assert transfers[5].state == "copying"
    transfers[5].cancel()   # at once: the window does not wait for the server
    assert transfers[5].state == "cancelled" and transfers[5].finished()
    release.set()
    for t in threads:
        t.join(5)
    assert transfers[5].state == "cancelled" and not any(tmp_path.joinpath("out").glob("*.part"))
    got = track_hub.copied(transfers)
    assert [path is None for _, path, _ in got] == [i == 5 for i in range(8)] and got[5][2] == "stopped"
    assert (tmp_path / "out" / "t3.bw").read_bytes() == b"https://example.org/t3.bw" and not (tmp_path / "out" / "t5.bw").exists()
    # a server that gives up (the timeout) is a failed file with its reason, and Retry copies it once the server answers
    silent.clear()
    monkeypatch.setattr(track_hub, "open_url", lambda url, timeout=60: (_ for _ in ()).throw(TimeoutError()))
    again = track_hub.track_transfers(tracks[5:6], tmp_path / "out")
    track_hub.start(again)[0].join(5)
    assert again[0].state == "failed" and "did not answer" in again[0].error
    monkeypatch.setattr(track_hub, "open_url", open_url)
    again = [again[0].again()]
    track_hub.start(again)[0].join(5)
    assert again[0].state == "done" and (tmp_path / "out" / "t5.bw").read_bytes() == b"https://example.org/t5.bw"


def test_15_44_every_online_request_trusts_the_systems_certificates_or_the_bundled_list(monkeypatch):
    """A Windows computer lacks the root certificates it never met in a browser: the PDB's servers were refused until the process trusted the system store."""
    import ssl
    import sys
    import truststore
    import system_certs
    monkeypatch.setattr(ssl, "_create_default_https_context", ssl._create_default_https_context)   # (put back after the test)
    monkeypatch.setattr(system_certs, "SOURCE", "")
    try:
        assert system_certs.use_system_certificates() == "system"
        assert isinstance(ssl.create_default_context(), truststore.SSLContext), "requests do not use the system's store"
        truststore.extract_from_ssl()
        monkeypatch.setitem(sys.modules, "truststore", None)   # an import that fails: the bundled list takes over
        assert system_certs.use_system_certificates() == "certifi"
        context = ssl._create_default_https_context()
        assert context.verify_mode == ssl.CERT_REQUIRED and context.get_ca_certs(), "the fallback list is empty or does not verify"
    finally:
        truststore.extract_from_ssl()


def test_15_45_the_certificate_check_tells_a_refused_certificate_from_a_server_that_answers_an_error(monkeypatch):
    """Self-test > Check Online Certificates: a server that answers 403 has a good certificate, a refused or unreachable one does not."""
    import ssl
    import urllib.error
    import system_certs
    refused = ssl.SSLCertVerificationError(1, "[SSL: CERTIFICATE_VERIFY_FAILED] certificate verify failed")
    refused.verify_message = "unable to get local issuer certificate"
    outcomes = {"ok": None, "forbidden": urllib.error.HTTPError("u", 403, "Forbidden", {}, None),
                "refused": urllib.error.URLError(refused), "down": urllib.error.URLError(ConnectionRefusedError("no route"))}

    def fake_open(request, timeout):
        outcome = outcomes[request.full_url.split("/")[2]]
        if outcome is not None:
            raise outcome
        return io.BytesIO()

    monkeypatch.setattr(system_certs.urllib.request, "urlopen", fake_open)
    rows = system_certs.check_hosts([f"https://{host}/" for host in outcomes])
    assert [(host, passed) for host, passed, _ in rows] == [("ok", True), ("forbidden", True), ("refused", False), ("down", False)]
    assert "unable to get local issuer certificate" in rows[2][2] and "no route" in rows[3][2]
