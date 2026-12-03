"""NCBI genome search and download."""

import io
import json
import os
import tempfile
import zipfile
import pytest

os.environ["DNATELIER_DATA_DIR"] = tempfile.mkdtemp(prefix="dnatelier_test_")

from dnatelier_core import Fasta
import ncbi

REPORT = {"reports": [{"accession": "GCF_000000001.1", "organism": {"organism_name": "Madeup coli"},
                       "assembly_info": {"assembly_name": "ASM1v1", "assembly_level": "Complete Genome", "release_date": "2026-01-01",
                                         "refseq_category": "reference genome"},
                       "assembly_stats": {"total_sequence_length": "84", "number_of_component_sequences": 2}}], "total_count": 1}


def fake_zip():
    """An NCBI Datasets download: two chromosome files (the first without a final newline) and a GFF."""
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w") as z:
        z.writestr("README.md", "x")
        z.writestr("ncbi_dataset/data/GCF_000000001.1/chr1.fna", ">chr1 Madeup\n" + "ACGT" * 15)
        z.writestr("ncbi_dataset/data/GCF_000000001.1/chr2.fna", ">chr2\nTTTTGGGGCCCCAAAATTTTGGGG\n")
        z.writestr("ncbi_dataset/data/GCF_000000001.1/genomic.gff", "chr1\tRefSeq\tgene\t5\t20\t.\t+\t.\tName=abcA\n")
    return buf.getvalue()


def test_15_13_ncbi_genome_search_and_download(monkeypatch, tmp_path):
    """Searching NCBI Datasets by name or accession (an empty search is refused), and downloading a genome once: its chromosome
    files joined into one FASTA (with their newlines, every record readable), its GFF beside it, no partial file left, and the
    second request served from disk (network faked)."""
    # --- search ---
    urls = []
    monkeypatch.setattr(ncbi, "fetch", lambda url, timeout=60: urls.append(url) or json.dumps(REPORT))
    found = ncbi.search_genomes("Madeup coli")
    assert "taxon/Madeup%20coli/dataset_report" in urls[0] and "reference_only=true" in urls[0]
    assert found.total == 1, "as many as NCBI has"
    monkeypatch.setattr(ncbi, "fetch", lambda url, timeout=60: json.dumps({**REPORT, "total_count": 4321}))
    assert len(ncbi.search_genomes("Madeup coli")) == 1 and ncbi.search_genomes("Madeup coli").total == 4321, "the list stopped: NCBI has more, and it is said"
    monkeypatch.setattr(ncbi, "fetch", lambda url, timeout=60: urls.append(url) or json.dumps(REPORT))
    a = found[0]
    assert (a.accession, a.length, a.sequences, a.level) == ("GCF_000000001.1", 84, 2, "Complete Genome")
    ncbi.search_genomes("gcf_000000001.1")
    assert "accession/GCF_000000001.1/dataset_report" in urls[1]
    with pytest.raises(ncbi.NcbiError):
        ncbi.search_genomes("  ")

    # --- download, once ---
    monkeypatch.setattr(ncbi, "genome_folder", lambda assembly: tmp_path / assembly.accession)
    calls, sizes = [], []
    monkeypatch.setattr(ncbi, "open_url", lambda url, headers, timeout=120: calls.append(url) or io.BytesIO(fake_zip()))
    fasta, gff, cached = ncbi.download_genome(a, progress=sizes.append)
    assert not cached and sizes and "abcA" in gff.read_text()
    assert "GENOME_FASTA" in calls[0] and "GENOME_GFF" in calls[0]
    assert fasta == tmp_path / "GCF_000000001.1" / "GCF_000000001.1.fna"
    assert Fasta(str(fasta)).sequences() == [("chr1", 60), ("chr2", 24)], "the members are joined with their newlines"
    assert not list(fasta.parent.glob("*.part"))
    assert ncbi.download_genome(a)[2] and len(calls) == 1, "kept: not downloaded twice"
