"""Count codon usage from NCBI RefSeq reference genomes -> app/codon_tables.json (the tables DNAtelier ships).

Why counted here: the published tables (Kazusa, HIVE-CUTs) grant no right to redistribute. NCBI places no restriction on
GenBank/RefSeq data, and 64 codon frequencies are a computed fact, so each table is counted from the genome's CDS and its
`source` names the assembly and the download date.

usage:  python scripts/codon_table_build.py [--cache DIR] [--only "E. coli"] [--list]
  --cache DIR  where the downloaded NCBI files are kept (default build/codon_cache; never inside the program)
Downloads one file at a time from ftp.ncbi.nlm.nih.gov over https. Needs Biopython (genetic code tables).

Which CDS count: length a multiple of 3, a start codon of the genetic code, a terminal stop, only A/C/G/T, no internal stop,
not pseudo or partial; for a eukaryote the longest CDS of each gene (one isoform per gene); mitochondrial and plastid genes
are left out (another genetic code, another usage). The final stop codon is counted, as Kazusa does.
"""
import argparse
import datetime
import gzip
import json
import sys
import urllib.request
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "app" / "codon_tables.json"
FTP = "https://ftp.ncbi.nlm.nih.gov/genomes/all/{p}/{a}/{b}/{c}/{asm}/{asm}_{what}"
CODONS = [a + b + c for a in "TCAG" for b in "TCAG" for c in "TCAG"]

# (name, RefSeq assembly accession, assembly name, genetic code table, eukaryote: one isoform per gene)
# Every accession was checked against NCBI's assembly database (esummary) before use.
ORGANISMS = [
    ("E. coli K-12 MG1655", "GCF_000005845.2", "ASM584v2", 11, False),
    ("B. subtilis 168", "GCF_000009045.1", "ASM904v1", 11, False),
    ("S. cerevisiae S288C", "GCF_000146045.2", "R64", 1, True),
    ("S. pombe 972h-", "GCF_000002945.2", "ASM294v3", 1, True),
    ("P. pastoris (K. phaffii) GS115", "GCF_000027005.1", "ASM2700v1", 1, True),
    ("Human (H. sapiens GRCh38)", "GCF_000001405.40", "GRCh38.p14", 1, True),
    ("Mouse (M. musculus GRCm39)", "GCF_000001635.27", "GRCm39", 1, True),
    ("Rat (R. norvegicus mRatBN7.2)", "GCF_015227675.2", "mRatBN7.2", 1, True),
    ("Chinese hamster (CHO, CriGri-PICRH-1.0)", "GCF_003668045.3", "CriGri-PICRH-1.0", 1, True),
    ("Zebrafish (D. rerio GRCz11)", "GCF_000002035.6", "GRCz11", 1, True),
    ("D. melanogaster (Release 6)", "GCF_000001215.4", "Release_6_plus_ISO1_MT", 1, True),
    ("C. elegans (WBcel235)", "GCF_000002985.6", "WBcel235", 1, True),
    ("Arabidopsis thaliana (TAIR10.1)", "GCF_000001735.4", "TAIR10.1", 1, True),
]


def url(acc, asm, what):
    d = acc.split("_")[1]
    return FTP.format(p=acc[:3], a=d[0:3], b=d[3:6], c=d[6:9], asm=f"{acc}_{asm}", what=what)


def fetch(acc, asm, what, cache):
    path = Path(cache) / f"{acc}_{what}"
    if not path.exists():
        cache.mkdir(parents=True, exist_ok=True)
        print(f"  downloading {url(acc, asm, what)}", flush=True)
        req = urllib.request.Request(url(acc, asm, what), headers={"User-Agent": "codon-table-build"})
        with urllib.request.urlopen(req, timeout=600) as r, open(path.with_suffix(".part"), "wb") as f:
            while chunk := r.read(1 << 20):
                f.write(chunk)
        path.with_suffix(".part").replace(path)
    return path


def organelles(report):
    """RefSeq accessions of the mitochondrion and plastid sequences, from an assembly report."""
    out = set()
    for line in Path(report).read_text(encoding="utf-8", errors="replace").splitlines():
        cells = line.split("\t")
        if not line.startswith("#") and len(cells) > 6 and cells[3] in ("Mitochondrion", "Chloroplast", "Plastid"):
            out.add(cells[6])
    return out


def records(path):
    head, seq = None, []
    with gzip.open(path, "rt", encoding="ascii", errors="replace") as f:
        for line in f:
            if line.startswith(">"):
                if head:
                    yield head, "".join(seq)
                head, seq = line.strip(), []
            else:
                seq.append(line.strip().upper())
    if head:
        yield head, "".join(seq)


def tag(head, key):
    i = head.find(f"[{key}=")
    return head[i + len(key) + 2:head.index("]", i)] if i >= 0 else None


def valid(head, s, starts, stops):
    return (len(s) % 3 == 0 and len(s) >= 6 and s[:3] in starts and s[-3:] in stops and set(s) <= set("ACGT")
            and "[pseudo=true]" not in head and "[partial=true]" not in head
            and not any(s[i:i + 3] in stops for i in range(0, len(s) - 3, 3)))


def count(path, skip, table, one_per_gene):
    """(codon Counter, CDS used, CDS rejected) of a *_cds_from_genomic.fna.gz file."""
    from Bio.Data import CodonTable
    t = CodonTable.unambiguous_dna_by_id[table]
    starts, stops = set(t.start_codons), set(t.stop_codons)
    best, rejected = {}, 0   # best: gene -> longest valid CDS
    for head, s in records(path):
        if head[1:].removeprefix("lcl|").rsplit("_cds_", 1)[0] in skip:
            continue
        if not valid(head, s, starts, stops):
            rejected += 1
            continue
        gene = (tag(head, "gene") or tag(head, "locus_tag") or head) if one_per_gene else head
        if gene not in best or len(s) > len(best[gene]):
            best[gene] = s
    n = Counter()
    for s in best.values():
        n.update(s[i:i + 3] for i in range(0, len(s), 3))
    return n, len(best), rejected


def build(entry, cache):
    name, acc, asm, table, euk = entry
    print(name, acc, flush=True)
    skip = organelles(fetch(acc, asm, "assembly_report.txt", cache))
    n, used, rejected = count(fetch(acc, asm, "cds_from_genomic.fna.gz", cache), skip, table, euk)
    total = sum(n.values())
    print(f"  {used} CDS, {total} codons ({rejected} rejected, {len(skip)} organelle sequences skipped)")
    today = datetime.date.today().isoformat()
    return {"name": name, "cds": used, "codons": total,
            "source": f"Counted by DNAtelier from the CDS of NCBI RefSeq {acc} ({asm}), downloaded {today}.",
            "note": (f"Genome-wide counts over {used} CDS ({total} codons), genetic code {table}"
                     + (", longest isoform of each gene." if euk else ".")),
            "code": table,
            "per_thousand": {c: round(1000 * n[c] / total, 2) for c in CODONS}}


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--cache", type=Path, default=ROOT / "build" / "codon_cache")
    ap.add_argument("--only", help="build only the organisms whose name contains this text")
    ap.add_argument("--list", action="store_true")
    a = ap.parse_args()
    if a.list:
        print("\n".join(f"{e[0]}  {e[1]}" for e in ORGANISMS))
        return
    have = {t["name"]: t for t in json.loads(OUT.read_text(encoding="utf-8"))} if OUT.exists() else {}
    for e in ORGANISMS:
        if not a.only or a.only.lower() in e[0].lower():
            have[e[0]] = build(e, a.cache)
    out = [have[e[0]] for e in ORGANISMS if e[0] in have]
    OUT.write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")
    print(f"wrote {len(out)} tables to {OUT}")


if __name__ == "__main__":
    sys.exit(main())
