"""Writes a human-genome-sized FASTA for the README picture of the chromosome list: the 24 chromosomes and the mitochondrion of
GRCh38 at their real lengths, and a dozen of its unplaced, random, alt and decoy contigs. The bases are invented (a fixed random
block, repeated), so only the names and lengths are the genome's.

    python scripts/make_demo_genome.py            writes demo/_generated/human_genome_demo.fa (3.1 GB, a minute) unless it is there

It is never committed (demo/_generated/ is in .gitignore): the picture script makes it when it needs it.
"""
import random
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "demo" / "_generated" / "human_genome_demo.fa"
PLACED = {  # GRCh38 primary assembly, bases
    "chr1": 248956422, "chr2": 242193529, "chr3": 198295559, "chr4": 190214555, "chr5": 181538259, "chr6": 170805979,
    "chr7": 159345973, "chr8": 145138636, "chr9": 138394717, "chr10": 133797422, "chr11": 135086622, "chr12": 133275309,
    "chr13": 114364328, "chr14": 107043718, "chr15": 101991189, "chr16": 90338345, "chr17": 83257441, "chr18": 80373285,
    "chr19": 58617616, "chr20": 64444167, "chr21": 46709983, "chr22": 50818468, "chrX": 156040895, "chrY": 57227415, "chrM": 16569}
OTHER = {  # a few of the ~700 unplaced, random, alt and decoy sequences of the UCSC hg38 file
    "chr1_KI270706v1_random": 175055, "chr1_KI270707v1_random": 32032, "chr1_KI270708v1_random": 127682,
    "chr22_KI270731v1_random": 150754, "chrUn_KI270302v1": 2274, "chrUn_KI270303v1": 1942, "chrUn_KI270304v1": 2165,
    "chrUn_KI270305v1": 1472, "chrUn_KI270310v1": 1201, "chrUn_GL000195v1": 182896, "chrUn_GL000219v1": 179198, "chrEBV": 171823}
LINE = 60


def write(path=OUT):
    """Write the file (the placed records, then the others, as a UCSC file lists them)."""
    path.parent.mkdir(parents=True, exist_ok=True)
    rng = random.Random(38)
    block = "".join(rng.choice("ACGT") for _ in range(LINE * 5000))   # 300 kb, cycled
    lines = [block[i:i + LINE] for i in range(0, len(block), LINE)]
    chunk = "\n".join(lines) + "\n"
    part = path.with_suffix(".part")
    with part.open("w", newline="\n") as f:
        for name, length in {**PLACED, **OTHER}.items():
            f.write(f">{name}\n")
            full, rest = divmod(length, len(block))
            for _ in range(full):
                f.write(chunk)
            rest_lines = [block[i:min(i + LINE, rest)] for i in range(0, rest, LINE)]
            f.write("\n".join(rest_lines) + "\n" if rest_lines else "")
    part.replace(path)
    return path


def ensure():
    """The path of the demo genome, written first if it is not there."""
    if not OUT.exists():
        print(f"Writing {OUT} (3.1 GB)…", file=sys.stderr)
        write()
    return OUT


if __name__ == "__main__":
    print(ensure())
