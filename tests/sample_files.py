"""The real sequence files the tests use, from demo/: copied once into a temporary folder, so a test that saves (or a bug that
saves where it should not) can never change the files shipped with the program.

- PLASMID: pBAD30_eilR.gb, the main plasmid of the tests (araC / eilR, 7 primer sites, one across the origin).
- PLASMID2: pFG051_Chlor.gb, a second plasmid (15 primer sites, many misc_features; 2 primer sites and the 2
  test_feature_ori_* features cross the origin).
- DNA_FILE: pFG051_Chlor.dna, the same plasmid as the original .dna file (not cleaned up): only for tests of reading .dna files.
- GENOME: BW25113_2026.gb, the E. coli genome (4.6 Mb).
- VIBRIO: vibrio_cholerae_N16961.gb, Vibrio cholerae N16961 (NCBI RefSeq): two chromosomes in one GenBank file.
- EDGE_CASES: edge_cases.gb, made up: every odd location form and awkward qualifier in one circular record.
- VECTOR / INSERT / TERMINATOR: the made-up demo_*.gb fragments of the tutorial (see scripts/make_demo_files.py).

SEQUENCE_FILES is all of them with the kind of reader each needs, for the tests that must run on every file.
"""
import shutil
import tempfile
from pathlib import Path

DEMO = Path(__file__).resolve().parent.parent / "demo"
_folder = Path(tempfile.mkdtemp(prefix="opendna_samples_"))


def _copy(name):
    source = DEMO / name
    target = _folder / name
    if source.exists():
        shutil.copyfile(source, target)
    return target   # missing source: a path that does not exist, so the tests that need it skip


PLASMID = _copy("pBAD30_eilR.gb")
PLASMID2 = _copy("pFG051_Chlor.gb")
DNA_FILE = _copy("pFG051_Chlor.dna")
GENOME = _copy("BW25113_2026.gb")
VIBRIO = _copy("vibrio_cholerae_N16961.gb")
EDGE_CASES = _copy("edge_cases.gb")
VECTOR = _copy("demo_vector.gb")
INSERT = _copy("demo_insert.gb")
TERMINATOR = _copy("demo_terminator.gb")

# (id, path, kind) of every sequence file a reader must handle. `kind` says which checks apply:
#   "genbank"  GenBank text: Biopython reads the same file, so it is the oracle for what we read.
#   "snapgene" the binary .dna: no GenBank text to compare the original with, only what we write from it.
#   "multi"    several records in one file: Document() refuses it, each record is read on its own.
SEQUENCE_FILES = [
    ("plasmid_gb", PLASMID, "genbank"),
    ("plasmid2_gb", PLASMID2, "genbank"),            # 2 primer sites + 2 features across the origin, both strands
    ("plasmid2_dna", DNA_FILE, "snapgene"),          # the same plasmid, the original binary file
    ("edge_cases", EDGE_CASES, "genbank"),           # every odd location form and qualifier
    ("vector", VECTOR, "genbank"),
    ("insert", INSERT, "genbank"),
    ("terminator", TERMINATOR, "genbank"),
    ("genome", GENOME, "genbank"),                   # 4.6 Mb, minus-strand joins
    ("vibrio", VIBRIO, "multi"),                     # two chromosomes
]


def crosses_origin(feature, doc):
    """True when `feature` runs through the origin of a circular sequence.

    Such a feature is held as ONE range whose end is past the length (join(...) only in files), so its last range ends
    past the length. Every test asks this one question the same way."""
    return doc.circular and bool(feature.spans) and feature.spans[-1][1] > doc.length
