"""Write the Tutorial files into demo/ (seeded, so the same bytes every time): the story of the tutorial is a clone that lost its
araBAD promoter and carries one silent change in araC, and these are the files it needs.

    python scripts/make_tutorial_files.py [folder]

- tutorial_plasmid.gb: pBAD30_eilR as designed, but with no annotation on the araBAD promoter (so nothing names it yet);
- tutorial_reads.bam (+ .bai): 150-base reads of the clone, mapped to that plasmid, with a few sequencing errors: the 28 bases of
  the promoter are missing in every read (a deletion Detect Features finds as the araBAD promoter) and base 4,132 is G where the
  design has A, a change that leaves AraC's protein as it is;
- tutorial_clone.gb: the clone as sequenced (no promoter, the silent change), the checkpoint for a reader who is lost after the edit step.
"""
import random
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tests"))
from bam_files import read, write_bam  # noqa: E402  (the stdlib BAM writer the tests use)
from dnatelier_core import Bam, Document  # noqa: E402

SOURCE = "pBAD30_eilR.gb"
PROMOTER = "araBAD promoter"          # the (285 bp) feature the design carries in pBAD30_eilR: removed from the plasmid file
FIRST, LAST = 4809, 4836              # 1-based, inclusive: the 28 bases the clone lacks (what Detect Features calls the araBAD promoter)
SILENT, WAS, NOW = 4132, "A", "G"     # the silent change in araC (TTT to TTC, Phe 134)
READ, STEP, MIN_ALIGNED, ERROR = 150, 5, 10, 0.004   # read length; one start every 5 bases is 30x; shortest aligned part; errors per base


def reads_of(clone, cut, length):
    """The reads of `clone` (a string) as a mapper puts them on the plasmid it came from, which has `length` more bases at `cut`
    (0-based: the first base the clone lacks). A read across the junction has the deletion in its CIGAR, or clips the side shorter than
    MIN_ALIGNED. Each base is wrong with probability ERROR, as an Illumina read is."""
    rng = random.Random(7)
    out = []
    for start in [*range(0, len(clone) - READ, STEP), len(clone) - READ]:   # (the last read ends on the last base)
        bases = "".join(rng.choice([b for b in "ACGT" if b != base]) if rng.random() < ERROR else base
                        for base in clone[start:start + READ])
        flag = 16 if rng.random() < 0.5 else 0
        name = f"tutorial_{start:05d}"
        left = cut - start
        if start + READ <= cut:
            out.append(read(name, start, [(READ, "M")], bases, flag))
        elif start >= cut:
            out.append(read(name, start + length, [(READ, "M")], bases, flag))
        elif left < MIN_ALIGNED:
            out.append(read(name, cut + length, [(left, "S"), (READ - left, "M")], bases, flag))
        elif READ - left < MIN_ALIGNED:
            out.append(read(name, start, [(left, "M"), (READ - left, "S")], bases, flag))
        else:
            out.append(read(name, start, [(left, "M"), (length, "D"), (READ - left, "M")], bases, flag))
    return out


def main(folder):
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    plasmid = Document(str(ROOT / "demo" / SOURCE))
    bases = plasmid.sequence().upper()
    assert bases[SILENT - 1] == WAS, "the silent change is not where the plasmid has its A"
    plasmid.delete_feature(next(f.index for f in plasmid.features() if f.label == PROMOTER))
    plasmid.save_genbank(str(folder / "tutorial_plasmid.gb"))

    clone = Document(str(folder / "tutorial_plasmid.gb"))
    clone.overwrite(SILENT - 1, NOW)
    clone.delete(FIRST - 1, LAST)
    clone.save_genbank(str(folder / "tutorial_clone.gb"))
    sequenced = bases[:SILENT - 1] + NOW + bases[SILENT:FIRST - 1] + bases[LAST:]
    bam = folder / "tutorial_reads.bam"
    write_bam(bam, [(plasmid.name, len(bases))], reads_of(sequenced, FIRST - 1, LAST - FIRST + 1))
    Path(f"{bam}.bai").unlink(missing_ok=True)   # (an index of an older BAM would be kept)
    Bam(str(bam))   # opening it writes the .bai next to it, so a read-only install folder never needs to
    for name in ("tutorial_plasmid.gb", "tutorial_clone.gb", "tutorial_reads.bam"):
        print(f"{folder / name}: {(folder / name).stat().st_size} bytes")


if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "demo")
