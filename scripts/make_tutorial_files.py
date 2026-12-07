"""Write the Tutorial files into demo/ (seeded, so the same bytes every time): the story of the tutorial is a clone that lost its
araBAD promoter, and these are the three files it needs.

    .venv\\Scripts\\python.exe scripts/make_tutorial_files.py [folder]

- tutorial_plasmid.gb: pBAD30_eilR as designed, but with no annotation on the araBAD promoter (so the stretch is not named yet);
- tutorial_reads.bam (+ .bai): 150-base reads of the clone, mapped to that plasmid: nothing over the promoter, reads clipped at
  both of its ends (what a short-read aligner gives for a deletion longer than a read);
- tutorial_clone.gb: the plasmid without the stretch, the checkpoint for a reader who is lost after the edit step.
"""
import random
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tests"))
from bam_files import read, write_bam  # noqa: E402  (the stdlib BAM writer the tests use)
from dnatelier_core import Bam, Document  # noqa: E402

SOURCE = "pBAD30_eilR.gb"
PROMOTER = "araBAD promoter"
READ, STEP, MIN_ALIGNED = 150, 5, 30   # read length; one start every 5 bases is 30x; shortest aligned part a mapper keeps


def reads_of(clone, cut, length):
    """The reads of `clone` (a string) as a mapper puts them on the plasmid it came from, which has `length` more bases at `cut`
    (0-based: the first base the clone lacks). A read across the junction keeps its longer side and clips the other."""
    rng = random.Random(7)
    out = []
    for start in [*range(0, len(clone) - READ, STEP), len(clone) - READ]:   # (the last read ends on the last base)
        bases = clone[start:start + READ]
        flag = 16 if rng.random() < 0.5 else 0
        name = f"tutorial_{start:05d}"
        if start + READ <= cut:
            out.append(read(name, start, [(READ, "M")], bases, flag))
        elif start >= cut:
            out.append(read(name, start + length, [(READ, "M")], bases, flag))
        else:
            left = cut - start
            if left >= READ - left and left >= MIN_ALIGNED:
                out.append(read(name, start, [(left, "M"), (READ - left, "S")], bases, flag))
            elif READ - left >= MIN_ALIGNED:
                out.append(read(name, cut + length, [(left, "S"), (READ - left, "M")], bases, flag))
    return out


def main(folder):
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    plasmid = Document(str(ROOT / "demo" / SOURCE))
    promoter = next(f for f in plasmid.features() if f.label == PROMOTER)
    (first, last), = promoter.spans   # 0-based start, end exclusive
    bases = plasmid.sequence().upper()
    plasmid.delete_feature(promoter.index)
    plasmid.save_genbank(str(folder / "tutorial_plasmid.gb"))

    clone = Document(str(folder / "tutorial_plasmid.gb"))
    clone.delete(first, last)
    clone.save_genbank(str(folder / "tutorial_clone.gb"))
    cut = bases[:first] + bases[last:]
    bam = folder / "tutorial_reads.bam"
    write_bam(bam, [(plasmid.name, len(bases))], reads_of(cut, first, last - first))
    Path(f"{bam}.bai").unlink(missing_ok=True)   # (an index of an older BAM would be kept)
    Bam(str(bam))   # opening it writes the .bai next to it, so a read-only install folder never needs to
    for name in ("tutorial_plasmid.gb", "tutorial_clone.gb", "tutorial_reads.bam"):
        print(f"{folder / name}: {(folder / name).stat().st_size} bytes")


if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "demo")
