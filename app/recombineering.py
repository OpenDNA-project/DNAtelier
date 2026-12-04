"""Recombineering engine (λ Red, dsDNA cassette): design the primers and the recombinant genome for a cassette that
replaces a region of the genome. No widgets here."""
from types import SimpleNamespace

from assembly import anneal_len, snapshot
from editor import reverse_complement as rc
from user_error import UserError

MAX_HOMOLOGY = 50_000   # longest homology the panel offers
HOMOLOGY = 50      # nt of homology on each side of the cassette
DEFAULT_TM = 60.0   # annealing Tm of the cassette primers
LIMITS = {"homology": (35, MAX_HOMOLOGY), "annealing_tm": (45.0, 72.0)}   # what the panel's boxes accept; the command line warns beyond


def _bases(doc):
    return doc.sequence(0, None).upper()


def apply(genome, start, end, bases, features):
    """A new Document: `genome` with [start, end) replaced by `bases` (and their `features`, located inside `bases`). On a
    circular genome `end` may pass the length: the region then runs through the origin, which stays where it was."""
    n = genome.length
    if not 0 <= start <= n or end < start or end - start > n or (end > n and not genome.circular):
        raise UserError("the region to replace does not fit the genome")
    doc = snapshot(genome, f"{genome.name} (recombinant)")
    if end > n:
        doc.paste(start, n, bases, features)
        doc.paste(0, end - n, "", [])
    else:
        doc.paste(start, end, bases, features)
    return doc


def _arm(seq, i, j, circular):
    """seq[i:j], looping round the origin of a circular genome."""
    n = len(seq)
    if i < 0 or j > n:
        if not circular or j - i > n:
            raise UserError("no room for the homology next to the region")
        return (seq + seq)[i % n:i % n + j - i]
    return seq[i:j]


def primer_rows(left, right, c, tm=DEFAULT_TM, stem="Rec"):
    """The two primers that amplify cassette `c` (bases, in the orientation it goes in) with the homologies as 5' tails."""
    if not c:
        return []
    nf, nr = anneal_len(c, tm), anneal_len(rc(c), tm)
    return [(f"{stem}-F", left + c[:nf], nf, "recombineering"), (f"{stem}-R", rc(right) + rc(c)[:nr], nr, "recombineering")]


def design(genome, cassette, start, end, left=HOMOLOGY, right=HOMOLOGY, flip=False, tm=DEFAULT_TM):
    """The cassette (a Document) replaces genome[start:end]. `flip`: it goes in reverse-complemented. An empty cassette is a
    deletion (no primers: nothing to amplify), start == end an insertion. Returns SimpleNamespace(left, right: the
    homologies; rows: [(name, 5'->3' sequence, annealing length, "recombineering")]; product: the recombinant Document)."""
    g = _bases(genome)
    arms = (_arm(g, start - left, start, genome.circular), _arm(g, end, end + right, genome.circular))
    cas = snapshot(cassette)
    if flip:
        cas.reverse_complement()
    c = _bases(cas)
    rows = primer_rows(arms[0], arms[1], c, tm)
    feats = [(f.kind, f.location, f.qualifiers) for f in cas.copy_features(0, cas.length)]
    return SimpleNamespace(left=arms[0], right=arms[1], rows=rows, product=apply(genome, start, end, c, feats))


def design_primers(genome, cassette, start, end, left=HOMOLOGY, right=HOMOLOGY, flip=False, tm=DEFAULT_TM):
    """`design` without the recombinant genome (a bacterial genome is megabytes to copy): SimpleNamespace(left, right, rows) only."""
    g = _bases(genome)
    arms = (_arm(g, start - left, start, genome.circular), _arm(g, end, end + right, genome.circular))
    cas = snapshot(cassette)
    if flip:
        cas.reverse_complement()
    return SimpleNamespace(left=arms[0], right=arms[1], rows=primer_rows(arms[0], arms[1], _bases(cas), tm))
