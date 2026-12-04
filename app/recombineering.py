"""Recombineering engine (λ Red, dsDNA cassette): design the primers and the recombinant genome for a cassette that
replaces a region of the genome. No widgets here."""
from types import SimpleNamespace

from assembly import ANNEAL_TM, anneal_len, snapshot
from editor import reverse_complement as rc
from user_error import UserError

MAX_HOMOLOGY = 50_000   # longest homology the panel offers
HOMOLOGY = 50      # nt of homology on each side of the cassette
DEFAULT_TM = ANNEAL_TM   # annealing Tm of the cassette primers (the one the other oligo designers aim for)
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


def stem_of(start, end, stem=None):
    """What the cassette's primers are called: "Rec 101-121" names the region they replace (first base, last base), so two designs
    on one genome never share a name. The panel and the `recombineering` command name them the same way."""
    return stem or f"Rec {start + 1}-{end}"


def region_warnings(genome, start, end):
    """What replacing genome[start:end) costs its annotations: one sentence per feature the region removes outright and per feature
    it cuts in two. `end` above the length (or `start` below 0) when the region runs through the origin."""
    import units
    n = genome.length
    if start < 0:
        start, end = start + n, end + n
    covered = [(start, min(end, n))] + ([(0, end - n)] if end > n else [])   # (a region through the origin is two pieces)
    out = []
    for f in genome.features():   # (by the parts of a feature: one that joins the two ends of the plasmid is not "all of it")
        parts = units.pieces(f, n, genome.circular)
        if f.kind == "source" or not any(s < b and a < e for s, e in parts for a, b in covered):
            continue
        if all(any(a <= s and e <= b for a, b in covered) for s, e in parts):
            out.append(f"The region removes the {f.kind} {f.label!r} ({f.location}).")
        else:
            out.append(f"The region cuts the {f.kind} {f.label!r} ({f.location}): only part of it is replaced.")
    return out


def attach_primers(doc, rows):
    """The cassette's two primers placed on the recombinant `doc` where they bind, the way the panel puts a fragment's primers on
    the product it opens."""
    if rows:
        from assembly import transfer_primers
        transfer_primers(doc, [SimpleNamespace(fwd=r[:2], rev=None) for r in rows if r])
    return doc


def design(genome, cassette, start, end, left=HOMOLOGY, right=HOMOLOGY, flip=False, tm=DEFAULT_TM, stem=None):
    """The cassette (a Document) replaces genome[start:end]. `flip`: it goes in reverse-complemented. An empty cassette is a
    deletion (no primers: nothing to amplify), start == end an insertion. Returns SimpleNamespace(left, right: the
    homologies; rows: [(name, 5'->3' sequence, annealing length, "recombineering")]; product: the recombinant Document)."""
    g = _bases(genome)
    arms = (_arm(g, start - left, start, genome.circular), _arm(g, end, end + right, genome.circular))
    cas = snapshot(cassette)
    if flip:
        cas.reverse_complement()
    c = _bases(cas)
    rows = primer_rows(arms[0], arms[1], c, tm, stem_of(start, end, stem))
    feats = [(f.kind, f.location, f.qualifiers) for f in cas.copy_features(0, cas.length)]
    product = attach_primers(apply(genome, start, end, c, feats), rows)
    return SimpleNamespace(left=arms[0], right=arms[1], rows=rows, product=product)


def design_primers(genome, cassette, start, end, left=HOMOLOGY, right=HOMOLOGY, flip=False, tm=DEFAULT_TM, stem=None):
    """`design` without the recombinant genome (a bacterial genome is megabytes to copy): SimpleNamespace(left, right, rows) only."""
    g = _bases(genome)
    arms = (_arm(g, start - left, start, genome.circular), _arm(g, end, end + right, genome.circular))
    cas = snapshot(cassette)
    if flip:
        cas.reverse_complement()
    return SimpleNamespace(left=arms[0], right=arms[1], rows=primer_rows(arms[0], arms[1], _bases(cas), tm, stem_of(start, end, stem)))
