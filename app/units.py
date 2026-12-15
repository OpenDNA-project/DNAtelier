"""How the program reads where a feature is, on a line or a circle (`spans`, `pieces`, `extent`, `contains`, `bases`, `read_dna`), then
transcription units as features. The core holds a feature across the origin of a circle as ONE stretch in unwrapped coordinates
(join(4800..4862,1..20) on 4862 bases is `f.spans == [(4799, 4882)]`; only the tail of a feature of several parts passes the length),
a position is always read modulo the length, and the GenBank `join(...)` form is only how a file writes it. So `f.spans` is the
truth and these are the few ways to read it: `pieces` when the parts must lie inside the sequence (slicing, drawing a line),
`extent` for the hull. Never take min/max of `f.spans` anywhere else (a test enforces it).

Transcription units as features: an mRNA feature from a promoter to the end of its terminator, with a program-specific
qualifier (like the Cas9 guides' DNAtelier_cas9) that tells the views to draw it as a unit rather than an arrow:

    ───────━━━━━━━━━━━━━━━━━━━━━━━━━━┫      (minus strand: mirrored)
    promoter  +1 (transcription start)   terminator

a thin line over the promoter, a thicker one from the transcription start (+1) on, and a T bar where the terminator stops
it (an arrow head when nothing stops it: it runs on). Other programs see an ordinary mRNA feature.

The qualifier value is "tss=<bases from the 5' end to +1>;end=<how it ends>;stopped=<1 or 0>;exact=<1 or 0>", exact
when +1 is known to the base (an annotated TSS, a T7 / T3 / SP6 promoter): only then do the views write "+1" there. No Qt
here.
"""
from types import SimpleNamespace

TU_KEY = "DNAtelier_tu"
KIND = "mRNA"


def tu_qualifier(tss, ending, stopped, exact=False):
    return TU_KEY, (f"tss={max(0, int(tss))};end={ending.replace(';', ',')};stopped={1 if stopped else 0};"
                    f"exact={1 if exact else 0}")


def tu_of(feature):
    """SimpleNamespace(tss, ending, stopped) of a feature saved as a unit, or None."""
    value = next((v for k, v in feature.qualifiers if k == TU_KEY), None)
    if value is None:
        return None
    fields = dict(part.split("=", 1) for part in value.split(";") if "=" in part)
    try:
        tss = int(fields.get("tss", 0))
    except ValueError:
        tss = 0
    return SimpleNamespace(tss=tss, ending=fields.get("end", ""), stopped=fields.get("stopped", "1") != "0",
                           exact=fields.get("exact", "0") == "1")


def is_tu(feature):
    return any(k == TU_KEY for k, _ in feature.qualifiers)


def spans(f, n, circular):
    """[(start, end)] of the parts of `f` (0-based, end excluded) in reading order, as the core holds them: on a circle a part that
    goes round the origin continues past `n` (join(4800..4862,1..20) is [(4799, 4882)]); read positions modulo n."""
    return list(f.spans)


def is_site(f):
    """`f` is a site between two bases (`340^341`): every part is zero-width."""
    return bool(f.spans) and all(a == b for a, b in f.spans)


def site_boundary(f, n, circular):
    """The boundary k (0..n) of a site: the gap after base k (1-based), the number GFF3 gives as start = end. The origin of a circle is n."""
    k = f.spans[0][1] % n if circular and n else f.spans[0][1]
    return n if circular and n and k == 0 else k


def site_cell(k, n):
    """The base a site at boundary k (the gap before base k) is drawn and found with: the base after the gap, the last base for the
    gap after the end. The core's window query (`Document.features_in`) follows the same rule."""
    return min(k, max(n - 1, 0))


def pieces(f, n, circular):
    """`spans` cut at the origin so every piece lies inside the sequence: join(4800..4862,1..20) is [(4799, 4862), (0, 20)]. For what
    slices the sequence or draws one line from 0 to n."""
    out = []
    for a, b in f.spans:
        if not (circular and n) or b <= n:
            out.append((a, b))
        elif a == b:
            out.append((a % n, a % n))
        while circular and n and a < b and b > n:   # one piece per turn of the circle
            turn = a // n * n
            end = min(b, turn + n)
            out.append((a - turn, end - turn))
            a = end
    return out


def runs(cells):
    """[(start, end)] of the consecutive stretches of a sorted list of positions."""
    out = []
    for c in cells:
        if out and out[-1][1] == c:
            out[-1][1] = c + 1
        else:
            out.append([c, c + 1])
    return [tuple(r) for r in out]


def location_text(spans, strand, length):
    """GenBank location text of the base ranges `spans` [(start, end)] (0-based, end excluded) on `strand`, when the part of a range past
    base `length` carries on at the start of a circle that long (a range may go on past it, or start past it). Written from the ranges: a
    fuzzy `<` or `>` mark is lost, which only matters for a feature that wraps."""
    parts = []
    for s, e in spans:
        if e <= length:
            parts.append((s, e))
        elif s >= length:
            parts.append((s - length, e - length))
        else:
            parts += [(s, length), (0, e - length)]
    where = ",".join(f"{s + 1}..{e}" for s, e in parts)
    where = f"join({where})" if len(parts) > 1 else where
    return f"complement({where})" if strand < 0 else where


def extent(f, n, circular):
    """(start, end) of a feature on the sequence, end past the origin when it wraps (join(x..n,1..y)). A feature with no part on this
    record (a remote location like J00194.1:100..202) has the empty extent (0, 0): safe to read, nothing to draw or select."""
    parts = spans(f, n, circular)
    if not parts:
        return 0, 0
    return min(a for a, _ in parts), max(b for _, b in parts)


def contains(f, pos, n, circular):
    """Base `pos` (read modulo `n` on a circle) is in one of the parts of `f`."""
    p = pos % n if circular and n else pos
    return any(a <= p < b or (circular and a <= p + n < b) for a, b in spans(f, n, circular))


def overlaps(a, b, start, end, n, circular):
    """[a, b) and [start, end) share a base; on a circle either may pass `n` (positions read modulo n)."""
    return any(a + k < end and b + k > start for k in ((-n, 0, n) if circular and n else (0,)))


def bases(doc, a, b):
    """The bases a..b (0-based, end excluded) of `doc`; on a circular sequence a or b may lie outside it (they are read modulo the length)."""
    n = doc.length
    if not doc.circular:
        return doc.sequence(max(0, a), min(b, n))
    out = ""
    while a < b:
        s = a % n
        e = min(n, s + b - a)
        out += doc.sequence(s, e)
        a += e - s
    return out


def read_dna(doc, f):
    """The bases under the parts of `f`, part after part in the order the feature lists them, top strand (a part through the origin read across it)."""
    return "".join(bases(doc, a, b) for a, b in spans(f, doc.length, doc.circular))


def strand_dna(doc, f):
    """The bases of `f` read in its own direction: read_dna, reverse-complemented on the minus strand (a feature's DNA everywhere:
    the `feature` command, a library part, a stored primer)."""
    from editor import reverse_complement   # (here: editor imports units)
    seq = read_dna(doc, f)
    return reverse_complement(seq) if f.strand < 0 else seq


def geometry(f, n, circular):
    """How to draw unit `f`: SimpleNamespace(pieces [(a, b, thick)] on the sequence (none crossing the origin),
    tss (the gap where +1 starts), end (the gap at the 3' end), stopped, strand). None if `f` is not a unit."""
    tu = tu_of(f)
    if tu is None or not n:
        return None
    strand = f.strand or 1
    start, end = extent(f, n, circular)
    tss = min(tu.tss, end - start)
    q = (start + tss) % n if strand > 0 else (end - tss) % n

    def downstream(x):   # base x is at or after +1 (bases counted from the 5' end)
        d = (x - start) % n if strand > 0 else (end - 1 - x) % n
        return d >= tss

    drawn = []
    for a, b in pieces(f, n, circular):
        if a < q < b:
            drawn += [(a, q, strand < 0), (q, b, strand > 0)]   # thick on the side +1 reads into
        elif b > a:
            drawn.append((a, b, downstream(a)))
    three = (end % n or n) if strand > 0 else start % n
    return SimpleNamespace(pieces=drawn, tss=q, end=three, stopped=tu.stopped, strand=strand, ending=tu.ending,
                           exact=tu.exact)
