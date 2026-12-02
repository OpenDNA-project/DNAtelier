"""Comparing what we read with what Biopython reads, shared by the tests that read and write sequence files.

Biopython is an independent reader: when it finds the same bases, features, locations and qualifiers in a file as we do, a
reader that quietly drops something cannot hide behind its own writer (save, reload, agree with itself).
"""
import os
import tempfile
from pathlib import Path

os.environ.setdefault("DNATELIER_DATA_DIR", tempfile.mkdtemp(prefix="dnatelier_test_"))
ROOT = Path(__file__).resolve().parent.parent

from Bio import SeqIO

import units


def snap(doc):
    """Everything a save must keep: name, definition, topology, bases (as typed) and every feature as written."""
    return {
        "name": doc.name, "definition": doc.definition, "circular": doc.circular, "bases": doc.sequence(),
        "features": [(f.kind, f.location, f.qualifiers) for f in doc.features()],
    }


def bio_read(path):
    with open(path, encoding="utf-8") as fh:          # our files are UTF-8; Biopython would use the console's code page
        return SeqIO.read(fh, "genbank")


# Qualifiers written without quotes (/anticodon=(pos:..,aa:Asn,seq:gtt)) have no spaces in their canonical form. When one is
# long enough to wrap, we join the lines with nothing and Biopython joins them with a space, so the two readings differ by
# whitespace alone. Ours is the canonical form; the difference is allowed here, and only for these keys.
UNQUOTED = {"anticodon", "transl_except", "rpt_unit_range", "compare", "citation"}


def our_parts(f, doc):
    """The parts as a file writes them: a feature across the origin (one range past the length in memory) cut at the origin."""
    return sorted(units.pieces(f, doc.length, doc.circular))


def bio_parts(f):
    """Positions only. A join may mix strands (join(1..10,complement(20..30))); we hold one strand per feature and
    Biopython one per part, so only `strands` below compares them, and only when the feature has a single strand."""
    return sorted((int(p.start), int(p.end)) for p in f.location.parts)


def strands(f):
    """The one strand of every part, or None when the parts disagree (a join across both strands)."""
    found = {p.strand for p in f.location.parts}
    return found.pop() if len(found) == 1 else None


def bio_qualifiers(f):
    return {k: list(v) for k, v in f.qualifiers.items()}


def our_qualifiers(f):
    out = {}
    for k, v in f.qualifiers:
        out.setdefault(k, []).append("" if v is None else v)
    return out


def assert_biopython_agrees(path, doc):
    """Our reading of the file in memory = Biopython's reading of the file on disk."""
    rec = bio_read(path)
    assert str(rec.seq) == doc.sequence().upper()                    # Biopython upper-cases; we keep the case as typed
    assert rec.annotations["topology"] == ("circular" if doc.circular else "linear")
    assert rec.id == doc.name or rec.name == doc.name
    feats = doc.features()
    assert len(rec.features) == len(feats)
    for ours, theirs in zip(feats, rec.features):
        assert theirs.type == ours.kind
        assert bio_parts(theirs) == our_parts(ours, doc), ours.location
        theirs_strand = strands(theirs)
        assert theirs_strand in (None, ours.strand or 1), ours.location
        assert_qualifiers_agree(ours, theirs)


def assert_qualifiers_agree(ours, theirs):
    """Same keys, same values in the same order, except for an unquoted qualifier that differs only by the whitespace a
    wrapped line leaves behind (see UNQUOTED)."""
    mine, bio = our_qualifiers(ours), bio_qualifiers(theirs)
    assert sorted(mine) == sorted(bio), ours.location
    for key, values in mine.items():
        if bio[key] == values:
            continue
        assert key in UNQUOTED, (ours.location, key, values, bio[key])
        assert ["".join(v.split()) for v in values] == ["".join(v.split()) for v in bio[key]], (ours.location, key)
