"""Made-up sequences shared by several test files (HGVS, the KLD batch): a short CDS and a small plasmid that holds it on both strands."""

import random

import mutation
from dnatelier_core import Document

CDS = "ATGGCTGAAAAATTTGGTTAA"   # M A E K F G *


def dna(n, seed):
    r = random.Random(seed)
    return "".join(r.choice("ACGT") for _ in range(n))


def plasmid():
    """521 bp circle: gx = CDS at 101..121 (forward), gy = the same CDS on the reverse strand at 401..421."""
    seq = dna(100, 1) + CDS + dna(279, 2) + mutation.reverse_complement(CDS) + dna(100, 3)
    doc = Document.new_sequence("t", seq, True)
    doc.add_features([("CDS", "101..121", [("label", "gx")]), ("CDS", "complement(401..421)", [("label", "gy")])])
    return doc, seq
