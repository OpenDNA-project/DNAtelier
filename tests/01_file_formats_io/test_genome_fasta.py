"""Indexed genome FASTA: fetching a stretch and searching it agree with plain slicing and a brute-force scan."""

import random
from pathlib import Path
import pytest

ROOT = Path(__file__).resolve().parents[2]

import dnatelier_core as core

COMP = str.maketrans("ACGTacgt", "TGCAtgca")


def rc(s):
    return s.translate(COMP)[::-1]


def rand_dna(rng, n, alphabet="ACGT"):
    return "".join(rng.choice(alphabet) for _ in range(n))


@pytest.fixture(scope="module")
def genome(tmp_path_factory):
    """Two chromosomes wrapped at 60 columns: one of 250 bases, one that is exactly two full lines (120)."""
    rng = random.Random(81)
    seqs = {"chr1": rand_dna(rng, 250), "chr2": rand_dna(rng, 120), "chr3": rand_dna(rng, 7)}
    path = tmp_path_factory.mktemp("genome") / "g.fa"
    path.write_text("".join(f">{n} some description\n" + "\n".join(s[i:i + 60] for i in range(0, len(s), 60)) + "\n" for n, s in seqs.items()))
    return core.Fasta(str(path)), seqs, path


def test_01_07_genome_fasta_fetch_and_search_match_slicing_and_brute_force(genome, tmp_path):
    """Indexed genome FASTA: sequences and fetch (first / last base, line breaks, the end), random ranges equal slicing; the
    search across a line break, on both strands, with overlapping hits and against a brute-force scan; the IUPAC search on
    the file agrees with find_motif; a one-record file is circular unless its header says [topology=linear], and a search and a
    document follow that."""
    # --- genome fasta sequences and fetch first last base line breaks and the end ---
    fa, seqs, path = genome
    assert fa.sequences() == [("chr1", 250), ("chr2", 120), ("chr3", 7)]
    assert path.with_name(path.name + ".fai").exists()
    for name, s in seqs.items():
        n = len(s)
        assert fa.fetch(name, 0, 1) == s[0], "first base"
        assert fa.fetch(name, n - 1, n) == s[-1], "last base"
        assert fa.fetch(name, 0, n) == s, "everything"
        assert fa.fetch(name, 0, n + 100) == s, "an end past the sequence is cut to it"
        assert fa.fetch(name, n - 3, n + 100) == s[-3:]
    s = seqs["chr1"]
    # across line breaks: 59|60, 119|120, 179|180, a range of several lines
    for a, b in ((58, 62), (59, 61), (60, 61), (59, 60), (118, 122), (179, 181), (10, 245), (0, 60), (0, 61), (60, 120)):
        assert fa.fetch("chr1", a, b) == s[a:b], (a, b)
    # the last base of a sequence whose length is a multiple of the line length (no short last line)
    assert fa.fetch("chr2", 119, 120) == seqs["chr2"][119] and fa.fetch("chr2", 60, 120) == seqs["chr2"][60:]
    # empty or inverted ranges: nothing
    assert fa.fetch("chr1", 5, 5) == "" and fa.fetch("chr1", 9, 5) == "" and fa.fetch("chr1", 250, 260) == ""
    with pytest.raises(OSError):
        fa.fetch("chrZ", 0, 5)
    # --- genome fasta random ranges equal slicing ---
    fa, seqs, _ = genome
    rng = random.Random(82)
    for _ in range(300):
        name = rng.choice(list(seqs))
        a = rng.randrange(0, len(seqs[name]))
        b = rng.randrange(a, len(seqs[name]) + 5)
        assert fa.fetch(name, a, b) == seqs[name][a:b]
    # --- genome fasta search across a line break and motif search agrees with find motif ---
    fa, seqs, _ = genome
    s = seqs["chr1"]
    across = s[57:63]                                # six bases straddling the first line break
    assert any(p == 57 for p, st in fa.search("chr1", across) if st == 1)
    # the IUPAC search on the file equals the one on a string
    for motif, mism in (("GARTTC", 0), ("ACGT", 1), ("NNGG", 0)):
        on_file = fa.search_motif("chr1", motif, max_mismatches=mism)
        on_string = core.find_motif(s, motif, max_mismatches=mism)
        assert on_file == on_string          # (this file has several records, so each is linear)
    # --- the topology of a FASTA record: its header tag, else one record = circular; a search and a document follow it ---
    wrap = tmp_path / "wrap.fa"
    wrap.write_text(">p\nTTCAAAAAGA\n")
    assert core.Fasta(str(wrap)).circular("p") and core.Document.from_fasta(str(wrap), "p").circular
    assert [h[:2] for h in core.Fasta(str(wrap)).search_motif("p", "GATTC", both=False)] == [(8, 13)], "GA|TTC across the origin"
    wrap.write_text(">p [topology=linear]\nTTCAAAAAGA\n")
    assert not core.Fasta(str(wrap)).circular("p") and not core.Document.from_fasta(str(wrap), "p").circular
    assert core.Fasta(str(wrap)).search_motif("p", "GATTC", both=False) == []
    # --- search on both strands, overlapping hits, against a brute-force scan ---
    rng = random.Random(83)
    filler = lambda n: rand_dna(rng, n, "AC")     # no G or T, so no accidental hit for a motif that has both
    motif = "GATTACA"
    seq = filler(30) + motif + filler(40) + rc(motif) + filler(25) + "AAAAAAAAA" + filler(5) + "GAATTC" + filler(10)
    path = tmp_path / "s.fa"
    path.write_text(">s\n" + "\n".join(seq[i:i + 60] for i in range(0, len(seq), 60)) + "\n")
    fa = core.Fasta(str(path))
    assert fa.search("s", motif) == [(30, 1), (77, -1)]
    assert fa.search("s", rc(motif)) == [(30, -1), (77, 1)], "the reverse complement of the motif finds the same places, strands swapped"
    assert fa.search("s", motif.lower()) == fa.search("s", motif), "case does not matter"
    # overlapping hits: AAAA in nine A is found at six positions, one after the other (and as TTTT on the other strand)
    a_start = seq.index("AAAAAAAAA")
    assert [p for p, st in fa.search("s", "AAAA") if a_start <= p <= a_start + 5] == list(range(a_start, a_start + 6))
    # a palindrome is reported once, on the top strand
    e = seq.index("GAATTC")
    assert fa.search("s", "GAATTC") == [(e, 1)]
    # against a brute-force scan, for several motifs, including ones across a line break (60)
    for m in ("AC", "ACA", "CA" * 5, "GAT", "TACAC"):
        expect = []
        for i in range(len(seq) - len(m) + 1):
            w = seq[i:i + len(m)]
            if w == m:
                expect.append((i, 1))
            elif w == rc(m):
                expect.append((i, -1))
        assert fa.search("s", m) == expect, m
    assert fa.search("s", "") == [] and fa.search("s", "G" * 500) == []
def test_01_51_a_fasta_header_that_is_not_utf_8_keeps_its_name(tmp_path):
    """A sequence's name is the first word of its header, and the header is the one piece of a FASTA file that is text rather
    than bases. A file from a Windows program holds `é` as the single byte 0xE9, which is not UTF-8: the name used to be read
    with the byte replaced by U+FFFD, so the name shown was wrong, and saving that record as GenBank wrote the wrong name into
    the LOCUS line, where it stays.

    The index (`.fai`) holds the names too. One written by another program from the same file is in the same encoding, and
    refusing it cost the user the whole file."""
    name = "plasmide_modifié"
    path = tmp_path / "win.fa"
    path.write_bytes(f">{name} un essai\nACGTACGTAC\n>second\nGGGGCCCC\n".encode("cp1252"))

    fa = core.Fasta(str(path))
    assert [n for n, _ in fa.sequences()] == [name, "second"], "the name is the character, not a replacement"
    assert fa.fetch(name, 0, 4) == "ACGT"
    assert core.Document.from_fasta(str(path), name).name == name, "and it is the name a document saved as GenBank keeps"

    # the index another program wrote from the same file, in the same encoding
    index = Path(str(path) + ".fai")
    assert index.exists(), "opening the file wrote one"
    index.write_bytes(index.read_bytes().decode("utf-8").encode("cp1252"))
    assert [n for n, _ in core.Fasta(str(path)).sequences()] == [name, "second"]
