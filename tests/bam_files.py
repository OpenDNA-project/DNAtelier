"""A BAM file written with nothing but the standard library, for the tests that need reads (pileup, coverage, variants)."""
import struct
import zlib
from pathlib import Path


def _reg2bin(beg, end):
    """The BAM index bin of [beg, end) (SAM spec section 5.3)."""
    end -= 1
    for shift, offset in ((14, 4681), (17, 585), (20, 73), (23, 9), (26, 1)):
        if beg >> shift == end >> shift:
            return offset + (beg >> shift)
    return 0


def _bgzf(data):
    """BGZF (blocked gzip) of `data`, with the empty end-of-file block the format asks for."""
    out = b""
    for i in range(0, len(data), 0xff00):
        chunk = data[i:i + 0xff00]
        comp = zlib.compressobj(6, zlib.DEFLATED, -15)
        body = comp.compress(chunk) + comp.flush()
        size = len(body) + 25            # block size minus 1: 18 header + body + 8 trailer - 1
        out += struct.pack("<BBBBIBBHBBHH", 31, 139, 8, 4, 0, 0, 255, 6, 66, 67, 2, size)
        out += body + struct.pack("<II", zlib.crc32(chunk), len(chunk))
    return out + bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")

CIGAR_CODES = {"M": 0, "I": 1, "D": 2, "N": 3, "S": 4, "H": 5, "P": 6, "=": 7, "X": 8}
SEQ_CODES = {c: i for i, c in enumerate("=ACMGRSVTWYHKDBN")}


def read(name, pos, cigar, seq, flag=0, mapq=60, qual=None, ref_id=0, mate_ref=-1, mate_pos=-1, tlen=0):
    """One read: `cigar` like [(5, "S"), (45, "M")]; `qual` a list of base qualities, or None for 'not stored'."""
    return dict(name=name, pos=pos, cigar=cigar, seq=seq, flag=flag, mapq=mapq, qual=qual, ref_id=ref_id,
                mate_ref=mate_ref, mate_pos=mate_pos, tlen=tlen)


def write_bam(path, refs, reads):
    """A coordinate-sorted BAM written with nothing but the standard library: `refs` = [(name, length)]; reads sorted here."""
    text = b"@HD\tVN:1.6\tSO:coordinate\n"
    head = b"BAM\1" + struct.pack("<i", len(text)) + text + struct.pack("<i", len(refs))
    for name, length in refs:
        head += struct.pack("<i", len(name) + 1) + name.encode() + b"\0" + struct.pack("<i", length)
    body = b""
    for r in sorted(reads, key=lambda r: (r["ref_id"] if r["ref_id"] >= 0 else 1 << 30, r["pos"])):
        cigar = b"".join(struct.pack("<I", n << 4 | CIGAR_CODES[op]) for n, op in r["cigar"])
        ref_len = sum(n for n, op in r["cigar"] if op in "MDN=X")
        seq = r["seq"]
        packed = bytearray((len(seq) + 1) // 2)
        for i, base in enumerate(seq):
            packed[i // 2] |= SEQ_CODES[base] << (4 if i % 2 == 0 else 0)
        qual = bytes(r["qual"]) if r["qual"] is not None else b"\xff" * len(seq)
        name = r["name"].encode() + b"\0"
        end = r["pos"] + max(ref_len, 1)
        rec = struct.pack("<iiBBHHHiiii", r["ref_id"], r["pos"], len(name), r["mapq"], _reg2bin(r["pos"], end), len(r["cigar"]),
                          r["flag"], len(seq), r["mate_ref"], r["mate_pos"], r["tlen"])
        rec += name + cigar + bytes(packed) + qual
        body += struct.pack("<i", len(rec)) + rec
    Path(path).write_bytes(_bgzf(head + body))
