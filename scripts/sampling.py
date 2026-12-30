"""Reconstruct matched sampling positions for Figure 2 from the reference panel."""
import subprocess, tempfile, os
import mmh3
from common import SKOPE

K = 31
M64 = (1 << 64) - 1
COMP = str.maketrans("ACGT", "TGCA")
ENC = {"A": 0, "C": 1, "G": 2, "T": 3}


def skope_positions(fasta, **_):
    """{target: sorted positions} of open syncmers, k=31 s=9."""
    with tempfile.TemporaryDirectory(dir=os.environ.get("TMPDIR")) as d:
        dump = os.path.join(d, "kmers.tsv")
        subprocess.run([SKOPE, "query", "-i", "-q", "--dump-kmers", dump, str(fasta), str(fasta),
                        "-o", os.devnull], check=True)
        out = {}
        with open(dump) as f:
            next(f)
            for line in f:
                t, pos, _ = line.rstrip("\n").split("\t")
                out.setdefault(t, []).append(int(pos))
    return {t: sorted(p) for t, p in out.items()}


def mm_hash64(key):
    key = ~(key + (key << 21)) & M64   # Rust: !key.wrapping_add(key << 21) negates the sum
    key ^= key >> 24
    key = (key + (key << 3) + (key << 8)) & M64
    key ^= key >> 14
    key = (key + (key << 2) + (key << 4)) & M64
    key ^= key >> 28
    key = (key + (key << 31)) & M64
    return key


def sylph_positions(seq, c=200, min_spacing=30):
    """FracMinHash without k-mers duplicated in the genome or within min_spacing of the last kept
    (sylph/src/sketch.rs)."""
    thr = M64 // c
    mask = (1 << (2 * K)) - 1
    shift = 2 * (K - 1)
    f = r = 0
    hits, valid = [], 0
    for i, ch in enumerate(seq):
        v = ENC.get(ch)
        if v is None:           # sylph encodes non-ACGT as A
            v = 0
        f = ((f << 2) | v) & mask
        r = (r >> 2) | ((3 - v) << shift)
        valid += 1
        if valid >= K:
            h = mm_hash64(min(f, r))
            if h < thr:
                hits.append((i, h))
    seen, dup = set(), set()
    for _, h in hits:
        (dup if h in seen else seen).add(h)
    kept, last = [], 0
    for pos, h in hits:
        if h in dup:
            continue
        if last == 0 or pos - last > min_spacing:
            kept.append(pos - K + 1)
            last = pos
    return kept


def murmur_hashes(seq):
    """(position, hash) of every canonical 31mer, hashed as in Mash and sourmash."""
    rc = seq.translate(COMP)[::-1]
    n = len(seq)
    out = []
    for i in range(n - K + 1):
        a = seq[i:i + K]
        b = rc[n - i - K:n - i]
        out.append((i, mmh3.hash64(min(a, b), seed=42, signed=False)[0]))
    return out


def mash_positions(seq, s=1000, hashes=None):
    """Bottom sketch: the s smallest distinct hashes."""
    hashes = hashes or murmur_hashes(seq)
    first = {}
    for pos, h in hashes:
        first.setdefault(h, pos)
    return sorted(first[h] for h in sorted(first)[:s])


def sourmash_positions(seq, scaled=1000, hashes=None):
    """FracMinHash: hashes below 2^64 / scaled."""
    hashes = hashes or murmur_hashes(seq)
    thr = (1 << 64) // scaled
    first = {}
    for pos, h in hashes:
        if h < thr:
            first.setdefault(h, pos)
    return sorted(first.values())
