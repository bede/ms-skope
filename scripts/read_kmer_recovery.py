#!/usr/bin/env python3
"""Per-read syncmer and 31mer recovery against read error (Fig 3c).

Counts how many k-mers of each read's source interval occur in the read. Source and identity come from
the Badread headers, not the qscores. Writes read_kmer_recovery.tsv, one row per read.
"""
import bisect, csv, gzip, os, subprocess, sys, tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # for python3 -I
import paths

K = 31
SAMPLE = "length_d10_r1"
SIM = paths.ROOT / "work" / "sim"
OUT = paths.DATA / "read_kmer_recovery.tsv"
COMP = str.maketrans("ACGT", "TGCA")


def fasta(path):
    name, buf = None, []
    for line in open(path):
        if line.startswith(">"):
            if name is not None:
                yield name, "".join(buf)
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    if name is not None:
        yield name, "".join(buf)


def kmers(s):
    return {s[i:i + K] for i in range(len(s) - K + 1)}


def syncmer_positions(fa):
    """{target: sorted start positions of Skope's k-mers}"""
    with tempfile.TemporaryDirectory() as d:
        dump = os.path.join(d, "kmers.tsv")
        subprocess.run([str(paths.SKOPE), "query", "-i", "-q", "--dump-kmers", dump, str(fa), str(fa),
                        "-o", os.devnull], check=True)
        out = {}
        with open(dump) as f:
            next(f)  # header
            for line in f:
                t, pos, _ = line.rstrip("\n").split("\t")
                out.setdefault(t, []).append(int(pos))
    return {t: sorted(p) for t, p in out.items()}


def main():
    refs = dict(fasta(paths.ROOT / "data" / "sim_targets.fa"))
    sync = syncmer_positions(paths.ROOT / "data" / "sim_targets.fa")
    reads = gzip.open(SIM / f"{SAMPLE}.fastq.gz", "rt")
    heads = gzip.open(SIM / f"{SAMPLE}.headers.gz", "rt")
    with open(f"{OUT}.tmp", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["read", "target", "strand", "start", "end", "length", "read_identity",
                    "ref_syncmers", "recovered_syncmers", "ref_kmers", "recovered_kmers"])
        n = 0
        for head in heads:
            rid, src, *kv = head.split()
            name_line, seq, _, _ = (next(reads) for _ in range(4))
            assert name_line[1:].strip() == rid, (name_line, rid)
            target, strand, span = src.rsplit(",", 2)
            start, end = map(int, span.split("-"))
            info = dict(x.split("=", 1) for x in kv)
            seq = seq.strip()
            if strand == "-strand":
                seq = seq.translate(COMP)[::-1]
            ref = kmers(refs[target][start:end])
            have = kmers(seq)
            ps = sync[target]
            rs = {refs[target][p:p + K] for p in ps[bisect.bisect_left(ps, start):bisect.bisect_right(ps, end - K)]}
            w.writerow([rid, target, strand[0], start, end, len(seq), info["read_identity"].rstrip("%"),
                        len(rs), len(rs & have), len(ref), len(ref & have)])
            n += 1
        assert next(reads, None) is None, "more reads than headers"
    Path(f"{OUT}.tmp").rename(OUT)
    print(f"wrote {OUT}: {n} reads")


if __name__ == "__main__":
    main()
