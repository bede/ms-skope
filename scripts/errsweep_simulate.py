#!/usr/bin/env python3
"""Simulate the read-error sweep for Fig 6: mean qscore 30 to 13 (about 0.2-6% read error).

264 samples at 20x: E. coli F plus S1/S3/S4/S7 at 10% or 1%, 11 error levels, 3 seeds.
Writes work/errsweep/reads/<sample>.fastq.gz, errsweep_samples.tsv and errsweep_truth.tsv.
"""
import gzip, re, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # for python3 -I
import paths  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
W = ROOT / "work" / "errsweep"
GEN, PARTS, READS = W / "genomes", W / "parts", W / "reads"
for d in (GEN, PARTS, READS):
    d.mkdir(parents=True, exist_ok=True)
SIM = ROOT / "scripts" / "badread_sim.sh"
QMEANS = [30, 25, 22, 20, 19, 18, 17, 16, 15, 14, 13]
JOBS, THREADS = 9, 2
ENV = paths.sim_env(THREADS)

rec, name = {}, None
for line in open(ROOT / "data" / "strain_panel.fa"):
    if line.startswith(">"):
        name = line[1:].split()[0]; rec[name] = []
    else:
        rec[name].append(line)
for n, lines in rec.items():
    p = GEN / f"{n}.fa"
    if not p.exists():
        p.write_text(f">{n}\n" + "".join(lines))

# (sample, level, qmean, share, relative, rep, [(genome, depth, seed)])
samples = []
for lv, q in enumerate(QMEANS):
    for rel in ("S1", "S3", "S4", "S7"):
        for share in (10, 1):
            for r in (1, 2, 3):
                s = f"B_q{q}_{rel}-{share}pct_r{r}"
                seed = 200000 * r + 1000 * lv + 10 * int(rel[1]) + share % 7
                samples.append((s, lv, q, share, rel, r,
                                [("F", 20 * (1 - share / 100), seed), (rel, 20 * share / 100, seed + 5)]))

part = lambda s, g: PARTS / f"{s}__{g}.fastq.gz"
hdr = lambda s, g: PARTS / f"{s}__{g}.headers.gz"
jobs = [(s, g, d, seed, q) for s, lv, q, share, rel, r, parts in samples for g, d, seed in parts]


def run(job):
    s, g, d, seed, q = job
    if not (hdr(s, g).exists() and (part(s, g).exists() or (READS / f"{s}.fastq.gz").exists())):
        subprocess.run([str(SIM), str(GEN / f"{g}.fa"), str(part(s, g)), f"{d:.4f}", str(seed), str(hdr(s, g))],
                       check=True, env=ENV | {"IDENTITY": f"{q},2.5"})


with ThreadPoolExecutor(JOBS) as ex:
    for n, _ in enumerate(ex.map(run, jobs), 1):
        if n % 50 == 0:
            print(f"{n}/{len(jobs)} simulations", file=sys.stderr, flush=True)

LEN, IDN = re.compile(r" length=(\d+)"), re.compile(r"read_identity=([\d.]+)%")


def tally(p):  # reads, bases, erroneous bases
    n = b = e = 0
    with gzip.open(p, "rt") as f:
        for line in f:
            L = int(LEN.search(line).group(1))
            n += 1; b += L; e += L * (100 - float(IDN.search(line).group(1))) / 100
    return n, b, e


with open(paths.DATA / "errsweep_samples.tsv", "w") as m, open(paths.DATA / "errsweep_truth.tsv", "w") as t:
    m.write("sample\tlevel\tqmean\tshare\trelative\trep\trealised_err\n")
    t.write("sample\tgenome\treads\tbases\n")
    for s, lv, q, share, rel, r, parts in samples:
        tl = {g: tally(hdr(s, g)) for g, _, _ in parts}
        m.write(f"{s}\t{lv}\t{q}\t{share}\t{rel}\t{r}\t"
                f"{sum(x[2] for x in tl.values()) / sum(x[1] for x in tl.values()):.6f}\n")
        for g, (n, b, _) in tl.items():
            t.write(f"{s}\t{g}\t{n}\t{b}\n")
        out = READS / f"{s}.fastq.gz"
        if not out.exists():
            with open(f"{out}.tmp", "wb") as o:
                for g, _, _ in parts:
                    o.write(part(s, g).read_bytes())
            Path(f"{out}.tmp").rename(out)
        for g, _, _ in parts:
            part(s, g).unlink(missing_ok=True)
print("done", file=sys.stderr)
