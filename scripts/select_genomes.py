#!/usr/bin/env python
"""Pick ~100 non-redundant RefSeq virus records spread evenly over log length (2 kb - 300 kb)."""
import random, re, subprocess
import numpy as np
from common import *

random.seed(1)
BINS = np.logspace(np.log10(2000), np.log10(300000), 9)
PER_BIN, CAND = 13, 40

recs = [(n, s) for n, s in read_fasta(BENCH / "rsviruses17900.fa.gz")
        if 2000 <= len(s) < 300000 and re.fullmatch("[ACGT]+", s)]
print(len(recs), "ACGT-only records in range")
cands = []
for lo, hi in zip(BINS, BINS[1:]):
    b = [r for r in recs if lo <= len(r[1]) < hi]
    cands += random.sample(b, min(CAND, len(b)))

# Greedily keep records with Mash distance > 0.1 to all kept so far
cf = WORK / "cands.fa"
cf.write_text("".join(f">{n}\n{s}\n" for n, s in cands))
subprocess.run([MASH, "sketch", "-i", "-k", "21", "-s", "2000", "-o", str(WORK / "cands"), str(cf)],
               check=True, capture_output=True)
close = {}
out = subprocess.run([MASH, "dist", "-d", "0.1", str(WORK / "cands.msh"), str(WORK / "cands.msh")],
                     check=True, capture_output=True, text=True).stdout
for line in out.splitlines():
    a, b = line.split("\t")[:2]
    if a != b:
        close.setdefault(a, set()).add(b)
kept, names = [], set()
per_bin = {}
for n, s in cands:
    b = int(np.searchsorted(BINS, len(s), side="right")) - 1
    if per_bin.get(b, 0) >= PER_BIN or close.get(n, set()) & names:
        continue
    kept.append((n, s)); names.add(n); per_bin[b] = per_bin.get(b, 0) + 1
(DATA / "sim_targets.fa").write_text("".join(f">{n}\n{s}\n" for n, s in kept))
print(len(kept), "targets;", sum(len(s) for _, s in kept), "bp; per bin:", per_bin)
