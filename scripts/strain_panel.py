#!/usr/bin/env python3
"""Pick E. coli strains from argos988 spanning a range of ANI to F, then confirm ANIs with dnadiff."""
import math, re, subprocess, sys
from itertools import combinations
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
WORK = ROOT / "work" / "strains"
DATA = ROOT / "data"
WORK.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(Path(__file__).resolve().parent))  # for python3 -I
import paths  # noqa: E402
ARGOS = paths.HDB / "argos988.fa"
BIN = paths.CONDA_BIN
TARGETS = [97.5, 98.5, 99.2, 99.7, 99.85, 99.95, 99.98, 99.995]  # ANI to F (%)
HOLDOUT = 99.9


def sh(cmd, **kw):
    return subprocess.run(cmd, check=True, capture_output=True, text=True, **kw).stdout


def read_fasta(path, keep):
    seqs, name, buf = {}, None, []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if name in keep:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
                desc[name] = line[1:].strip()
            elif name in keep:
                buf.append(line.strip())
    if name in keep:
        seqs[name] = "".join(buf)
    return seqs


desc = {}
ids = [l[1:].split()[0] for l in open(ARGOS) if l.startswith(">") and "Escherichia coli" in l
       and re.search(r"chromosome|complete genome", l, re.I) and "plasmid" not in l.lower()]
genomes = read_fasta(ARGOS, set(ids))
eco = WORK / "ecoli.fa"
with open(eco, "w") as f:
    for i in ids:
        f.write(f">{i}\n{genomes[i]}\n")

# Large sketch for resolution above 99.9%
sh([BIN / "mash", "sketch", "-i", "-k", "21", "-s", "100000", "-p", "8", "-o", WORK / "ecoli", eco])
ani = {}
for line in sh([BIN / "mash", "dist", "-p", "8", WORK / "ecoli.msh", WORK / "ecoli.msh"]).splitlines():
    a, b, d = line.split("\t")[:3]
    if a != b:
        ani[a, b] = 100 * (1 - float(d))


def lg(x):
    return math.log10(max(100 - x, 1e-4))


MAXPAIR = 99.99  # excludes clonal duplicates
best = []
for F in ids:
    cost, chosen = 0.0, []
    for t in TARGETS:  # greedy nearest on a log(100 - ANI) scale
        cands = [(abs(lg(ani[F, s]) - lg(t)), s) for s in ids if s != F and s not in chosen
                 and all(ani[s, x] < MAXPAIR for x in [F] + chosen)]
        if not cands:
            break
        c, s = min(cands)
        chosen.append(s); cost += c
    else:
        hc = [(abs(lg(ani[F, s]) - lg(HOLDOUT)), s) for s in ids if s != F and s not in chosen
              and all(ani[s, x] < MAXPAIR for x in [F] + chosen)]
        if hc:
            hcost, H = min(hc)
            best.append((cost + hcost, F, chosen, H))
best.sort()
for c, F, ch, H in best[:5]:
    print(f"{c:.2f} {F}", " ".join(f"{ani[F, s]:.3f}" for s in ch), f"H {ani[F, H]:.3f}", file=sys.stderr)
best = best[0]
_, F, sibs, H = best
print("F", F, desc[F], file=sys.stderr)

def fa(n, p):
    p.write_text(f">{n}\n{genomes[n]}\n")
    return p


fpath = fa(F, WORK / f"{F}.fa")
rows = []
for role, g in [("F", F)] + [(f"S{i+1}", s) for i, s in enumerate(sibs)] + [("H", H)]:
    if g == F:
        rows.append((role, g, 100.0, 100.0, 100.0, 100.0)); continue
    pre = WORK / f"dnadiff_{g}"
    sh([BIN / "dnadiff", "-p", pre, fpath, fa(g, WORK / f"{g}.fa")], cwd=WORK)
    rep = (pre.parent / (pre.name + ".report")).read_text()
    one = float(re.search(r"1-to-1.*?AvgIdentity\s+(\S+)", rep, re.S).group(1))
    aln = re.search(r"AlignedBases\s+\d+\((\S+)%\)\s+\d+\((\S+)%\)", rep)
    rows.append((role, g, round(ani[F, g], 4), one, float(aln.group(1)), float(aln.group(2))))
    print(role, g, f"mash {ani[F, g]:.3f}  dnadiff {one}", file=sys.stderr)

with open(DATA / "strain_panel.tsv", "w") as f:
    f.write("role\taccession\tmash_ani\tdnadiff_ani\taligned_pct_F\taligned_pct_self\tlength\tdescription\n")
    for r in rows:
        f.write("\t".join(map(str, r)) + f"\t{len(genomes[r[1]])}\t{desc[r[1]]}\n")
with open(DATA / "strain_panel.fa", "w") as f:
    for r in rows:
        if r[0] != "H":
            f.write(f">{r[0]}\n{genomes[r[1]]}\n")
(WORK / "holdout.fa").write_text(f">H\n{genomes[H]}\n")
names = {r[1]: r[0] for r in rows}
with open(DATA / "strain_panel_pairwise.tsv", "w") as f:
    f.write("a\tb\tmash_ani\n")
    for a, b in combinations(names, 2):
        f.write(f"{names[a]}\t{names[b]}\t{ani[a, b]:.4f}\n")
