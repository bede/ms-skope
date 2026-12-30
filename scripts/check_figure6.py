"""Check Figure 6 inputs against raw counts and recomputed abundance estimates."""
import csv
import gzip
from collections import Counter, defaultdict
from fractions import Fraction
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths import DATA, ROOT
from statistics import median



def rows(name):
    with (DATA / name).open() as f:
        yield from csv.DictReader(f, delimiter="\t")

paired = {}
for row in rows("figure6-paired.tsv"):
    key = row["sample"], row["target"]
    assert key not in paired
    paired[key] = row
    for mode in ("ordinary", "discriminatory"):
        n, h = int(row[mode+"_markers"]), int(row[mode+"_hits"])
        assert 0 <= h <= n and n > 0
        assert abs(float(row[mode+"_pct"]) - 100*h/n) < 1e-12
assert len(paired) == 2376
with gzip.open(ROOT / "data/errsweep_hits.tsv.gz", "rt") as f:
    header, *records = csv.reader(f, delimiter="\t")
    checked = set()
    for s, g, n, *columns in records:
        if (s,g) not in paired:
            continue
        row = paired[s,g]
        counts = [int(n)] + list(map(int,columns))
        assert counts[-1] == 0 and counts[0] == int(row["discriminatory_markers"])
        assert counts[1] == int(row["discriminatory_hits"])
        frequencies = [x-y for x,y in zip(counts,counts[1:])]
        assert min(frequencies) >= 0
        assert sum(i*freq for i,freq in enumerate(frequencies)) == int(row["discriminatory_total_hits"])
        checked.add((s,g))
    assert checked == set(paired)
depths = defaultdict(dict)
for (s, g), r in paired.items():
    depths[s][g] = Fraction(int(r["discriminatory_total_hits"]), int(r["discriminatory_markers"]))
for s, group in depths.items():
    total = sum(group.values())
    for g, depth in group.items():
        assert abs(float(paired[s, g]["estimated_pct"]) - 100 * depth / total) < 1e-10
groups = defaultdict(list)
for (s,g), r in paired.items():
    if r["share"] == "1":
        groups[s].append(r)
assert len(groups) == 132
results = Counter()
for s, group in groups.items():
    assert len(group)==9
    for mode in ("ordinary","discriminatory"):
        def pct(r):
            return Fraction(int(r[mode+"_hits"]), int(r[mode+"_markers"]))
        minor, = [r for r in group if r["role"]=="minor"]
        absent = [pct(r) for r in group if r["role"]=="absent"]
        assert len(absent) == 7 and pct(minor) not in absent
        results[mode, minor["target"], sum(x>pct(minor) for x in absent)] += 1
for target, higher in {"S1":7,"S3":5,"S4":4,"S7":2}.items():
    assert results["ordinary",target,higher] == results["discriminatory",target,0] == 33
# Panel a: closest pair at 10%
closest = [r for r in paired.values() if r["relative"] == "S7" and r["share"] == "10"]
assert len(closest) == 33 * 9
def med(t,m):
    return round(median(float(r[m+"_pct"]) for r in closest if r["target"]==t),2)
assert med("S7","ordinary") == 99.36
assert med("S7","discriminatory") == 68.09
assert max(med(r["target"],"ordinary") for r in closest if r["role"]=="absent") == 99.24
assert max(med(r["target"],"discriminatory") for r in closest if r["role"]=="absent") == 1.80
# Panel b and Table S4: all 264 mixtures
estimates = defaultdict(list)
for r in paired.values():
    if r["role"] == "minor":
        estimates[r["target"], r["share"]].append(float(r["estimated_pct"]))
for p, expected in {"S1": (1.09, 10.30), "S3": (1.23, 10.64),
                    "S4": (1.10, 10.15), "S7": (0.92, 10.44)}.items():
    for share, m in zip(("1","10"), expected):
        values = estimates[p, share]
        assert len(values) == 33 and round(median(values),2) == m
print("Verified 2,376 paired rows, 10% containment, 1% and 10% abundance, and all 132 rankings at 1%.")
