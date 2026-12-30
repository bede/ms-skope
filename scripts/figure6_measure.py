"""Measure containment and abundance on the 264 paired mixtures."""
import csv
import hashlib
import io
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths import DATA, ROOT, SKOPE as binary, STRAINS as panel

reads = ROOT / "work/errsweep/reads"
version = subprocess.check_output([binary, "--version"], text=True).strip()
assert version == "skope 0.6.0"
print(version, "SHA256", hashlib.sha256(binary.read_bytes()).hexdigest(), flush=True)
assert hashlib.sha256(panel.read_bytes()).hexdigest() == "52f958f80fc5fcbc27ee09801b68c429f3d24153916e0ad329e8484b49974573"

def table(path):
    with path.open() as f:
        yield from csv.DictReader(f, delimiter="\t")

meta = {r["sample"]: r for r in table(DATA / "errsweep_samples.tsv") if r["share"] in ("1", "10")}
refs = {r["role"]: r["accession"] for r in table(ROOT / "data/strain_panel.tsv") if r["role"] != "H"}
truth = {s: [0, 0] for s in meta}
for r in table(DATA / "errsweep_truth.tsv"):
    if r["sample"] in meta:
        truth[r["sample"]][0] += int(r["reads"])
        truth[r["sample"]][1] += int(r["bases"])
assert len(meta) == 264 and len(refs) == 9
keys = {(s, t) for s in meta for t in refs}
names = sorted(meta)
modes = ("ordinary", "discriminatory")
measured = {}
columns = [f"containment{t}_hits" for t in range(1, 513)]
for mode in modes:
    filtered = mode == "discriminatory"
    values = {}
    for start in range(0, len(names), 44):
        batch = names[start:start+44]
        cmd = [binary, "query", "-i", "-q", "--no-total", "-k", "31", "-s", "9",
               "-a", ",".join(map(str, range(2, 513)))]
        if filtered:
            cmd.append("-d")
        cmd += ["-n", ",".join(batch), panel, *[reads / (s + ".fastq.gz") for s in batch]]
        result = subprocess.check_output(cmd, text=True)
        for r in csv.DictReader(io.StringIO(result), delimiter="\t"):
            s, t = r["sample"], r["target"]
            assert s in batch and (s, t) not in values
            assert [int(r["sample_seqs"]), int(r["sample_bases"])] == truth[s], s
            n = int(r["target_kmers"])
            hits = tuple(int(r[col]) for col in columns)
            assert n >= hits[0] and n > 0 and all(a >= b for a,b in zip(hits,hits[1:]))
            if filtered:
                assert hits[-1] == 0, "Increase coverage threshold for zero-inclusive mean"
            values[s, t] = n, hits
        print(mode, len(values), "sample–genome pairs", flush=True)
    assert set(values) == keys
    measured[mode] = values

denom = {s: sum(sum(measured["discriminatory"][s,t][1]) / measured["discriminatory"][s,t][0]
                for t in refs) for s in meta}
est = {(s,t): sum(hits)/n/denom[s] for (s,t),(n,hits) in measured["discriminatory"].items()}
with (DATA / "figure6-paired.tsv").open("w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["sample","qmean","rep","relative","share","target","accession","role"] +
               [mode+"_"+col for mode in modes for col in ["markers","hits","pct"]] +
               ["discriminatory_total_hits","estimated_pct"])
    for s,t in sorted(keys):
        r = meta[s]
        role = "dominant" if t == "F" else "minor" if t == r["relative"] else "absent"
        row = [s,r["qmean"],r["rep"],r["relative"],r["share"],t,refs[t],role]
        for mode in modes:
            n, hits = measured[mode][s,t]
            row.extend([n,hits[0],100*hits[0]/n])
        w.writerow(row + [sum(measured["discriminatory"][s,t][1]),100*est[s,t]])
print("Measured", len(keys), "pairs")

