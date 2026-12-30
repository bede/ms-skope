# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy==2.5.5", "pandas==3.1.2", "mmh3==5.3.2"]
# ///
"""Measure sampling positions for Figure 2 and accuracy for Table S1."""
import gzip, json, csv, subprocess, sys
from pathlib import Path
import numpy as np
import pandas as pd
import paths
from common import DATA, WORK, SYLPH, read_fasta
from sampling import skope_positions, sylph_positions, mash_positions, sourmash_positions, murmur_hashes, K
from bench_full import SETTINGS

W = WORK / "sylph_settings"
PANEL, REFSEQ = paths.PANEL, paths.SIM_TARGETS
THREADS = 12


def sh(cmd):
    r = subprocess.run(list(map(str, cmd)), capture_output=True, text=True)
    if r.returncode:
        sys.exit(f"FAILED: {cmd}\n{r.stderr[-2000:]}")
    return r.stdout


def sylph_db(fasta, tag, c, sp):
    pre = W / f"{tag}.c{c}.sp{sp}"
    if not Path(f"{pre}.syldb").exists():
        sh([SYLPH, "sketch", "-i", "-g", fasta, "-c", c, "--min-spacing", sp, "-t", THREADS, "-o", pre])
    return Path(f"{pre}.syldb")


def sylph_kmers(db):
    return sum(int(l.split(":")[1]) for l in sh([SYLPH, "inspect", db]).splitlines() if "genome_kmers_num" in l)


def uncovered(pos, L):
    cov = np.zeros(L + 1, dtype=np.int32)
    for p in pos:
        cov[p] += 1; cov[min(p + K, L)] -= 1
    return float((np.cumsum(cov[:L]) == 0).mean())


def positions(panel, sk_pos):
    rows = {}
    for name, seq in panel.items():
        hs = murmur_hashes(seq)
        rows[name] = dict(length=len(seq), skope=sk_pos[name],
                          sylph=sylph_positions(seq, c=23, min_spacing=0),
                          sylph_ms=sylph_positions(seq, c=8, min_spacing=15),
                          mash=mash_positions(seq, s=len(set(sk_pos[name])), hashes=hs),
                          sourmash=sourmash_positions(seq, scaled=23, hashes=hs))
    (DATA / "positions.json.gz").write_bytes(gzip.compress(json.dumps(rows).encode(), mtime=0))


def main():
    paths.sylph_cache(W)
    d = pd.read_csv(DATA / "sim_results_matched.tsv", sep="\t")
    w = d.pivot(index=["sample", "target"], columns="tool", values="value")
    exact = w.exact
    panel = dict(read_fasta(PANEL))
    sk_pos = skope_positions(PANEL)
    positions(panel, sk_pos)
    samples = [WORK / "sim" / f"{name}.fastq.gz" for name in sorted(d["sample"].unique())]
    rows = []
    for label, c, sp in SETTINGS:
        r = dict(setting=label)
        if c is None:   # Skope
            r["reference_kmers"] = sum(len(p) for p in sk_pos.values())
            r["read_sampling"] = "1/23"
            est = w.skope
            r["uncovered_pct"] = 100 * np.mean([uncovered(sk_pos[n], len(s)) for n, s in panel.items()])
        else:
            db_panel, db_ref = sylph_db(PANEL, "panel", c, sp), sylph_db(REFSEQ, "refseq", c, sp)
            r["reference_kmers"] = sylph_kmers(db_panel)
            r["read_sampling"] = f"1/{c}"
            v = {}
            for f in samples:
                s = f.name[:-len(".fastq.gz")]
                out = W / f"{s}.c{c}.sp{sp}.tsv"
                sh([SYLPH, "query", db_ref, "-r", f, "-c", c, "-t", THREADS, "-o", out])
                for q in csv.DictReader(open(out), delimiter="\t"):
                    x, y = q["Containment_ind"].split("/")
                    v[(s, q["Contig_name"].split()[0])] = int(x) / int(y)
            est = pd.Series(v).reindex(exact.index)
            r["uncovered_pct"] = 100 * np.mean([uncovered(sylph_positions(s, c=c, min_spacing=sp), len(s))
                                                for s in panel.values()])
        ok = est.notna()
        r["reported"] = f"{int(ok.sum())}/{len(est)}"
        r["containment_mae"] = float((est[ok] - exact[ok]).abs().mean())
        rows.append(r)
    pd.DataFrame(rows).to_csv(DATA / "supp_sylph_settings.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
