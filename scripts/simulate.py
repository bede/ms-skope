#!/usr/bin/env python3
"""Simulate the accuracy samples and compare containment estimates (Figure 3, Table S1)."""
import csv, hashlib, json, os, shutil, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import paths
from common import *

THREADS = 12
C, C_MS, SP_MS = 23, 8, 15
DEPTHS = (0.1, 1, 10)
SEED = 7
SIM_JOBS, SIM_THREADS = 6, 3
SIM_ENV = paths.sim_env(SIM_THREADS)
SIM = WORK / "sim"
SIM.mkdir(parents=True, exist_ok=True)
paths.sylph_cache(SIM)


def sh(cmd, **kw):
    r = subprocess.run(list(map(str, cmd)), capture_output=True, text=True, **kw)
    if r.returncode:
        sys.exit(f"FAILED: {cmd}\n{r.stderr[-2000:]}")
    return r.stdout


def sha256(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def provenance():
    """Stop if cached reads came from a different simulator setup."""
    now = {"badread_sim.sh sha256": sha256(BADREAD_SIM), "badread binary sha256": sha256(BADREAD),
           "badread": sh([BADREAD, "--version"]).strip(), "seqkit": sh([SEQKIT214, "version"]).strip(),
           "crabz": sh([paths.CRABZ, "--version"]).strip()}
    stamp = SIM / "PROVENANCE.json"
    if stamp.exists():
        old = json.loads(stamp.read_text())
        if {k: v for k, v in old.items() if not k.startswith("note")} != now:
            sys.exit(f"work/sim was made by a different simulator setup:\n{old}\nnow:\n{now}\n"
                     "move or delete work/sim and work/matched, then re-run")
    elif any(SIM.glob("*.fastq*")):
        sys.exit("work/sim holds reads without PROVENANCE.json: move or delete it, then re-run")
    stamp.write_text(json.dumps(now, indent=1))
    return now


def simulate(sample, genomes, depths, seed):
    """One badread_sim.sh call per reference, concatenated in FASTA order."""
    fq, hdr = SIM / f"{sample}.fastq.gz", SIM / f"{sample}.headers.gz"
    if fq.exists() and hdr.exists():
        return fq
    tmp = SIM / f"{sample}.tmp"
    shutil.rmtree(tmp, ignore_errors=True)
    tmp.mkdir()

    def one(i):
        name, seq = genomes[i]
        fa, part = tmp / f"{i:03d}.fa", tmp / f"{i:03d}.fastq.gz"
        fa.write_text(f">{name}\n{seq}\n")
        sh([BADREAD_SIM, fa, part, depths[name], seed, tmp / f"{i:03d}.headers.gz"], env=SIM_ENV)
        return part

    with ThreadPoolExecutor(SIM_JOBS) as ex:
        parts = list(ex.map(one, range(len(genomes))))
    truth = []
    with open(f"{fq}.tmp", "wb") as out, open(f"{hdr}.tmp", "wb") as hout:
        for (name, seq), part in zip(genomes, parts):
            out.write(part.read_bytes())
            hout.write(part.with_name(part.name.replace(".fastq.gz", ".headers.gz")).read_bytes())
            n = b = 0
            for line in sh(["gzip", "-dc", part]).splitlines()[1::4]:
                n, b = n + 1, b + len(line)
            truth.append((name, len(seq), depths[name], seed, n, b, round(b / len(seq), 4)))
    with open(SIM / f"{sample}.truth.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["target", "length", "sim_depth", "seed", "reads", "bases", "realised_depth"])
        w.writerows(truth)
    os.rename(f"{hdr}.tmp", hdr)
    os.rename(f"{fq}.tmp", fq)
    shutil.rmtree(tmp)
    return fq


def references(fasta):
    ref = {"fa": fasta, "sourmash": SIM / f"length.s{C}.sig.zip"}
    for tool, c, sp in (("sylph", C, 0), ("sylph_ms", C_MS, SP_MS)):
        pre = SIM / f"length.c{c}.sp{sp}"
        ref[tool] = Path(f"{pre}.syldb")
        if not ref[tool].exists():
            sh([SYLPH, "sketch", "-i", "-g", fasta, "-c", c, "--min-spacing", sp, "-t", THREADS, "-o", pre])
    if not ref["sourmash"].exists():
        sh([SOURMASH, "sketch", "dna", "--singleton", "-p", f"k=31,scaled={C}", fasta, "-o", ref["sourmash"]])
    return ref


def run_tools(sample, fq, ref, lengths):
    rows, pre = [], SIM / sample
    for tool, extra in (("skope", []), ("exact", ["--all-kmers"])):
        out = f"{pre}.{tool}.tsv"
        sh([SKOPE, "query", "-i", "-q", "-t", THREADS, "--no-total", *extra, ref["fa"], fq, "-o", out])
        with open(out) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                # containment1 is rounded to three decimal places
                rows.append((r["target"], tool, int(r["containment1_hits"]) / int(r["target_kmers"]), 1))
    for tool, c in (("sylph", C), ("sylph_ms", C_MS)):
        out = f"{pre}.{tool}.tsv"
        sh([SYLPH, "query", ref[tool], "-r", fq, "-c", c, "-t", THREADS, "-o", out])
        seen = {}
        for r in csv.DictReader(open(out), delimiter="\t"):
            a, b = r["Containment_ind"].split("/")
            seen[r["Contig_name"].split()[0]] = int(a) / int(b)
        rows += [(n, tool, seen.get(n, 0.0), int(n in seen)) for n in lengths]
    rs = f"{pre}.reads.sig.zip"
    sh([SOURMASH, "scripts", "singlesketch", fq, "-p", f"k=31,scaled={C}", "-n", "reads", "-o", rs])
    out = f"{pre}.sourmash.csv"
    sh([SOURMASH, "scripts", "manysearch", ref["sourmash"], rs, "-o", out,
        "-k", "31", "-s", C, "-t", "0", "-c", THREADS, "-A", "-N"])
    seen = {r["query_name"].split()[0]: float(r["containment"]) for r in csv.DictReader(open(out))}
    os.remove(rs)
    rows += [(n, "sourmash", seen.get(n, 0.0), int(n in seen)) for n in lengths]

    # Mapping breadth
    bam = f"{pre}.bam"
    with subprocess.Popen([MINIMAP2, "-ax", "map-ont", "--secondary=no", "-t", str(THREADS),
                           ref["fa"], fq], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL) as mapper:
        subprocess.run([SAMTOOLS, "sort", "-@", "4", "-o", bam, "-"], stdin=mapper.stdout, check=True,
                       stderr=subprocess.DEVNULL)
        if mapper.wait():
            sys.exit(f"Mapping failed for {sample}")
    counts = dict.fromkeys(lengths, 0)
    with subprocess.Popen([SAMTOOLS, "depth", "-J", bam], stdout=subprocess.PIPE, text=True) as depth:
        for line in depth.stdout:
            n, _, d = line.split("\t")
            counts[n] += int(d) >= 1
        if depth.wait():
            sys.exit(f"Depth failed for {sample}")
    os.remove(bam)
    rows += [(n, "mapping", counts[n] / length, 1) for n, length in lengths.items()]
    return rows


def main():
    print("simulator:", provenance(), flush=True)
    genomes = list(read_fasta(paths.SIM_TARGETS))
    lengths = {n: len(s) for n, s in genomes}
    ref = references(paths.SIM_TARGETS)
    with (DATA / "sim_results_matched.tsv").open("w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow("sample depth rep target length tool value reported".split())
        for i, depth in enumerate(DEPTHS):
            for rep in (1, 2, 3):
                sample = f"length_d{depth:g}_r{rep}"
                fq = simulate(sample, genomes, dict.fromkeys(lengths, depth), SEED + 10 * i + rep - 1)
                for target, tool, value, reported in run_tools(sample, fq, ref, lengths):
                    w.writerow((sample, depth, rep, target, lengths[target], tool, value, reported))
                print("done", sample, flush=True)


if __name__ == "__main__":
    main()
