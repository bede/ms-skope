#!/usr/bin/env python3
"""Simulate the read sets for bench_full.py into work/reads/. Interrupted Badread runs resume.

  rsv     Badread ONT reads from RefSeq viruses at 10x, as fastq.gz, fastq, fasta and cbq
  paired  dwgsim 2x150 bp pairs from RefSeq viruses at 10x, 1% error
  human   Badread ONT reads from CHM13 at 4x

Usage: simulate_bench_reads.py [rsv] [paired] [human]
"""
import csv, gzip, hashlib, json, os, shutil, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # for python3 -I
import paths

ROOT = paths.ROOT
OUT = ROOT / "work" / "reads"
SIM, BADREAD, SEQKIT, DEACON, CRABZ, ZSTD, DWGSIM = (paths.BADREAD_SIM, paths.BADREAD, paths.SEQKIT, paths.DEACON,
                                                     paths.CRABZ, paths.ZSTD, paths.DWGSIM)
REFS = {"rsv": paths.REFSEQ, "paired": paths.REFSEQ, "human": paths.CHM13}
FINAL = {"rsv": OUT / "rsviruses17900.badread.fastq.gz", "human": OUT / "chm13v2.badread.d4.fastq.zst",
         "paired": OUT / "rsviruses17900.dwgsim.r1.fastq.gz"}
PAIRED = (OUT / "rsviruses17900.dwgsim.r1.fastq.gz", OUT / "rsviruses17900.dwgsim.r2.fastq.gz")
DEPTH = {"rsv": 10, "human": 4}
SEED = 7
# -n 150 allows ambiguous bases; dwgsim fails on records such as NC_027631.1 without it
DWGSIM_ARGS = ["-C", "10", "-1", "150", "-2", "150", "-y", "0.0", "-o", "1", "-z", "1", "-F", "0.0", "-r", "0.0",
               "-e", "0.01", "-E", "0.01", "-n", "150"]
CPUS = os.cpu_count()
# (concurrent calls, threads per call); small RSV records are bound by process start-up
JOBS = {"rsv": (min(32, 2 * CPUS), 1), "human": (max(1, CPUS // 2), 2)}


def sh(cmd, **kw):
    r = subprocess.run(list(map(str, cmd)), capture_output=True, text=True, **kw)
    if r.returncode:
        sys.exit(f"FAILED: {cmd}\n{r.stderr[-3000:]}")
    return r.stdout


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while chunk := f.read(1 << 24):
            h.update(chunk)
    return h.hexdigest()


def records(path):
    op = gzip.open if str(path).endswith(".gz") else open
    name, buf = None, []
    with op(path, "rt") as f:
        for line in f:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name is not None:
        yield name, "".join(buf)


def provenance(key):
    """Stop if cached reads came from a different setup."""
    now = {"reference": REFS[key].name, "reference sha256": sha256(REFS[key]), "seed": SEED,
           "seqkit": sh([SEQKIT, "version"]).strip(), "crabz": sh([CRABZ, "--version"]).strip()}
    if key == "paired":
        now |= {"dwgsim": "dwgsim 1.1.14 (bioconda)", "dwgsim args": " ".join(DWGSIM_ARGS)}
    else:
        now |= {"badread_sim.sh sha256": sha256(SIM), "badread binary sha256": sha256(BADREAD),
                "badread": sh([BADREAD, "--version"]).strip(), "depth": DEPTH[key],
                "zstd": sh([ZSTD, "--version"]).strip()}
        if key == "rsv":
            now["deacon"] = sh([DEACON, "--version"]).strip()
    stamp = OUT / f"PROVENANCE.{key}.json"
    if stamp.exists():
        old = json.loads(stamp.read_text())
        if {k: v for k, v in old.items() if not k.startswith("note")} != now:
            sys.exit(f"work/reads {key} reads were made with a different setup:\n{old}\nnow:\n{now}\n"
                     f"move them and {stamp.name} away, then re-run")
    elif FINAL[key].exists() or (OUT / f"parts_{key}").exists():
        sys.exit(f"work/reads holds {key} reads without {stamp.name}: move them away, then re-run")
    else:
        stamp.write_text(json.dumps(now, indent=1))


def stats(files):
    lst = OUT / "list.txt"
    lst.write_text("".join(f"{p}\n" for p in files))
    out = sh([SEQKIT, "stats", "-T", "-j", min(16, CPUS), "--infile-list", lst])
    lst.unlink()
    return {r["file"]: r for r in csv.DictReader(out.splitlines(), delimiter="\t")}


def simulate(key):
    """One badread_sim.sh call per reference, concatenated in FASTA order."""
    final = FINAL[key]
    if final.exists():
        return final
    ext = ".fastq.gz" if final.name.endswith(".gz") else ".fastq.zst"
    parts = OUT / f"parts_{key}"
    parts.mkdir(exist_ok=True)
    jobs, threads = JOBS[key]

    def one(item):
        i, (name, seq) = item
        part = parts / f"{i:05d}{ext}"
        if not part.exists():
            fa = parts / f"{i:05d}.fa"
            fa.write_text(f">{name}\n{seq}\n")
            sh([SIM, fa, part, DEPTH[key], SEED], env=paths.sim_env(threads))
            fa.unlink()
        return i, name, len(seq), part

    recs = []
    with ThreadPoolExecutor(jobs) as ex:
        for n, r in enumerate(ex.map(one, enumerate(records(REFS[key]))), 1):
            recs.append(r)
            if n % (1000 if key == "rsv" else 4) == 0:
                print(f"{key}: {n} records simulated", flush=True)
    recs.sort()
    st = stats([part for *_, part in recs])
    with open(f"{final}.tmp", "wb") as o, open(OUT / f"{key}.truth.tsv", "w") as t:
        t.write("record\tlength\treads\tbases\n")
        for i, name, length, part in recs:
            with open(part, "rb") as f:
                shutil.copyfileobj(f, o, 1 << 24)
            t.write(f"{name}\t{length}\t{st[str(part)]['num_seqs']}\t{st[str(part)]['sum_len']}\n")
    os.rename(f"{final}.tmp", final)
    shutil.rmtree(parts)
    print(f"{key}: wrote {final}", flush=True)
    return final


def formats(gz):
    stem = str(gz).removesuffix(".fastq.gz")
    fq, fa, cbq = Path(stem + ".fastq"), Path(stem + ".fasta"), Path(stem + ".cbq")
    if not fq.exists():
        subprocess.run(f"gzip -dc '{gz}' > '{fq}.tmp' && mv '{fq}.tmp' '{fq}'", shell=True, check=True)
    if not fa.exists():
        sh([SEQKIT, "fq2fa", "-j", 8, fq, "-o", f"{fa}.tmp"]); os.rename(f"{fa}.tmp", fa)
    if not cbq.exists():
        sh([DEACON, "filter", "-q", "-d", "--ordered", "-t", min(16, CPUS), "-", fq, "-o", f"{cbq}.tmp.cbq"])
        os.rename(f"{cbq}.tmp.cbq", cbq)
    return [fq, fa, cbq]


def paired():
    if all(p.exists() for p in PAIRED):
        return
    tmp = OUT / "dwgsim_tmp"
    shutil.rmtree(tmp, ignore_errors=True)
    tmp.mkdir()
    prefix, ref = tmp / "rsv", tmp / "ref.fa"  # dwgsim needs uncompressed FASTA
    with gzip.open(REFS["paired"], "rb") as f, open(ref, "wb") as o:
        shutil.copyfileobj(f, o, 1 << 24)
    with open(tmp / "dwgsim.log", "w") as log:
        if subprocess.run(list(map(str, [DWGSIM, *DWGSIM_ARGS, ref, prefix])), stdout=log, stderr=log).returncode:
            sys.exit(f"dwgsim failed; see the end of {tmp / 'dwgsim.log'}")
    raw = [next(tmp.glob(f"rsv.bwa.read{i}.fastq*")) for i in (1, 2)]

    def recompress(io):  # one thread, for byte-reproducible gzip
        src, dst = io
        cat = "gzip -dc" if src.suffix == ".gz" else "cat"
        subprocess.run(f"{cat} '{src}' | '{CRABZ}' -Q -p 1 -l 6 > '{dst}.tmp' && mv '{dst}.tmp' '{dst}'",
                       shell=True, check=True)
    with ThreadPoolExecutor(2) as ex:
        list(ex.map(recompress, zip(raw, PAIRED)))
    shutil.rmtree(tmp)
    st = stats(PAIRED)
    (OUT / "paired.truth.tsv").write_text("file\treads\tbases\n" + "".join(
        f"{p.name}\t{st[str(p)]['num_seqs']}\t{st[str(p)]['sum_len']}\n" for p in PAIRED))
    print(f"paired: wrote {PAIRED[0].name}, {PAIRED[1].name} "
          f"({int(st[str(PAIRED[0])]['num_seqs']):,} pairs)", flush=True)


if __name__ == "__main__":
    sets = sys.argv[1:] or ["rsv", "paired", "human"]
    if bad := set(sets) - set(REFS):
        sys.exit(f"unknown set(s): {bad}")
    OUT.mkdir(parents=True, exist_ok=True)
    for key in sets:
        provenance(key)
        if key == "paired":
            paired()
        else:
            gz = simulate(key)
            if key == "rsv":
                formats(gz)
    with open(OUT / "reads.sha256", "w") as f:
        rsv = str(FINAL["rsv"]).removesuffix(".fastq.gz")
        for p in [FINAL["rsv"], *(Path(rsv + x) for x in (".fastq", ".fasta", ".cbq")), *PAIRED, FINAL["human"]]:
            if p.exists():
                f.write(f"{sha256(p)}  {p.relative_to(ROOT)}\n")
    print("done", flush=True)
