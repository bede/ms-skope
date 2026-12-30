#!/usr/bin/env python3
"""Timing benchmarks (Figs 4-5, Tables S1-S2). Three trials per condition on warmed inputs."""
import argparse, csv, gzip, hashlib, json, os, platform, re, shutil, subprocess, sys, tempfile
import time, zipfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # for python3 -I
import paths

ROOT, CONDA = paths.ROOT, paths.CONDA_BIN
SKOPE_COMMIT, SKOPE = paths.SKOPE_COMMIT, str(paths.SKOPE)
SYLPH, SOURMASH, ZSTD, SEQKIT = str(CONDA / "sylph"), str(CONDA / "sourmash"), str(paths.ZSTD), str(paths.SEQKIT)
GNU_TIME = os.environ.get("GNU_TIME", str(CONDA / "time"))
# Seconds idle before each timed command; back-to-back runs slowed by up to 30% on the Ryzen
PAUSE = float(os.environ.get("BENCH_PAUSE", "3"))
BADREAD_SIM, BADREAD, BADREAD_COMMIT = paths.BADREAD_SIM, paths.BADREAD, paths.BADREAD_COMMIT
DEACON, CRABZ = str(paths.DEACON), str(paths.CRABZ)
SIM_SEED, SAMPLE_SEED = 7, 11

PANEL, REFSEQ, CHM13 = paths.PANEL, paths.REFSEQ, paths.CHM13
READS = ROOT / "work" / "reads"
RSV = {"fasta": READS / "rsviruses17900.badread.fasta", "fastq": READS / "rsviruses17900.badread.fastq",
       "fastq.gz": READS / "rsviruses17900.badread.fastq.gz", "fastq.zst": None,  # made by zst_reads()
       "cbq": READS / "rsviruses17900.badread.cbq",
       "paired fastq.gz": (READS / "rsviruses17900.dwgsim.r1.fastq.gz", READS / "rsviruses17900.dwgsim.r2.fastq.gz")}
HUMAN = READS / "chm13v2.badread.d4.fastq.zst"
REFSEQ_SKOPE_KMERS = 15_770_812      # kept at default density (f=1)
REFSEQ_SYLPH_KMERS = 300_318_688     # keeps about this / c with --min-spacing 0
REFSEQ_SOURMASH_KMERS = 363_355_500  # keeps about this / scaled

# sylph-min-spacing: matches Skope's reference k-mer count (about 1 in 23); reads are sampled at 1 in 8
C_MS, SP_MS = 8, 15
MEMORY_GBP = [1, 5, 10]
SWEEP_EXPONENTS = [3, 4, 5, 6, 7]
C = 23
TRIALS = (1, 2, 3)
# (label, c, min_spacing); None = Skope
SETTINGS = [("skope (default)", None, None), ("sylph -c 23, no spacing (main figures)", 23, 0),
            ("sylph -c 18 --min-spacing 5", 18, 5), ("sylph -c 13 --min-spacing 10", 13, 10),
            ("sylph-min-spacing: sylph -c 8 --min-spacing 15", 8, 15),
            ("sylph default (-c 200 --min-spacing 30)", 200, 30)]


def run(cmd, **kw):
    return subprocess.run(list(map(str, cmd)), check=True, capture_output=True, text=True, **kw)


def core_cpus():
    """Linux: one allowed logical CPU per physical core."""
    first = set()
    for f in Path("/sys/devices/system/cpu").glob("cpu[0-9]*/topology/thread_siblings_list"):
        first.add(int(re.split(r"[,-]", f.read_text().strip())[0]))
    return sorted(first & os.sched_getaffinity(0)) or sorted(os.sched_getaffinity(0))


def physical_cores():
    if sys.platform == "darwin":
        return int(run(["sysctl", "-n", "hw.physicalcpu"]).stdout)
    return len(core_cpus())


def memory_bytes():
    if sys.platform == "darwin":
        return int(run(["sysctl", "-n", "hw.memsize"]).stdout)
    for line in open("/proc/meminfo"):
        if line.startswith("MemTotal:"):
            return int(line.split()[1]) * 1024


def cpu_model():
    if sys.platform == "darwin":
        return run(["sysctl", "-n", "machdep.cpu.brand_string"]).stdout.strip()
    for line in open("/proc/cpuinfo"):
        if line.startswith("model name"):
            return line.split(":", 1)[1].strip()
    return platform.processor()


def trials(conditions):
    """Rotate which condition goes first."""
    items = list(conditions)
    for rep in TRIALS:
        i = (rep - 1) % len(items)
        for item in items[i:] + items[:i]:
            yield rep, item


def timed(cmd):
    """Wall and CPU seconds, peak RSS in decimal MB."""
    time.sleep(PAUSE)
    # On Linux, ru_maxrss would include the Python parent's RSS
    with tempfile.TemporaryFile() as rss:
        if sys.platform.startswith("linux"):
            cmd = [GNU_TIME, "-f", "%M", *cmd]
        start = time.perf_counter()
        proc = subprocess.Popen(list(map(str, cmd)), stdout=subprocess.DEVNULL, stderr=rss)
        _, status, usage = os.wait4(proc.pid, 0)
        wall = time.perf_counter() - start
        proc.returncode = os.waitstatus_to_exitcode(status)
        rss.seek(0)
        log = rss.read().decode(errors="replace")
        if proc.returncode:
            raise SystemExit(f"Failed ({proc.returncode}): {cmd}\n{log}")
        peak = int(log.splitlines()[-1]) * 1024 if sys.platform.startswith("linux") else usage.ru_maxrss
        return wall, usage.ru_utime + usage.ru_stime, peak / 1e6


class Table:
    def __init__(self, path, header):
        self.path = path
        self.add(*header)

    def add(self, *row):
        with self.path.open("a", newline="") as f:
            csv.writer(f, delimiter="\t", lineterminator="\n").writerow(row)
        print(row, flush=True)


def fastq_bases(path):
    n, op = 0, gzip.open if str(path).endswith(".gz") else open
    with op(path, "rb") as f:
        for i, line in enumerate(f):
            if i % 4 == 1:
                n += len(line.rstrip(b"\r\n"))
    return n


def fasta_records(path):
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


def head_fastq(src, bases, out):
    """Write the first reads totalling at least `bases` bases; return the bases written."""
    n = 0
    with open(src, "rb") as f, open(out, "wb") as o:
        while n < bases:
            rec = [f.readline() for _ in range(4)]
            if not rec[0]:
                break
            o.writelines(rec); n += len(rec[1].rstrip(b"\r\n"))
    return n


def human_bases():
    return sum(int(r["bases"]) for r in csv.DictReader(open(READS / "human.truth.tsv"), delimiter="\t"))


def sample_human(bases, out):
    """Sample about `bases` bases of reads from HUMAN; return the bases written."""
    p = min(1.0, bases / human_bases())
    tmp = f"{out}.tmp"
    with subprocess.Popen([ZSTD, "-dcq", HUMAN], stdout=subprocess.PIPE) as source:
        subprocess.run([SEQKIT, "sample", "-p", f"{p:.9f}", "-s", str(SAMPLE_SEED), "-o", tmp],
                       stdin=source.stdout, check=True)
        if source.wait():
            sys.exit(f"Failed to decompress {HUMAN}")
    os.rename(tmp, out)
    return fastq_bases(out)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while chunk := f.read(1 << 24):
            h.update(chunk)
    return h.hexdigest()


def files(p):
    return p if isinstance(p, tuple) else (p,)


def reads_arg(p):
    """Skope sample argument: one file, or R1,R2 for a pair."""
    return ",".join(map(str, files(p)))


def warm(paths_):
    for p in paths_:
        with open(p, "rb") as f:
            while f.read(1 << 24):
                pass


def environment(ctx, checksums):
    def ver(cmd):
        try:
            r = subprocess.run(list(map(str, cmd)), capture_output=True, text=True)
            return (r.stdout or r.stderr).strip().splitlines()[0]
        except Exception as e:
            return f"unavailable: {e}"
    env = {
        "started": time.strftime("%Y-%m-%dT%H:%M:%S%z"), "smoke": ctx.smoke, "host": platform.node(),
        "platform": platform.platform(), "machine": platform.machine(), "cpu": cpu_model(),
        "logical_cpus": os.cpu_count(), "physical_cores": ctx.cores, "memory_bytes": ctx.mem,
        "affinity": sorted(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else None,
        "power": ver(["pmset", "-g", "batt"]) if sys.platform == "darwin" else None,
        "reads_in_ram": "page cache",
        "skope": ver([SKOPE, "--version"]), "skope_commit": SKOPE_COMMIT, "skope_binary_sha256": sha256(Path(SKOPE)),
        "rust_toolchain": paths.RUST_TOOLCHAIN, "pause_s": PAUSE,
        "sylph": ver([SYLPH, "--version"]), "sourmash": ver([SOURMASH, "--version"]), "zstd": ver([ZSTD, "--version"]),
        "branchwater": ver([CONDA / "python", "-c",
                            "import importlib.metadata as m; print(m.version('sourmash_plugin_branchwater'))"]),
        "badread": ver([BADREAD, "--version"]), "badread_commit": BADREAD_COMMIT,
        "badread_binary_sha256": sha256(BADREAD) if Path(BADREAD).exists() else None,
        "badread_sim_sh_sha256": sha256(BADREAD_SIM), "seqkit": ver([SEQKIT, "version"]), "sim_seed": SIM_SEED,
        "sample_seed": SAMPLE_SEED, "deacon": ver([DEACON, "--version"]), "crabz": ver([CRABZ, "--version"]),
        "bench_reads_provenance": {p.name: json.loads(p.read_text()) for p in sorted(READS.glob("PROVENANCE.*.json"))},
        "reps": {tool: len(TRIALS) for tool in ("skope", "sylph", "sylph_ms", "sourmash")},
        "constants": dict(threads=ctx.threads, top_threads=ctx.top, sourmash_threads=ctx.sourmash_threads,
                          c=C, memory_gbp=ctx.memory_gbp, sweep_exponents=ctx.exponents),
    }
    if "battery power" in (env["power"] or "").lower():
        print("WARNING: running on battery power", flush=True)
    inputs = [f for v in RSV.values() if v for f in files(v)] + [PANEL, REFSEQ, CHM13, HUMAN]
    env["inputs"] = {str(p.relative_to(ROOT)) if p.is_relative_to(ROOT) else str(p):
                     {"bytes": p.stat().st_size, "sha256": sha256(p) if checksums else None}
                     for p in inputs if p.exists()}
    env["argv"] = sys.argv[1:]
    (ctx.out / "env.json").write_text(json.dumps(env, indent=2))


def save_meta(ctx):
    (ctx.out / "meta.json").write_text(json.dumps(ctx.meta, indent=2))


def smoke_rsv(ctx):
    """First 50 Mbp of RSV FASTQ."""
    p = ctx.work / "rsv_smoke.fastq"
    if not p.exists():
        head_fastq(RSV["fastq"], 50e6, p)
    return p


def sim(ctx):
    """On-target (panel) and off-target (human) reads, each totalling about the bases of RSV FASTQ."""
    rsv = fastq_bases(smoke_rsv(ctx) if ctx.smoke else RSV["fastq"])
    recs = list(fasta_records(PANEL))
    depth = round(rsv / sum(len(s) for _, s in recs), 3)

    def one(i):
        name, seq = recs[i]
        d = ctx.work / "badread"
        d.mkdir(parents=True, exist_ok=True)
        (d / f"g{i:02d}.fa").write_text(f">{name}\n{seq}\n")
        run([BADREAD_SIM, d / f"g{i:02d}.fa", d / f"g{i:02d}.fastq.gz", depth, SIM_SEED], env=paths.sim_env(2))
        return d / f"g{i:02d}.fastq.gz"

    with ThreadPoolExecutor(min(len(recs), os.cpu_count())) as ex:
        fqs = list(ex.map(one, range(len(recs))))
    with open(ctx.on, "wb") as o:
        for fq in fqs:
            with gzip.open(fq, "rb") as f:
                shutil.copyfileobj(f, o, 1 << 24)
    shutil.rmtree(ctx.work / "badread")
    on = fastq_bases(ctx.on)
    off = sample_human(on, ctx.off)
    ctx.meta["sim"] = dict(depth=depth, rsv_fastq_bases=rsv, on_target_bases=on, off_target_bases=off,
                           on_target_sha256=sha256(ctx.on), off_target_sha256=sha256(ctx.off))
    save_meta(ctx)
    print(f"on-target {on:,} bases ({depth}x); off-target {off:,} bases", flush=True)


def read_sets(ctx):
    assert ctx.on.exists() and ctx.off.exists() and "sim" in ctx.meta, "run sim first"
    m = ctx.meta["sim"]
    return {"on": (ctx.on, m["on_target_bases"]), "off": (ctx.off, m["off_target_bases"])}


def panel_indexes(ctx):
    w = ctx.work
    sk, syl, sms = w / "panel.sk", w / f"panel.c{C}.syldb", w / f"panel.s{C}.sig.zip"
    if not sk.exists():
        run([SKOPE, "index", "build-query", "-q", "-i", "-t", ctx.top, PANEL, "-o", sk])
    if not syl.exists():
        run([SYLPH, "sketch", "-i", "-g", PANEL, "-c", C, "--min-spacing", 0, "-t", ctx.top, "-o", w / f"panel.c{C}"])
    if not sms.exists():
        run([SOURMASH, "sketch", "dna", "--singleton", "-p", f"k=31,scaled={C}", PANEL, "-o", sms])
    return sk, syl, sms


def sylph_db(ctx, c, sp):
    db = ctx.work / f"panel.c{c}.sp{sp}.syldb"
    if not db.exists():
        run([SYLPH, "sketch", "-i", "-g", PANEL, "-c", c, "--min-spacing", sp, "-t", ctx.top,
             "-o", ctx.work / f"panel.c{c}.sp{sp}"])
    return db


def sourmash(ctx, reads, against, threads, scaled):
    """Sketch the reads, then manysearch; timed together through sh."""
    sig, out = ctx.work / "reads.sig.zip", ctx.work / "manysearch.csv"
    return ["sh", "-c", f"'{SOURMASH}' scripts singlesketch '{reads}' -q -p k=31,scaled={scaled} -n reads -o '{sig}' && "
                        f"'{SOURMASH}' scripts manysearch '{against}' '{sig}' -o '{out}' -c {threads} -A -N -q; "
                        f"s=$?; rm -f '{sig}' '{out}'; exit $s"]


def zst_reads(ctx, src):
    out = ctx.work / (src.name + ".zst")
    if not out.exists():
        run([ZSTD, "-q", "-T0", src, "-o", out])
        ctx.meta["fastq_zst"] = dict(zstd=run([ZSTD, "--version"]).stdout.strip(), args="-T0 (default level 3)",
                                     bytes=out.stat().st_size, sha256=sha256(out))
        save_meta(ctx)
    return out


def formats(ctx):
    sk, _, _ = panel_indexes(ctx)
    sets = {"fastq": smoke_rsv(ctx)} if ctx.smoke else dict(RSV)
    if "fastq.zst" in sets:
        sets["fastq.zst"] = zst_reads(ctx, RSV["fastq"])
    t = Table(ctx.out / "formats.tsv", ["format", "threads", "rep", "bases", "wall_s", "cpu_s", "rss_mb", "gbp_per_s"])
    bases = fastq_bases(sets["fastq"])
    for fmt, p in sets.items():
        n_bases = sum(fastq_bases(f) for f in files(p)) if isinstance(p, tuple) else bases
        ctx.meta.setdefault("format_bases", {})[fmt] = n_bases
        warm([*files(p), sk])
        for rep, n in trials(ctx.threads):
            wall, cpu, rss = timed([SKOPE, "query", "-q", "-t", n, sk, reads_arg(p), "-o", os.devnull])
            t.add(fmt, n, rep, n_bases, wall, cpu, rss, n_bases / wall / 1e9)


def threads(ctx):
    sk, syl, sms = panel_indexes(ctx)
    cmds = {"skope": lambda n, r: [SKOPE, "query", "-q", "-t", n, sk, r, "-o", os.devnull],
            "sylph": lambda n, r: [SYLPH, "query", syl, "-r", r, "-c", C, "-t", n, "-o", os.devnull],
            "sourmash": lambda n, r: sourmash(ctx, r, sms, n, C)}
    t = Table(ctx.out / "threads.tsv", ["tool", "sample", "threads", "rep", "bases", "wall_s", "cpu_s", "rss_mb",
                                        "gbp_per_s"])
    for kind, (src, bases) in read_sets(ctx).items():
        warm([src, sk, syl, sms])
        for rep, tool in trials(cmds):
            for n in ctx.sourmash_threads if tool == "sourmash" else ctx.threads:
                wall, cpu, rss = timed(cmds[tool](n, src))
                t.add(tool, kind, n, rep, bases, wall, cpu, rss, bases / wall / 1e9)


def kmers_skope(sk):
    for line in run([SKOPE, "index", "info", sk]).stdout.splitlines():
        if "Total k-mers" in line:
            return int(line.split(":")[1].strip().replace(",", ""))


def kmers_sylph(db):
    return sum(int(l.split(":")[1]) for l in run([SYLPH, "inspect", db]).stdout.splitlines()
               if "genome_kmers_num" in l)


def kmers_sourmash(sig_zip):
    n = 0
    with zipfile.ZipFile(sig_zip) as z:
        for name in z.namelist():
            if name.endswith((".sig", ".sig.gz")):
                raw = z.read(name)
                for sig in json.loads(gzip.decompress(raw) if name.endswith(".gz") else raw):
                    n += sum(len(s.get("mins", [])) for s in sig["signatures"])
    return n


def sweep(ctx):
    w = ctx.work / "sweep"
    w.mkdir(exist_ok=True)
    off = read_sets(ctx)["off"]
    on = smoke_rsv(ctx) if ctx.smoke else RSV["fastq"]
    t = Table(ctx.out / "sweep.tsv", ["tool", "log10_kmers", "kmers", "kmers_actual", "rate", "rep", "index_mb",
                                      "build_s", "build_cpu_s", "build_rss_mb",
                                      "query_s_on", "query_rss_mb_on", "bases_on",
                                      "query_s_off", "query_rss_mb_off", "bases_off"])
    samples = [(on, ctx.meta["sim"]["rsv_fastq_bases"]), off]
    ref = REFSEQ
    warm([on, ctx.off, ref])
    for rep, tool in trials(("skope", "sylph", "sourmash")):
        for e in ctx.exponents:
            n, pre = 10 ** e, w / f"{tool}_{e}"
            if tool == "skope":
                rate, index = f"{min(1.0, n / REFSEQ_SKOPE_KMERS):.8f}", f"{pre}.sk"
                build = [SKOPE, "index", "build-query", "-q", "-t", ctx.top, "-f", rate, ref, "-o", index]
                query = lambda s: [SKOPE, "query", "-q", "-t", ctx.top, index, s, "-o", os.devnull]
            elif tool == "sylph":
                rate, index = max(1, round(REFSEQ_SYLPH_KMERS / n)), f"{pre}.syldb"
                build = [SYLPH, "sketch", "-g", ref, "-k", 31, "-c", rate, "--min-spacing", 0, "-t", ctx.top,
                         "-o", pre]
                query = lambda s: [SYLPH, "query", index, "-r", s, "-c", rate, "-k", 31, "-t", ctx.top,
                                   "-o", os.devnull]
            else:
                rate, index = max(1, round(REFSEQ_SOURMASH_KMERS / n)), f"{pre}.sig.zip"
                build = [SOURMASH, "scripts", "singlesketch", ref, "-q", "-p", f"k=31,scaled={rate}",
                         "-n", "refseq", "-o", index]
                query = lambda s: sourmash(ctx, s, index, ctx.top, rate)
            bw, bc, br = timed(build)
            actual = kmers_skope(index) if tool == "skope" else \
                kmers_sourmash(index) if tool == "sourmash" else None
            size = round(os.path.getsize(index) / 1e6, 3)
            q = []
            for s, bases in samples:
                qw, _, qr = timed(query(s))
                q += [qw, qr, bases]
            os.remove(index)
            t.add(tool, e, n, actual, rate, rep, size, bw, bc, br, *q)
    shutil.rmtree(w)


def memory(ctx):
    sk, syl, sms = panel_indexes(ctx)
    ms = sylph_db(ctx, C_MS, SP_MS)
    t = Table(ctx.out / "memory.tsv", ["tool", "sample_gbp", "bases", "rep", "wall_s", "cpu_s", "rss_mb"])
    sub = ctx.work / "subset.fastq"
    for gbp in ctx.memory_gbp:
        bases = sample_human(gbp * 1e9, sub)
        ctx.meta.setdefault("memory_subsets", {})[str(gbp)] = dict(bases=bases, sha256=sha256(sub))
        cmds = {
            "skope": [SKOPE, "query", "-q", "-t", 8, sk, sub, "-o", os.devnull],
            "sylph": [SYLPH, "query", syl, "-r", sub, "-c", C, "-t", 8, "-o", os.devnull],
            "sylph_ms": [SYLPH, "query", ms, "-r", sub, "-c", C_MS, "-t", 8, "-o", os.devnull],
            "sourmash": sourmash(ctx, sub, sms, 8, C),
        }
        warm([sub, sk, syl, ms, sms])
        for rep, tool in trials(cmds):
            t.add(tool, gbp, bases, rep, *timed(cmds[tool]))
        sub.unlink()


def human(ctx):
    """Table S2: index the 24 CHM13 chromosomes and query the off-target reads."""
    w = ctx.work / "human"
    w.mkdir(exist_ok=True)
    fa = w / "chm13v2.fa"  # uncompressed, to keep decompression out of index times
    if not fa.exists():
        with gzip.open(CHM13, "rb") as f, open(f"{fa}.tmp", "wb") as o:
            shutil.copyfileobj(f, o, 1 << 24)
        os.rename(f"{fa}.tmp", fa)
    off, bases = read_sets(ctx)["off"]
    P = ctx.top
    t = Table(ctx.out / "human.tsv", ["tool", "step", "rep", "threads", "bases", "wall_s", "cpu_s", "rss_mb",
                                      "index_mb", "kmers"])
    warm([fa, off])
    ref, reads = fa, off
    sketch_csv = w / "chm13.csv"
    sketch_csv.write_text(f"name,genome_filename,protein_filename\nchm13,{ref},\n")
    spec = {"skope": (w / "chm13.sk",
                      lambda i: [SKOPE, "index", "build-query", "-q", "-i", "-t", P, ref, "-o", i],
                      lambda i: [SKOPE, "query", "-q", "-t", P, i, reads, "-o", os.devnull], kmers_skope),
            "sylph": (w / f"chm13.c{C}.syldb",
                      lambda i: [SYLPH, "sketch", "-g", ref, "-i", "-k", 31, "-c", C, "--min-spacing", 0,
                                 "-t", P, "-o", str(i).removesuffix(".syldb")],
                      lambda i: [SYLPH, "query", i, "-r", reads, "-c", C, "-k", 31, "-t", P, "-o", os.devnull],
                      kmers_sylph),
            "sourmash": (w / f"chm13.s{C}.sig.zip",
                         lambda i: [SOURMASH, "scripts", "manysketch", "-s", "-p", f"dna,k=31,scaled={C}",
                                    "-c", P, sketch_csv, "-o", i],
                         lambda i: sourmash(ctx, reads, i, P, C), kmers_sourmash)}
    for rep, tool in trials(spec):
        index, build, query, count = spec[tool]
        measurement = timed(build(index))
        size, k = index.stat().st_size / 1e6, count(index)
        t.add(tool, "index", rep, P, None, *measurement, size, k)
        t.add(tool, "query", rep, P, bases, *timed(query(index)), size, k)
        index.unlink()
    shutil.rmtree(w)


def settings(ctx):
    """Table S1: one-thread query of the on-target reads against the panel."""
    sk = panel_indexes(ctx)[0]
    on, bases = read_sets(ctx)["on"]
    t = Table(ctx.out / "settings.tsv", ["setting", "c", "min_spacing", "threads", "rep", "bases", "wall_s", "cpu_s",
                                         "rss_mb", "gbp_per_s"])
    dbs = {label: sylph_db(ctx, c, sp) for label, c, sp in SETTINGS if c}
    warm([on, sk, *dbs.values()])
    for rep, (label, c, sp) in trials(SETTINGS):
        cmd = ([SYLPH, "query", dbs[label], "-r", on, "-c", c, "-t", 1, "-o", os.devnull] if c else
               [SKOPE, "query", "-q", "-t", 1, sk, on, "-o", os.devnull])
        wall, cpu, rss = timed(cmd)
        t.add(label, c or "", "" if sp is None else sp, 1, rep, bases, wall, cpu, rss, bases / wall / 1e9)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, help="new results directory (default results/<timestamp>-<host>)")
    ap.add_argument("--smoke", action="store_true", help="smaller samples and fewer conditions, still three trials")
    a = ap.parse_args()
    if sys.platform.startswith("linux"):  # inherited by every tool
        os.sched_setaffinity(0, core_cpus())
    cores = physical_cores()
    host = platform.node().split(".")[0]
    out = a.out or ROOT / "results" / (time.strftime("%Y%m%d-%H%M%S") + f"-{host}" + ("-smoke" if a.smoke else ""))
    out.mkdir(parents=True, exist_ok=False)
    counts = sorted({n for n in (1, 2, 4, 8, 12) if n < cores} | {cores})
    ctx = argparse.Namespace(
        out=out, work=out / "work", smoke=a.smoke, mem=memory_bytes(), cores=cores, meta={}, top=cores,
        threads=sorted({1, cores}) if a.smoke else counts, sourmash_threads=sorted({1, cores}),
        memory_gbp=[0.02, 0.05] if a.smoke else MEMORY_GBP, exponents=[3, 5] if a.smoke else SWEEP_EXPONENTS)
    ctx.on, ctx.off = ctx.work / "on_target.fastq", ctx.work / "off_target.fastq"
    ctx.work.mkdir()
    print(f"{cpu_model()}: {cores} physical cores, {ctx.mem / 2**30:.0f} GiB; results in {out}", flush=True)
    environment(ctx, not a.smoke)
    for experiment in (sim, formats, threads, sweep, memory, human, settings):
        t0 = time.perf_counter()
        experiment(ctx)
        elapsed = round(time.perf_counter() - t0)
        ctx.meta.setdefault("seconds", {})[experiment.__name__] = elapsed
        save_meta(ctx)
        print(f"== {experiment.__name__} done in {elapsed} s", flush=True)


if __name__ == "__main__":
    main()
