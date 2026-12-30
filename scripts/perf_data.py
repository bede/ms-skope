"""Reduce raw trials once per condition for Figures 4–5 and Tables S1–S2."""
import os
from pathlib import Path

import numpy as np
import pandas as pd

from bench_full import TRIALS
from paths import ROOT

APPLE = ROOT / "results/20261223-012916-zizz-2"
AMD = ROOT / "results/20261223-135839-artic-basecalling"
RESULTS = Path(os.environ.get("PERF_RESULTS", APPLE)).resolve()
REFSEQ_MBP = 537.968114
FORMATS = ["fasta", "fastq", "fastq.gz", "fastq.zst", "cbq", "2x150bp fastq.gz"]
FORMAT_COLORS = ["#4c78a8", "#f58518", "#e45756", "#b279a2", "#72b7b2", "#54a24b"]
READS_ORDER = ["on-target seqs", "off-target seqs"]
KEYS = {
    "formats": ["format", "threads"],
    "threads": ["tool", "sample", "threads"],
    "memory": ["tool", "sample_gbp"],
    "sweep": ["tool", "kmers"],
    "human": ["tool", "step"],
    "settings": ["setting"],
}


def best(name, run=RESULTS):
    """Independent minima for time and peak memory."""
    path = Path(run).resolve() / f"{name}.tsv"
    raw = pd.read_csv(path, sep="\t")
    keys = KEYS[name]
    metrics = (["build_s", "build_rss_mb", "query_s_on", "query_rss_mb_on", "query_s_off", "query_rss_mb_off"]
               if name == "sweep" else ["wall_s", "rss_mb"])
    if raw.empty or raw[keys].isna().any().any():
        raise ValueError(f"{path}: missing conditions")
    if not np.isfinite(raw[metrics]).all().all() or (raw[metrics] <= 0).any().any():
        raise ValueError(f"{path}: missing or invalid time or memory")
    groups = raw.groupby(keys)
    # The archived runs include single-trial conditions
    archived = path.parent in (APPLE, AMD)
    if not archived:
        for key, group in groups:
            if sorted(group.rep) != list(TRIALS):
                raise ValueError(f"{path}: {key} needs exactly trials {TRIALS}")
    result = groups[metrics].min()
    for col in ("bases", "bases_on", "bases_off", "threads", "rate", "kmers"):
        if col in raw and col not in keys:
            if (groups[col].nunique(dropna=False) != 1).any():
                raise ValueError(f"{path}: inconsistent {col} within a condition")
            result[col] = groups[col].first()
    if name == "human":
        result["index_mb"] = raw.loc[groups.wall_s.idxmin()].set_index(keys).index_mb
    if name in ("formats", "threads", "settings"):
        # Archived rates were rounded at collection
        result["gbp_per_s"] = groups.gbp_per_s.max() if archived else result.bases / result.wall_s / 1e9
    return result.reset_index()


def labelled(name, run):
    df = best(name, run)
    df["Tool"] = df.tool.replace({"sylph_ms": "sylph-min-spacing"})
    return df


def formats(run=RESULTS):
    fm = best("formats", run)
    fm["format"] = fm.format.replace({"paired fastq.gz": "2x150bp fastq.gz"})
    return fm[fm.format.isin(FORMATS)]


def threads(run=RESULTS):
    th = labelled("threads", run)
    th["Reads"] = th["sample"].map(dict(zip(("on", "off"), READS_ORDER)))
    return th


def memory(run=RESULTS):
    me = labelled("memory", run)
    return me.assign(rss_gb=me.rss_mb / 1000)


def sweep(run=RESULTS):
    d = labelled("sweep", run)
    d["index_mbp_per_s"] = REFSEQ_MBP / d.build_s
    queries = []
    for reads, k in zip(READS_ORDER, ("on", "off")):
        q = d[["Tool", "tool", "kmers"]].copy()
        q["Reads"] = reads
        q["query_gbp_per_s"] = d[f"bases_{k}"] / d[f"query_s_{k}"] / 1e9
        q["query_rss_gb"] = d[f"query_rss_mb_{k}"] / 1000
        queries.append(q)
    return d, pd.concat(queries, ignore_index=True)
