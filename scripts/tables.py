"""Tables S1 and S2."""
import json
from pathlib import Path
import pandas as pd
from alt_common import DATA, OUT
from perf_data import best, RESULTS

CHM13_MBP = 3_117.275501   # excludes chrM
TOOLS = {"skope": "skope (default, -i)", "sylph": "sylph -c 23, no spacing (-i)",
         "sourmash": "sourmash scaled=23 (manysketch --singleton)"}


def settings():
    df = pd.read_csv(DATA / "supp_sylph_settings.tsv", sep="\t")
    timing = best("settings").set_index("setting")
    df = df.join(timing, on="setting", validate="one_to_one")
    if df.wall_s.isna().any():
        raise ValueError("Incomplete settings benchmark")
    df["peak_mb"] = df.rss_mb
    t = pd.DataFrame({
        "Tool and settings": df.setting,
        "Reference k-mers": df.reference_kmers.map("{:,}".format),
        "Read k-mers kept": df.read_sampling,
        "Containment error": df.containment_mae.map("{:.4f}".format),
        "Genomes reported": df.reported,
        "Uncovered bases (%)": df.uncovered_pct.map("{:.1f}".format),
        "Throughput (Gbp/s)": df.gbp_per_s.map("{:.2f}".format),
        "Peak memory (MB)": df.peak_mb.map("{:,.0f}".format)})
    write_table(t, "table_s1")


def human():
    run = RESULTS
    env = json.loads((run / "env.json").read_text())
    best_rows = best("human").set_index(["tool", "step"])
    tools = list(TOOLS)
    g = lambda x, step, col: best_rows.loc[(x, step), col]
    t = pd.DataFrame({
        "Tool and settings": [TOOLS[x] for x in tools],
        "Target k-mers": [f"{int(g(x, 'index', 'kmers')):,}" for x in tools],
        "Index size (MB)": [f"{g(x, 'index', 'index_mb'):,.0f}" for x in tools],
        "Index time (s)": [f"{g(x, 'index', 'wall_s'):.1f}" for x in tools],
        "Index throughput (Mbp/s)": [f"{CHM13_MBP / g(x, 'index', 'wall_s'):,.0f}" for x in tools],
        "Index peak memory (GB)": [f"{g(x, 'index', 'rss_mb') / 1000:.1f}" for x in tools],
        "Query time (s)": [f"{g(x, 'query', 'wall_s'):.1f}" for x in tools],
        "Query throughput (Gbp/s)": [f"{g(x, 'query', 'bases') / g(x, 'query', 'wall_s') / 1e9:.2f}" for x in tools],
        "Query peak memory (GB)": [f"{g(x, 'query', 'rss_mb') / 1000:.1f}" for x in tools]})
    write_table(t, "table_s2", f"% {env['cpu']}, {env['physical_cores']} physical cores ({run.name})")


def write_table(t, name, comment=""):
    out = OUT / name
    t.to_csv(f"{out}.tsv", sep="\t", index=False)
    esc = lambda s: str(s).replace("%", r"\%").replace("--", "-{}-").replace("_", r"\_")
    lines = [comment,
             r"\begin{tabular}{l" + "r" * (len(t.columns) - 1) + "}", r"\toprule",
             " & ".join(esc(c) for c in t.columns) + r" \\", r"\midrule"]
    lines += [" & ".join(esc(v) for v in row) + r" \\" for row in t.itertuples(index=False)]
    lines += [r"\bottomrule", r"\end{tabular}"]
    Path(f"{out}.tex").write_text("\n".join(lines) + "\n")
