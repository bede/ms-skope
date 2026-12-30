"""Figure 5. Peak memory and indexing throughput."""
import altair as alt, pandas as pd
from alt_common import *
import perf_data

me = perf_data.memory()
d, q = perf_data.sweep()
LEGEND = alt.Legend(title=None, orient="bottom", direction="horizontal", columns=2)
POINTS = alt.OverlayMarkDef(filled=True)
xk = alt.X("kmers:Q", **pow10(d.kmers, "Target k-mer count", pad=1.4))

sample_mem = alt.Chart(me).mark_line(point=POINTS).encode(
    x=alt.X("sample_gbp:Q", scale=alt.Scale(domain=[0, 10], nice=False),
            axis=alt.Axis(values=[0, 1, 5, 10]), title="Sample size (Gbp of human ONT reads)"),
    y=linear_y(me.rss_gb.max(), "rss_gb:Q", "Peak memory (GB)"),
    color=perf_color(tools=["skope", "sylph", "sylph_ms", "sourmash"], legend=LEGEND),
).properties(title=["a) Memory use", "vs. sample data size"], width=PERF_W, height=PERF_W)

kmer_mem = alt.Chart(q).mark_line(point=POINTS, clip=True).encode(
    x=xk, y=linear_y(q.query_rss_gb.max(), "query_rss_gb:Q", "Peak memory (GB)"),
    color=perf_color(legend=None), strokeDash=reads_dash(legend=dash_legend()), detail="Reads:N",
).properties(title=["b) Memory use", "vs. target k-mer count"], width=PERF_W, height=PERF_W)

indexing = alt.Chart(d).mark_line(point=POINTS, clip=True).encode(
    x=xk, y=linear_y(d.index_mbp_per_s.max(), "index_mbp_per_s:Q", "Target indexing throughput (Mbp/s)"),
    color=perf_color(tools=["skope", "sylph", "sylph_ms", "sourmash"], legend=None),
).properties(title=["c) Indexing throughput", "vs. target k-mer count"], width=PERF_W, height=PERF_W)

chart = (perf_row(with_better(sample_mem, "down", "bottom-right", lift=5), with_better(kmer_mem, "down", "bottom-left", lift=10), with_better(indexing, "up", "top-right"))
     .resolve_scale(color="independent", strokeDash="independent"))
