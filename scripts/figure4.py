"""Figure 4 and Supplementary Figure S1. Throughput by format, threads and target size."""
import altair as alt, pandas as pd
from alt_common import *
import perf_data

FORMATS = perf_data.FORMATS
LEGEND = alt.Legend(title=None, orient="bottom", direction="horizontal")
POINTS = alt.OverlayMarkDef(filled=True)


def build(results=perf_data.RESULTS):
    fm = perf_data.formats(results)
    th = perf_data.threads(results)
    q = perf_data.sweep(results)[1]
    top = max(fm.gbp_per_s.max(), th.gbp_per_s.max(), q.query_gbp_per_s.max())
    T = sorted(set(fm.threads) | set(th.threads))
    legend = LEGEND
    xt = alt.X("threads:Q", scale=alt.Scale(domain=[0, max(T)], nice=False), axis=alt.Axis(values=T), title="Threads")
    yt = linear_y(top, "gbp_per_s:Q", "Throughput (Gbp/s)")

    def end_labels(last, value, fmt, color):
        """Label each line right of its last point."""
        last = last.reset_index(drop=True)
        dys = label_offsets(list(last[value]), top, PERF_W)
        return alt.layer(*[alt.Chart(last.iloc[[i]]).mark_text(align="left", baseline="middle", dx=6, dy=dy,
                                                                 fontSize=10)
                           .encode(x=xt, y=yt, text=alt.Text(f"{value}:Q", format=fmt), color=color)
                           for i, dy in enumerate(dys)])

    tools = alt.Chart(th).mark_line(point=POINTS).encode(
        x=xt, y=yt, color=perf_color(legend=legend), strokeDash=reads_dash(legend=None), detail="Reads:N")
    title_b = ["b) FASTQ throughput", "vs. thread count"]
    last_b = th[(th.threads == th.threads.max()) & (th.Reads == READS_ORDER[0])]
    b = alt.layer(tools, end_labels(last_b, "gbp_per_s", ".2r", perf_color(legend=None)))
    b = b.properties(title=title_b, width=PERF_W, height=PERF_W)

    c = alt.Chart(q).mark_line(point=POINTS, clip=True).encode(
        x=alt.X("kmers:Q", **pow10(q.kmers, "Target k-mer count", pad=1.4)),
        y=linear_y(top, "query_gbp_per_s:Q", "Throughput (Gbp/s)"),
        color=perf_color(legend=None), strokeDash=reads_dash(legend=dash_legend()),
        detail="Reads:N",
    ).properties(title=["c) FASTQ throughput", "vs. target k-mer count"], width=PERF_W, height=PERF_W)

    # Linear scaling from the fastest single-thread format
    one = fm[fm.threads == 1].gbp_per_s.max()
    ideal = alt.Chart(pd.DataFrame({"threads": [0, max(T)], "gbp_per_s": [0, max(T) * one]})).mark_line(
        strokeDash=[6, 4], color="#bbbbbb", clip=True).encode(x=xt, y=yt)
    fmt_scale = alt.Scale(domain=FORMATS, range=perf_data.FORMAT_COLORS)
    fmt_color = alt.Color("format:N", sort=FORMATS, scale=fmt_scale,
                          legend=alt.Legend(title=None, orient="bottom", direction="horizontal", columns=2))
    last = fm[fm.threads == fm.threads.max()]
    a = (ideal + alt.Chart(fm).mark_line(point=POINTS).encode(x=xt, y=yt, color=fmt_color)
         + end_labels(last, "gbp_per_s", ".1f", alt.Color("format:N", scale=fmt_scale, legend=None))
         ).properties(title=["a) Skope throughput", "vs. thread count"], width=PERF_W, height=PERF_W)

    return (perf_row(with_better(a, "up"), with_better(b, "up"), with_better(c, "up"))
            .resolve_scale(color="independent", strokeDash="independent"))


