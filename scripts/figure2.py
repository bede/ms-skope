"""Figure 2. Matched sampling along HRV-1A and across all 16 genomes."""
import gzip
import json
import altair as alt
import numpy as np
import pandas as pd
from alt_common import DATA, LABEL, MS_TOOLS, TOOL_COLOR, with_better

with gzip.open(DATA / "positions.json.gz") as f:
    panel = json.load(f)
names = {**LABEL, "mash": "mash-screen"}
order = [names[t] for t in MS_TOOLS]
colors = [TOOL_COLOR[LABEL[t]] for t in MS_TOOLS]
scale = alt.Scale(domain=order, range=colors)
color = alt.Color("Tool:N", scale=scale, legend=None)
y = alt.Y("Tool:N", sort=order, title=None)
genome = panel["HRV-1A"]
track_names = {**names, "mash": "mash-screen*"}
track_order = [track_names[t] for t in MS_TOOLS]
track_y = alt.Y("Tool:N", sort=track_order, title=None)
track_color = alt.Color("Tool:N", scale=alt.Scale(domain=track_order, range=colors), legend=None)
ticks = pd.DataFrame([dict(Tool=track_names[t], Position=x) for t in MS_TOOLS for x in genome[t]])
counts = ticks.groupby("Tool").size().rename("kmers").reset_index()
track = alt.Chart(ticks).mark_tick().encode(
    x=alt.X("Position:Q", scale=alt.Scale(domain=[0, genome["length"]]),
            title="Human rhinovirus (HRV-1A) genome position (bp)"), y=track_y, color=track_color)
numbers = alt.Chart(counts).mark_text(align="left", dx=5).encode(
    x=alt.value(773), y=track_y, text=alt.Text("kmers:Q", format=","))
a = (track + numbers).properties(title="a) Sampled k-mer distribution at matched 4% density", width=773)

gaps, hist, uncovered = [], [], []
bins = np.arange(.5, 100.5, 3)
for tool in MS_TOOLS:
    internal, fractions = [], []
    for row in panel.values():
        pos, length = row[tool], row["length"]
        internal.extend(np.diff(pos))
        gaps.extend(dict(Tool=names[tool], Gap=x) for x in np.diff([0, *pos, length]) if x > 0)
        covered = np.zeros(length, dtype=bool)
        for start in pos:
            covered[start:start+31] = True
        fractions.append(1 - covered.mean())
    uncovered.append(dict(Tool=names[tool], Unsampled=100*np.mean(fractions)))
    shares = np.histogram(internal, bins=bins)[0] * 100 / len(internal)
    hist.extend(dict(Tool=names[tool], Gap=b, Share=v) for b,v in zip(bins, shares))

width = 304.5
spacing = alt.Scale(domain=[0, 100], nice=False)
box = alt.Chart(pd.DataFrame(gaps)).mark_boxplot(extent="min-max", clip=True).encode(
    x=alt.X("Gap:Q", scale=spacing, axis=alt.Axis(labels=False, ticks=False), title=None), y=y, color=color
).properties(title="b) 31mer spacing at matched 4% density", width=width)
lines = alt.Chart(pd.DataFrame(hist)).mark_line(interpolate="step-after").encode(
    x=alt.X("Gap:Q", scale=spacing, title="Spacing between sampled k-mer starts (bp)"),
    y=alt.Y("Share:Q", title="%", scale=alt.Scale(domain=[0, 40], nice=False),
            axis=alt.Axis(values=[0, 20, 40], titleAngle=0, titleAlign="right", titleBaseline="middle")),
    color=color).properties(width=width, height=100)
bars = alt.Chart(pd.DataFrame(uncovered)).mark_bar().encode(
    x=alt.X("Unsampled:Q", title="Unsampled reference genome bases (%)"), y=y, color=color
).properties(title="c) Uncovered bases at matched 4% density", width=width)
c = bars + bars.mark_text(align="left", dx=3).encode(text=alt.Text("Unsampled:Q", format=".1f"))
b = alt.vconcat(box, lines, spacing=8).resolve_scale(x="shared", color="independent")
bottom = alt.hconcat(b, with_better(c, "left", "top-right"), spacing=30).resolve_scale(color="independent")
chart = alt.vconcat(a, bottom, spacing=30).resolve_scale(color="independent")
