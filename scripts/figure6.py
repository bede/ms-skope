"""Figure 6 and Tables S3 and S4. Strain containment and abundance."""
from collections import defaultdict
from fractions import Fraction
import csv
import os
from pathlib import Path
from statistics import median

import altair as alt
import pandas as pd
from alt_common import DATA, OUT, PERF_W, TOOL_COLOR, dash_legend, save

NAME = "figure6-matched"
GENOMES = ["F", "S7", "S1", "S2", "S3", "S4", "S5", "S6", "S8"]  # dominant, minor, absent
PAIRS = {"S1": "97.5% ANI", "S3": "99.1% ANI", "S4": "99.8% ANI", "S7": "99.99% ANI"}
PANEL_A_SHARE = 10
SHARES = (1, 10)

groups = defaultdict(dict)
with (DATA / "figure6-paired.tsv").open() as f:
    for r in csv.DictReader(f, delimiter="\t"):
        s, g = r["sample"], r["target"]
        assert g not in groups[s]
        groups[s][g] = r
assert len(groups) == 264

def fraction(row, mode):
    hits, markers = int(row[mode+"_hits"]), int(row[mode+"_markers"])
    assert 0 <= hits <= markers and markers > 0
    return Fraction(hits, markers)

rank, est, levels = defaultdict(list), defaultdict(list), defaultdict(set)
chosen = []
for s, group in groups.items():
    assert set(group) == set(GENOMES)
    minor, = [g for g in group if group[g]["role"] == "minor"]
    share = int(group[minor]["share"])
    assert share in (1, 10) and minor in PAIRS
    levels[minor,share].add((int(group[minor]["qmean"]), int(group[minor]["rep"])))
    depth = {g: Fraction(int(r["discriminatory_total_hits"]),int(r["discriminatory_markers"]))
             for g,r in group.items()}
    for g,r in group.items():
        assert r["relative"] == minor and int(r["share"]) == share
        assert abs(float(100*depth[g]/sum(depth.values())) - float(r["estimated_pct"])) < 1e-10
    est[minor,share].append(float(100*depth[minor]/sum(depth.values())))
    if minor == "S7" and share == PANEL_A_SHARE:
        chosen.append(s)
    # Rankings use 1% mixtures only
    if share != 1:
        continue
    absent = [r for r in group.values() if r["role"] == "absent"]
    assert len(absent) == 7
    for mode in ("ordinary", "discriminatory"):
        signal = fraction(group[minor], mode)
        competitors = [fraction(r, mode) for r in absent]
        assert signal not in competitors, "A tie needs explicit reporting"
        rank[minor,mode].append(sum(x > signal for x in competitors))

design = {(q,r) for q in [*range(13,21),22,25,30] for r in (1,2,3)}
for pair in PAIRS:
    for share in (1,10):
        assert len(est[pair,share]) == 33 and levels[pair,share] == design
    for mode in ("ordinary", "discriminatory"):
        values = rank[pair, mode]
        assert len(values) == 33
        print(pair, mode, "number of absent genomes ahead:", min(values), "to", max(values))
assert len(chosen) == 33
cont = {g: [float(100*fraction(groups[s][g], "discriminatory")) for s in chosen] for g in GENOMES}
ordinary = {g: median(float(100*fraction(groups[s][g], "ordinary")) for s in chosen) for g in GENOMES}

def tex_table(name, spec, header, rows):
    with (OUT / (name + ".tex")).open("w") as f:
        print(r"\begin{tabular}{" + spec + "}", r"\toprule", header, r"\midrule", sep="\n", file=f)
        for row in rows:
            print(" & ".join(row) + r" \\", file=f)
        print(r"\bottomrule", r"\end{tabular}", sep="\n", file=f)

records = []
for g in GENOMES:
    r = groups[chosen[0]][g]
    for key in ["accession", "role", "ordinary_markers", "discriminatory_markers"]:
        assert all(groups[s][g][key] == r[key] for s in chosen)
    records.append([r["role"].capitalize(), r["accession"].replace("_", r"\_"),
                    f"{int(r['ordinary_markers']):,}", f"{ordinary[g]:.2f}",
                    f"{int(r['discriminatory_markers']):,}", f"{median(cont[g]):.2f}"])
tex_table("table_s3", "llrrrr",
          r" & & \multicolumn{2}{c}{Default mode} & \multicolumn{2}{c}{Discriminatory mode} \\"
          "\n" r"\cmidrule(lr){3-4}\cmidrule(lr){5-6}"
          "\n" r"Role & Accession & Syncmers & Median (\%) & Syncmers & Median (\%) \\", records)
records = []
for p, label in PAIRS.items():
    row = [label.split("%")[0]]
    for share in (1,10):
        x = est[p,share]
        row.extend([f"{median(x):.2f}", f"{min(x):.2f}--{max(x):.2f}"])
    records.append(row)
tex_table("table_s4", "rrrrr",
          r" & \multicolumn{2}{c}{1\% mixture} & \multicolumn{2}{c}{10\% mixture} \\"
          "\n" r"\cmidrule(lr){2-3}\cmidrule(lr){4-5}"
          "\n" r"ANI (\%) & Median (\%) & Range (\%) & Median (\%) & Range (\%) \\", records)

BLUE = TOOL_COLOR["skope"]
LINE = 2
WIDTH = 338
# Offset aligns label baselines with the dash legend
LEGEND = alt.Legend(title=None, orient="bottom", direction="horizontal", offset=23.5)
modes = ["Discriminatory mode", "Default mode"]
rows = pd.DataFrame([{"row": i, "Default mode": ordinary[g], "Discriminatory mode": median(cont[g])}
                     for i, g in enumerate(GENOMES)])
y_scale = alt.Scale(domain=[8.5, -0.5], nice=False, zero=False)
y = alt.Y("row:Q", title=None, scale=y_scale, axis=alt.Axis(
    grid=False, values=[0, 1, 5], labelPadding=10,
    labelExpr=f"datum.value == 0 ? 'dominant ({100-PANEL_A_SHARE}%)' : "
              f"datum.value == 1 ? 'minor ({PANEL_A_SHARE}%)' : 'absent (0%)'"))
x_scale = alt.Scale(domain=[-2, 102], nice=False)
x_axis = alt.Axis(values=[0, 20, 40, 60, 80, 100])
x_title = "Median containment (%)"
base = alt.Chart(rows).encode(y=y)
links = base.mark_rule(color="#bbbbbb", strokeWidth=LINE).encode(
    x=alt.X("Discriminatory mode:Q", title=x_title, scale=x_scale, axis=x_axis), x2="Default mode:Q")
# Open circles first; the dominant strain's blue circle covers its open one
markers = base.transform_fold(["Default mode", "Discriminatory mode"], as_=["mode", "pct"]).mark_circle(
    strokeWidth=1.2).encode(
        x=alt.X("pct:Q", title=x_title, scale=x_scale, axis=x_axis),
        fill=alt.Fill("mode:N", scale=alt.Scale(domain=modes, range=[BLUE, "white"]), legend=LEGEND),
        stroke=alt.Stroke("mode:N", scale=alt.Scale(domain=modes, range=[BLUE, "#666"]), legend=LEGEND))
# Bracket for the seven absent strains
bracket = alt.Chart(pd.DataFrame({"row": [1.7, 1.7, 8.3, 8.3], "order": [0, 1, 2, 3],
                                  "x": [-4, -5, -5, -4]})).mark_line(color="#888", strokeWidth=1).encode(
    x=alt.X("x:Q", title=x_title, scale=x_scale, axis=x_axis), y=y, order="order:Q")
a = alt.layer(links, bracket, markers).properties(
    title="a) Containment estimates for dominant, minor and absent strains", width=WIDTH, height=PERF_W)

pairs = pd.DataFrame([dict(pair=PAIRS[p], share=s, low=min(v), high=max(v), estimate=median(v))
                      for (p, s), v in est.items() if s in SHARES])
pair_y = alt.Y("pair:N", sort=list(PAIRS.values()), title=None)
scale = alt.Scale(domain=[0,14], nice=False)
axis = alt.Axis(values=[0,1,2,4,6,8,10,12,14])

def abundance(field):
    return alt.X(field + ":Q", scale=scale, title="Estimated abundance (%)", axis=axis)

references = pd.DataFrame({"share": SHARES, "label": "Nominal abundance (1% and 10%)"})
reference = alt.Chart(references).mark_rule(color="#333333", strokeWidth=LINE, clip=True).encode(
    x=abundance("share"),
    strokeDash=alt.StrokeDash("label:N", scale=alt.Scale(range=[[6,4]]), legend=dash_legend()))
pair_chart = alt.Chart(pairs).encode(y=pair_y)
spread = pair_chart.mark_rule(color=BLUE, strokeWidth=LINE).encode(x=abundance("low"), x2="high:Q")
points = pair_chart.mark_circle(color=BLUE).encode(x=abundance("estimate"))
b = alt.layer(reference, spread, points).properties(
    title="b) Abundance estimates for the minor strain", width=WIDTH, height=PERF_W)

# Flush bounds keep panel spacing independent of title length
chart = alt.hconcat(a, b, bounds="flush", spacing=97).resolve_legend(fill="independent", stroke="independent", strokeDash="independent")
save(chart, NAME, 2)

