"""Figure 3. Containment accuracy and per-read recovery."""
import altair as alt, numpy as np, pandas as pd
from alt_common import *

L = pd.read_csv(DATA / "sim_results_matched.tsv", sep="\t")
idx = ["sample", "depth", "rep", "target", "length"]
w = L.pivot_table(index=idx, columns="tool", values="value").reset_index()
rep = L.pivot_table(index=idx, columns="tool", values="reported").reset_index()

S = PERF_W
DEPTH_COLOR = dict(sort=["0.1×", "1×", "10×"], scale=alt.Scale(domain=["0.1×", "1×", "10×"], range=["#b9a3e3", "#6b46b5", "#2e1763"]))

# (b) Skope containment against mapping breadth
ref = pd.DataFrame({"x": [0, 1], "y": [0, 1]})
mad = (w.skope - w.mapping).abs().groupby(w.depth).mean()
print("mean |skope - mapping| by depth:", mad.round(4).to_dict())
label = {f"{v:g}×": f"{v:g}× (MAE {m:.3f})" for v, m in mad.items()}
pts = alt.Chart(w.assign(Depth=w.depth.map(lambda v: f"{v:g}×"))).mark_circle(fillOpacity=0.7).encode(
    x=alt.X("mapping:Q", title="Minimap2 breadth of coverage"),
    y=alt.Y("skope:Q", title="Skope containment"),
    color=alt.Color("Depth:O", title="Simulated depth", **DEPTH_COLOR,
                    legend=alt.Legend(orient="none", legendX=10, legendY=8,
                                      labelExpr=" ".join(f"datum.label == '{k}' ? '{v}' :" for k, v in label.items()) + " datum.label")))
lines = alt.Chart(ref).mark_line(color="#333333", strokeDash=[6, 4]).encode(x="x:Q", y="y:Q")
a = (pts + lines).resolve_scale(color="independent").properties(title=["b) Skope containment vs.", "Minimap2 coverage breadth"], width=S, height=S)

# (a) Error against exact 31mer containment by genome length, averaged over depths
edges = np.logspace(np.log10(2000), np.log10(300000), 9)
mid = np.sqrt(edges[:-1] * edges[1:])
w["bin"] = np.clip(np.searchsorted(edges, w.length, side="right") - 1, 0, 7)
low = w.depth.isin([0.1, 1, 10])
err = []
B_TOOLS = ["skope", "sylph", "sylph_ms", "sourmash"]
for tool in B_TOOLS:
    sel = low & (rep[tool].values == 1)
    e = (w[tool] - w.exact).abs()[sel].groupby(w.bin[sel]).mean()
    n = sel.groupby(w.bin).sum()
    e = e[n.reindex(e.index) >= 20]
    err += [dict(Tool=LABEL[tool], Length=mid[i], Error=v, Bin=i) for i, v in e.items()]
# Numbers for the caption
tab = pd.DataFrame(err).pivot(index="Bin", columns="Tool", values="Error")
tab.index = [f"{edges[i] / 1e3:.2g}-{edges[i + 1] / 1e3:.2g} kb" for i in tab.index]
tab.to_csv(OUT / "error_by_length.tsv", sep="\t")
ratio = tab.drop(columns=LABEL["skope"]).div(tab[LABEL["skope"]], axis=0)
hashed = ratio.drop(columns=LABEL["sylph_ms"])
print(tab.round(4)); print("per-bin error ratio to Skope, sylph and sourmash:", round(hashed.min().min(), 2), "-",
                           round(hashed.max().max(), 2), "| sylph-min-spacing:", ratio[LABEL["sylph_ms"]].round(2).tolist())
xlen = alt.X("Length:Q", **pow10([1e3, 1e6], "Target genome length (bp)"))
b = alt.Chart(pd.DataFrame(err)).mark_line(point=True).encode(
    x=xlen, y=linear_y(max(e["Error"] for e in err), "Error:Q", "MAE vs. exact 31mer containment"),
    color=tool_color(tools=[LABEL[t] for t in B_TOOLS], legend=alt.Legend(title=None, orient="top-right", offset=6)),
).properties(title=["a) K-mer sampling error vs. genome", "length at matched density"], width=S, height=S)

# (c) Per-read syncmer recovery against read error, with (1 - e)^31, the chance of an error-free 31mer
r = pd.read_csv(DATA / "read_kmer_recovery.tsv", sep="\t")
r = r.assign(Error=100 - r.read_identity, Recovered=r.recovered_syncmers / r.ref_syncmers)
# LOESS: local quadratic, tricube weights over the nearest 10% of reads. The 95% CI follows R's
# predict(loess, se = TRUE), but with local residual variance because the spread changes with error.
EMAX, SPAN = 8.5, 0.10
ev, rv = r.Error.values, r.Recovered.values
NQ = int(SPAN * len(ev))


def loess(x):
    d = np.abs(ev - x)
    keep = d <= np.partition(d, NQ)[NQ]
    e, y, u = ev[keep], rv[keep], d[keep] / d[keep].max()
    w = (1 - u ** 3) ** 3
    X = np.column_stack([np.ones_like(e), e - x, (e - x) ** 2])
    XtW = X.T * w
    L = np.linalg.solve(XtW @ X, XtW)  # row 0 gives the fit at x
    beta = L @ y
    s2 = (w * (y - X @ beta) ** 2).sum() / w.sum()
    se = np.sqrt(s2 * (L[0] ** 2).sum())
    return beta[0], beta[0] - 1.96 * se, beta[0] + 1.96 * se


grid = np.linspace(0, EMAX, 171)
fit = pd.DataFrame([loess(x) for x in grid], columns=["Recovered", "lo", "hi"]).assign(Error=grid)
print("LOESS 95% CI half-width at 1, 5, 7, 8.5% error:",
      {x: round(float((fit.hi - fit.lo)[np.isclose(fit.Error, x)].iloc[0] / 2), 3) for x in (1.0, 5.0, 7.0, 8.5)})
print(f"read syncmer recovery: {len(r)} reads; LOESS at 0, 1, 2, 3, 5, 8% error:",
      {x: round(float(fit.Recovered[np.isclose(fit.Error, x)].iloc[0]), 3) for x in (0.0, 1.0, 2.0, 3.0, 5.0, 8.0)})
curve = pd.DataFrame({"Error": np.linspace(0, EMAX, 200)})
XMAX = 8   # clips the few reads past 8%
curve["Recovered"] = (1 - curve.Error / 100) ** 31
xe = alt.X("Error:Q", title="Empirical read error (%)", scale=alt.Scale(domain=[0, XMAX], nice=False))
yr = alt.Y("Recovered:Q", title="Fraction of syncmers recovered", scale=alt.Scale(domain=[0, 1]))
c = (alt.Chart(r.sample(10000, random_state=7)).mark_circle(color="black", fillOpacity=0.08, size=10, clip=True).encode(x=xe, y=yr)
     + alt.Chart(fit).mark_area(color="#6b46b5", opacity=0.3, clip=True).encode(x=xe, y="lo:Q", y2="hi:Q")
     + alt.Chart(fit).mark_line(color="#6b46b5", clip=True).encode(x=xe, y=yr)
     + alt.Chart(curve).mark_line(color="#333333", strokeDash=[6, 4], clip=True).encode(x=xe, y=yr)
     + alt.Chart(pd.DataFrame({"x": [XMAX * 0.97] * 2, "y": [0.95, 0.88], "t": ["LOESS (95% CI)", "(1 − error)³¹"],
                               "c": ["#6b46b5", "#333333"]})).mark_text(align="right", fontSize=11).encode(
         x="x:Q", y="y:Q", text="t:N", color=alt.Color("c:N", scale=None))
     ).properties(title=["c) Skope syncmer recovery", "vs. empirical read error"], width=S, height=S)

# 4 px tighter because panel a's tick labels are wider
chart = alt.hconcat(with_better(b, "down", "bottom-left"), a, c, spacing=PERF_SPACING - 4, bounds="flush").resolve_scale(color="independent")
