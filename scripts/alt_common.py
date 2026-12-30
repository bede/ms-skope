"""Shared styling for manuscript figures."""
import os
from pathlib import Path
from paths import ROOT, DATA
import altair as alt
OUT = Path(os.environ.get("PAPER_FIGS", ROOT / "figures-paper"))
OUT.mkdir(parents=True, exist_ok=True)

alt.data_transformers.disable_max_rows()

TOOLS = ["skope", "sylph", "mash", "sourmash"]
LABEL = {"skope": "skope", "sylph": "sylph", "mash": "mash screen", "sourmash": "sourmash"}
TOOL_ORDER = [LABEL[t] for t in TOOLS]
OKABE_ITO = {"orange": "#E69F00", "sky_blue": "#56B4E9", "bluish_green": "#009E73", "yellow": "#F0E442",
             "blue": "#0072B2", "vermillion": "#D55E00", "reddish_purple": "#CC79A7", "black": "#000000"}
TOOL_COLOR = dict(zip(TOOL_ORDER, [OKABE_ITO[c] for c in ("blue", "orange", "vermillion", "bluish_green")]))
# sylph -c 8 --min-spacing 15, matching Skope's reference k-mer count (Table S1)
LABEL["sylph_ms"] = "sylph-min-spacing"
TOOL_COLOR["sylph-min-spacing"] = OKABE_ITO["reddish_purple"]
MS_TOOLS = ["skope", "sylph", "sylph_ms", "sourmash", "mash"]


SUP = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")


def pow10(values, title, lo=None, hi=None, pad=1.0):
    """Log scale spanning whole decades, widened by a factor of pad at each end."""
    import math
    lo = math.floor(math.log10(min(values))) if lo is None else lo
    hi = math.ceil(math.log10(max(values))) if hi is None else hi
    expr = "".join(f"round(log(datum.value) / LN10) == {e} ? '10{str(e).translate(SUP)}' : "
                   for e in range(lo, hi + 1)) + "''"
    return dict(scale=alt.Scale(type="log", domain=[10.0 ** lo / pad, 10.0 ** hi * pad], nice=False),
                axis=alt.Axis(values=[10.0 ** e for e in range(lo, hi + 1)], labelExpr=expr), title=title)


def tool_color(field="Tool", tools=TOOL_ORDER, **kw):
    return alt.Color(f"{field}:N", sort=tools, scale=alt.Scale(domain=tools, range=[TOOL_COLOR[t] for t in tools]), **kw)


PERF_TOOLS = ["skope", "sylph", "sourmash"]
PERF_LABEL = {"skope": "skope", "sylph": "sylph", "sourmash": "sourmash", "sylph_ms": "sylph-min-spacing"}
PERF_ORDER = [PERF_LABEL[t] for t in PERF_TOOLS]


def perf_color(field="Tool", tools=PERF_TOOLS, **kw):
    order = [PERF_LABEL[t] for t in tools]
    return alt.Color(f"{field}:N", sort=order,
                     scale=alt.Scale(domain=order, range=[TOOL_COLOR[LABEL[t]] for t in tools]), **kw)


READS_ORDER = ["on-target seqs", "off-target seqs"]


def dash_legend():
    """Legend showing line segments, not points."""
    return alt.Legend(title=None, orient="bottom", direction="horizontal", symbolType="M-1,0L1,0",
                      symbolStrokeColor="#444444", symbolFillColor="transparent", symbolStrokeWidth=3,
                      symbolSize=300, symbolOpacity=1)


def linear_y(top, field, title, max_ticks=6):
    """Y from zero to the first labelled tick at or above top, so panel titles align across a row."""
    import math
    for step in (s * 10 ** e for e in range(-3, 6) for s in (1, 2, 2.5, 5)):
        if math.ceil(top / step - 1e-9) <= max_ticks:
            break
    n = math.ceil(top / step - 1e-9)
    return alt.Y(field, scale=alt.Scale(domain=[0, n * step], nice=False),
                 axis=alt.Axis(values=[round(i * step, 6) for i in range(n + 1)], format=",.4~f"), title=title)


def reads_dash(field="Reads", **kw):
    return alt.StrokeDash(f"{field}:N", sort=READS_ORDER,
                          scale=alt.Scale(domain=READS_ORDER, range=[[1, 0], [5, 3]]), **kw)


# Scales plot areas but not text
SHRINK = 0.75


def _shrink(node, key=None):
    """Scale explicit sizes, band steps and pixel positions in a Vega-Lite spec."""
    if isinstance(node, dict):
        out = {}
        for k, v in node.items():
            if k in ("width", "height", "step", "continuousWidth", "continuousHeight") and isinstance(v, (int, float)):
                out[k] = v * SHRINK
            elif k in ("x", "y", "x2", "y2") and isinstance(v, dict) and set(v) == {"value"} and isinstance(v["value"], (int, float)):
                out[k] = {"value": v["value"] * SHRINK}
            else:
                out[k] = _shrink(v, k)
        return out
    if isinstance(node, list):
        return [_shrink(v) for v in node]
    return node


PERF_SPACING = 62
PERF_W = 237   # panel width and height, px
POINT_SIZE = 40   # square px
def perf_row(*panels):
    return alt.hconcat(*panels, spacing=PERF_SPACING, bounds="flush")


def save(chart, name, panels=3):
    """Style the chart and write it to OUT/name.pdf."""
    import io, vl_convert as vlc
    out = OUT / f"{name}.pdf"
    chart = (chart.configure(font="Helvetica Neue").configure_title(anchor="start", frame="group", fontWeight="normal",
                                                                   fontSize=11)
             .configure_axis(titleFontWeight="normal").configure_legend(titleFontWeight="normal", symbolOpacity=1,
                                                                         symbolSize=POINT_SIZE)
             .configure_header(titleFontWeight="normal", labelFontWeight="normal")
             # Vega-Lite defaults these to 0.7 opacity
             .configure_tick(opacity=1).configure_point(opacity=1, size=POINT_SIZE).configure_circle(opacity=1, size=POINT_SIZE)
             .configure_view(continuousWidth=300, continuousHeight=300, discreteWidth={"step": 20}, discreteHeight={"step": 20}))
    chart = type(chart).from_dict(_shrink(chart.to_dict()), validate=False)
    svg = io.StringIO()
    chart.save(svg, format="svg")
    out.write_bytes(vlc.svg_to_pdf(bold_panel_letters(svg.getvalue(), panels)))
    print("wrote", out)


def with_better(chart, direction, corner="top-left", lift=0):
    """Add a "↑ better" note in one corner of the plot, raised by lift px."""
    import pandas as pd
    arrow = {"up": "↑", "down": "↓", "left": "←"}[direction]
    left, top = corner.endswith("left"), corner.startswith("top")
    note = alt.Chart(pd.DataFrame({"t": [f"{arrow} better"]})).mark_text(
        x=0 if left else "width", y=0 if top else "height", align="left" if left else "right",
        baseline="top" if top else "bottom", dx=3 if left else -3, dy=3 if top else -3 - lift,
        fontSize=10, fontStyle="italic", color="#555555").encode(text="t:N")
    props = {k: getattr(chart, k) for k in ("title", "width", "height") if getattr(chart, k) is not alt.Undefined}
    inner = chart.copy()
    for k in props:
        setattr(inner, k, alt.Undefined)
    return alt.layer(inner, note).properties(**props)


def bold_panel_letters(svg, expected):
    """Bold each title's "a)" by editing the SVG; Vega cannot style part of a title."""
    import re
    svg, n = re.subn(r'(<text [^>]*>(?:<tspan[^>]*>)?)([a-z]\)) ', r'\1<tspan font-weight="bold">\2</tspan> ', svg)
    assert n == expected, (n, expected)
    return svg


def label_offsets(values, top, height, gap=12):
    """Vertical offsets (px) that keep end-of-line labels at least `gap` px apart."""
    pos, prev = {}, None
    for i in sorted(range(len(values)), key=lambda i: values[i]):
        p = values[i] / top * height
        if prev is not None and p < prev + gap:
            p = prev + gap
        pos[i], prev = p, p
    return [-(pos[i] - values[i] / top * height) for i in range(len(values))]
