"""JBME cadence figures. Render aggregate and event records with deterministic paired comparisons.
Each page is 6.50 in wide. Uses recorded and simulated conditions already analyzed in the study.
The original figures use Arial. Liberation Sans and DejaVu Sans are fallbacks.
"""

import argparse
import json
import platform
from hashlib import sha256
from pathlib import Path

import matplotlib as mpl
import numpy as np
import pandas as pd

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import findfont
from matplotlib.patches import PathPatch, Rectangle
from matplotlib.path import Path as MPath

pa = argparse.ArgumentParser(description=__doc__)
home = Path(__file__).resolve().parent
pa.add_argument("--data", type=Path, default=Path("plot_inputs"))
pa.add_argument("--out", type=Path, required=True)
pa.add_argument("--draft", action="store_true")
pa.add_argument(
    "--ids",
    nargs="+",
    choices="2 3 4 5 A1 A2 A3 S1 S2".split(),
    default="2 3 4 5 A1 A2 A3 S1 S2".split(),
)
a = pa.parse_args()
dat = a.data.resolve()
d = a.out.resolve()
d.mkdir(exist_ok=True, parents=True)
inputs = json.loads((dat / "inputs.json").read_text("utf8"))
for file, hs in inputs.items():
    if sha256((dat / file).read_bytes()).hexdigest() != hs:
        raise RuntimeError(file)


def js(p):
    return json.loads(p.read_text("utf-8-sig"))


def data(tag):
    return pd.read_csv(dat / (tag + ".csv"), float_precision="round_trip")


db = data("estimates").set_index("id")
q = js(dat / "extra.json")
paired = js(dat / "paired_check.json")["full"]
assert np.isclose(db.at["HE.common.delta", "estimate"], -8.75)
assert db.at["fs20.C_peak.abs", "numerator"] == 301
ev = data("events")
assert len(ev) == 15 and list(ev.HE_ms[:3]) == [50, 50, 0]
gr = ["HS", "HOA", "KOA", "ACL", "CVA", "PD", "CIPN", "RIL", "All"]
sites = ["HE", "LB"]
INK = "#18232B"
M = "#37444D"
A = "#69777F"
G = "#D6DDE0"
L = "#EBEFF0"
BG = "#FFFFFF"
B = "#004D77"
ORANGE = "#B5521C"
TE = "#007561"
CR = "#A0234F"
C = [B, ORANGE]
shape = ["o", "s"]
DASH = (0, (3, 2))
DOT = (0, (1.35, 2.05))
labels = {
    "2": "Cohort estimates and paired site differences",
    "S2": "Reclassification in the stroke cohort",
    "4": "Effect of reference cadence on paired error differences",
    "A1": "Sensor locations and event timing",
    "A2": "Timing error for matched triplets",
    "A3": "Recorded and resampled acceleration",
    "S1": "Paired agreement between sites",
    "3": "Classification of fixed cadence estimates under two foot references",
    "5": "Measurement coverage at the segment, participant and visit levels",
}


def select_font():
    for name in ["Arial", "Liberation Sans", "DejaVu Sans"]:
        try:
            findfont(name, fallback_to_default=False)
        except ValueError:
            continue
        return name
    raise RuntimeError("No suitable sans serif font")


font = select_font()
W = 468


def f(v, n=1, sign=False):
    if abs(v) < 0.5 * 10 ** (-n):
        v = 0.0
    return (("+" if sign and v > 0 else "") + format(v, f".{n}f")).replace("-", "−")


def ticks(v):
    return str(v).replace("-", "−")


def ci(z, n=2, sign=False):
    return f(z[0], n, sign) + "  [" + f(z[1], n) + ", " + f(z[2], n) + "]"


def est(k):
    r = db.loc[k]
    u = tuple((float(r[n]) for n in ["estimate", "lo", "hi"]))
    assert u[1] - 1e-08 <= u[0] <= u[2] + 1e-08, (k, u)
    used[k] = u
    return u


def extra(k):
    r = q[k]
    u = tuple((float(r[n]) for n in ["v", "lo", "hi"]))
    assert u[1] - 1e-08 <= u[0] <= u[2] + 1e-08 and (not r["invalid"]), (k, u)
    used[k] = u
    return u


def X(x1, x2, a, b):
    return lambda v: x1 + (v - a) * (x2 - x1) / (b - a)


def LX(x1, x2, u):
    return lambda v: x1 + np.log1p(v) * (x2 - x1) / np.log1p(u)


def start(k, h):
    global fig, ax, H, key, used, checks
    H = h
    key = k
    used = {}
    checks = {}
    fig = plt.figure(figsize=(W / 72, H / 72), dpi=216, facecolor=BG)
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, W), ylim=(H, 0))
    ax.set_axis_off()


def text(x, y, s, sz=7.6, c=INK, b=False, align="left", angle=0, **kw):
    return ax.text(
        x,
        y,
        str(s),
        va="center",
        ha=align,
        c=c,
        # Keep the wider bundled fallback face inside the original label boxes.
        fontsize=sz * ((0.84 if angle else 0.89) if font == "DejaVu Sans" else 1),
        weight="bold" if b else "normal",
        rotation=angle,
        parse_math=False,
        zorder=20,
        **kw,
    )


def mid(x, y, s, sz=7.6, c=INK, b=False):
    return text(x, y, s, sz, c, b, "center")


def rt(x, y, s, sz=7.6, c=INK, b=False):
    return text(x, y, s, sz, c, b, "right")


def panel(x, y, tag, label="", sz=8.6):
    text(x, y, "(" + tag + ")", 9.0, INK, True)
    if label:
        text(x + 16, y, label, sz, INK, True)


def lin(x, y, u, v, c=G, w=0.5, ls="-", z=1):
    ax.plot([x, u], [y, v], lw=w, ls=ls, c=c, zorder=z, solid_capstyle="butt", dash_capstyle="butt")


def box(x, y, u, v, c=L, z=0, ec="none", lw=0.0):
    ax.add_patch(Rectangle((x, y), u, v, fc=c, ec=ec, lw=lw, zorder=z))


def pt(x, y, c=INK, m="o", s=4, h=False, z=7, ew=0.85):
    ax.plot(
        x,
        y,
        marker=m,
        markersize=s,
        markeredgewidth=ew,
        markerfacecolor=BG if h else c,
        markeredgecolor=c,
        linestyle="none",
        zorder=z,
    )


def sitelegend(x, y, short=False):
    for j, t in enumerate(sites if short else ["Forehead", "Lower back"]):
        xx = x + (32 if short else 56) * j
        pt(xx, y, C[j], shape[j], 4, j)
        text(xx + 6, y, t, 7.65, C[j], True)


def bar(mapx, y, r, c=INK, m="o", h=False, ms=4, cap=2, lw=1.03):
    v, left_edge, u = r
    lin(mapx(left_edge), y, mapx(u), y, c, lw, "-", 6)
    for e in [left_edge, u]:
        lin(mapx(e), y - cap, mapx(e), y + cap, c, 0.77, "-", 6)
    pt(mapx(v), y, c, m, ms, h, 8)


def xgrid(x, vals, top, base, emph=False, tick_y=None, sz=7.1, skip=()):
    for k in vals:
        z = emph and k == 0
        lin(x(k), top, x(k), base, A if z else G, 0.84 if z else 0.45, DASH if z else "-", 1)
        if k not in skip:
            mid(x(k), base + 8 if tick_y is None else tick_y, ticks(k), sz, M, z)


def swarm(v, gap=2.25, amp=3.8):
    positions = []
    dy = np.zeros(len(v))
    for i in np.argsort(v, kind="stable"):
        x = v[i]
        positions = [(u, b) for u, b in positions if x - u < gap]
        y = max(
            [0, -amp / 2, amp / 2, -amp, amp],
            key=lambda a: min([gap**2] + [(a - b) ** 2 + (x - u) ** 2 for u, b in positions]),
        )
        positions.append((x, y))
        dy[i] = y
    return dy


def save():
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    seen = []
    warnings = []
    for t in ax.texts:
        x0, y0, x1, y1 = t.get_window_extent(ren).extents * 72 / fig.dpi
        r = [float(v) for v in [x0, H - y1, x1, H - y0]]
        if r[0] < 0.6 or r[1] < 0.6 or r[2] > W - 0.6 or (r[3] > H - 0.6):
            warnings.append(("edge", t.get_text(), [round(z, 1) for z in r]))
        for s, b in seen:
            if (
                min(b[2], r[2]) - max(b[0], r[0]) > 0.46
                and min(b[3], r[3]) - max(b[1], r[1]) > 0.85
            ):
                warnings.append(("overlap", s, t.get_text(), round(r[0], 1), round(r[1], 1)))
        seen.append([t.get_text(), r])
    name = "Figure_" + key
    meta = dict(Title=labels[key], Creator="Matplotlib", CreationDate=None)
    print(
        key, "pt", W, H, "labels", len(seen), "warnings", len(warnings), warnings[:10], flush=True
    )
    if a.draft:
        fig.savefig(d / (name + ".png"), dpi=154, facecolor=BG)
    else:
        assert not warnings, (key, warnings)
        fig.savefig(d / (name + ".pdf"), facecolor=BG, metadata=meta)
        fig.savefig(d / (name + ".png"), dpi=600, facecolor=BG)
        for kind, ext in [("path", ".svg"), ("none", "_edit.svg")]:
            with mpl.rc_context({"svg.fonttype": kind}):
                fig.savefig(
                    d / (name + ext),
                    facecolor=BG,
                    metadata={"Date": None, "Title": labels[key], "Creator": "Matplotlib"},
                )
    manifest = dict(
        label=key,
        pt=[W, H],
        checks=checks,
        values=used,
        labels=seen,
        warnings=warnings,
        version=dict(
            matplotlib=mpl.__version__,
            numpy=np.__version__,
            pandas=pd.__version__,
            python=platform.python_version(),
        ),
    )
    (d / (name + ".json")).write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2, default=lambda v: v.item()), "utf8"
    )
    plt.close(fig)


def hr(y, x=3, w=465):
    lin(x, y, w, y, "#B4BFC4", 0.48)


def h0(x, y, r, v, c=INK, lw=0.65):
    lin(x, y, r, v, c, lw, z=2)


def num(x, y, val, sz=7.3, c=M, b=False):
    rt(x, y, f(val, 2), sz, c, b)


def keymark(x, y, col, kind, label, hollow=False, fs=7.5):
    pt(x, y, col, kind, 4.1, hollow, 10, 0.83)
    text(x + 6, y, label, fs, INK)


def diag_scatter(left, bottom, width, e, ix, xlab, ylab, marks, cols, small=False):
    top = bottom - width
    right = left + width
    x = LX(left, right, 60)
    y = LX(bottom, top, 60)
    assert e.max() < 60 and e.min() >= 0
    lin(left, bottom, right, bottom, M, 0.68)
    lin(left, top, left, bottom, M, 0.68)
    lin(left, bottom, right, top, "#9AA4A8", 0.7)
    lin(x(5), top, x(5), bottom, M, 0.8, DASH, 2)
    lin(left, y(5), right, y(5), M, 0.8, DASH, 2)
    for k in [0, 1, 5, 20, 60]:
        lin(left - 2.5, y(k), left, y(k), M, 0.65)
        lin(x(k), bottom, x(k), bottom + 2.5, M, 0.65)
        rt(left - 4.4, y(k), k, 7.3, INK, k == 5)
        mid(x(k), bottom + 8, k, 7.3, INK, k == 5)
    mid((left + right) / 2, bottom + 19, xlab, 7.65, INK, True)
    label_offset = 2.5 if font == "DejaVu Sans" else 0.0
    text(left - 21, (top + bottom) / 2 + label_offset, ylab, 7.65, INK, True, "center", 90)
    for i in [0, 3, 1, 2]:
        take = ix == i
        ex, ey = e[take].T
        area = [3.2, 12.5, 15.3, 10.5][i] if small else [9.4, 19, 22, 15][i]
        ax.scatter(
            x(ex),
            y(ey),
            s=area,
            marker=marks[i],
            fc=cols[i] if i != 3 else "none",
            ec=["none", BG, BG, cols[i]][i],
            lw=[0, 0.3, 0.32, 0.68][i],
            alpha=([0.27, 0.84, 0.87, 0.8] if small else [0.53, 0.96, 1, 0.92])[i],
            zorder=[3, 6, 7, 4][i],
        )
    return np.bincount(ix, minlength=4).tolist()


def draw2():
    start("2", 244)
    p = data("paired")
    assert len(p) == 183
    panel(3, 9, "a", "Absolute error", 8.6)
    panel(168, 9, "b", "Paired difference", 8.6)
    panel(302, 9, "c", "Errors on the same segment", 8.5)
    keymark(6, 25, B, "o", "Forehead (HE)")
    keymark(81, 25, ORANGE, "s", "Lower back (LB)", True)
    mid(222, 25, "Forehead − lower back", 7.7, M)
    mid(393, 25, "1,860 paired segments", 7.65, M)
    text(3, 40, "Cohort", 7.4, M, True)
    rt(59, 40, "n", 7.5, M, True)
    mid(116, 40, "Median (steps/min)", 7.3, M)
    mid(228, 40, "Median (steps/min)", 7.3, M)
    hr(48, 3, 293)
    x = LX(69, 137, 7.5)
    z = X(176, 260, -0.6, 1.25)
    xgrid(x, [0, 1, 2, 4, 7], 49, 219, False, 227, 7.15)
    xgrid(z, [-0.5, 0, 0.5, 1], 49, 219, True, 227, 7.2)
    for i, g in enumerate(gr):
        sub = p if g == "All" else p[p.cohort == g]
        y = 58 + i * 18.5 + int(i == 8) * 3
        b = i in (4, 8)
        if i == 8:
            hr(198, 3, 293)
        if g == "CVA":
            box(2, y - 9, 291, 18, "#F0F4F6", 0)
        lab = ["HS", "HOA", "KOA", "ACL", "Stroke", "PD", "CIPN", "RIL", "All"][i]
        text(3, y, lab, 7.65, INK, b)
        rt(59, y, len(sub), 7.45, INK, b)
        for j, k in enumerate(sites):
            v = sub[k].to_numpy()
            y1 = y + 8.1 * (j - 0.5)
            r = est(g + "." + k + ".C_peak.mae")
            assert abs(np.median(v) - r[0]) < 5e-07 and r[2] <= 7.5 and (r[1] >= 0)
            bar(x, y1, r, C[j], shape[j], j, 3.9, 1.85, 0.99)
            num(161, y1, r[0], 7.35, C[j], b)
        r = est(g + ".site.C_peak.mae")
        assert abs(np.median(sub.HE - sub.LB) - r[0]) < 5e-07 and r[1] >= -0.6 and (r[2] <= 1.25)
        bar(z, y, r, INK, "D", False, 3.75, 2.5, 1.05)
        rt(292, y, f(r[0], 2, True), 7.35, INK, b)
    mid(103, 238, "ln(1 + error)", 7.2, M)
    mid(218, 238, "Linear scale", 7.2, M)
    e = data("agreement")[["step_LB", "step_HE"]].to_numpy()
    ix = (e[:, 0] > 5).astype(int) + 2 * (e[:, 1] > 5).astype(int)
    marks = ["o", "s", "o", "D"]
    cols = ["#758894", ORANGE, B, "#283942"]
    counts = diag_scatter(
        329, 162, 125, e, ix, "Lower back (steps/min)", "Forehead (steps/min)", marks, cols, True
    )
    assert counts == [1621, 70, 72, 97]
    hr(191, 305, 465)
    mid(385, 200, "Sites with error >5 steps/min", 7.45, INK, True)
    for k, i in enumerate([0, 3, 2, 1]):
        u = 310 + k % 2 * 84
        y = 214 + k // 2 * 14
        txt = ["Neither", "LB only", "HE only", "Both"][i]
        keymark(u, y, cols[i], marks[i], txt, i == 3, 7.3)
        rt(u + 69, y, f"{counts[i]:,}", 7.5, INK, True)
    checks.update(
        people=183, cohorts=8, segments=len(e), neither_LB_HE_both=counts, intervals=len(used)
    )
    save()


def drawS2():
    start("S2", 247)
    e = data("stroke_errors")[["step", "stride", "AGS"]].to_numpy()
    flags = e > 5
    assert e.shape == (162, 3) and flags.sum(0).tolist() == [57, 40, 46]
    labs = ["Step", "Stride", "AGS"]
    panel(3, 9, "a", "Large errors in 162 segments")
    panel(214, 9, "b", "Segments crossing the 5 steps/min threshold")
    pairs = [(0, 1), (0, 2), (1, 2)]
    transitions = []
    x = X(42, 143, 0, 55)
    xgrid(x, [0, 10, 20, 30, 40, 50], 29, 75, False, 83)
    mid(92, 22, "Proportion (%)", 7.35, M)
    rt(202, 22, "Count", 7.35, M)
    for i, k in enumerate(["CVA.HE.C_peak", "CVA.HE.C_peak_stride.failure", "CVA.HE.C_ags"]):
        y = 37 + i * 16
        z = est(k)
        assert np.isclose(100 * flags[:, i].mean(), z[0]) and z[2] < 55
        text(4, y, labs[i], 7.75, INK, True)
        bar(x, y, z, INK, "o", False, 4.15, 2.7)
        rt(175, y, f(z[0]) + "%", 7.55, INK)
        rt(201, y, flags[:, i].sum(), 7.75, INK, True)
    lin(208, 2, 208, 84, G, 0.6)
    x1 = X(285, 446, -25, 25)
    for v in [-20, -10, 0, 10, 20]:
        lin(x1(v), 29, x1(v), 75, M if v == 0 else G, 0.7 if v == 0 else 0.45)
        mid(x1(v), 83, abs(v), 7.25, M)
    mid(x1(-13), 22, "Resolved", 7.55, TE, True)
    mid(x1(13), 22, "New", 7.55, CR, True)
    cols = ["#80919B", TE, CR, M]
    mk = ["o", "D", "^", "s"]
    for j, (u, v) in enumerate(pairs):
        ix = flags[:, u].astype(int) + 2 * flags[:, v].astype(int)
        y = 37 + 16 * j
        text(214, y, labs[u] + " → " + labs[v], 7.65, INK, j == 0)
        n = np.bincount(ix, minlength=4)
        for i, value in enumerate([-n[1], n[2]]):
            c = cols[i + 1]
            xv = x1(value)
            lin(x1(0), y, xv, y, c, 1.65, z=4)
            pt(xv, y, c, mk[i + 1], 4.4)
            text(
                xv + (-5.5 if i == 0 else 5.5),
                y,
                abs(value),
                7.85,
                c,
                True,
                "right" if i == 0 else "left",
            )
        left = 27 + j * 155
        text(left - 24, 121, "(" + chr(99 + j) + ")", 9.05, INK, True)
        z = diag_scatter(
            left,
            222,
            110,
            e[:, [u, v]],
            ix,
            labs[u] + " error (steps/min)",
            labs[v] + " error (steps/min)",
            mk,
            cols,
        )
        transitions.append(z)
    hr(92)
    for j, label in enumerate(["Both ≤5", "Resolved (>5 to ≤5)", "New (≤5 to >5)", "Both >5"]):
        keymark([21, 105, 231, 350][j], 102, cols[j], mk[j], label, j == 3, 7.45)
    lin(407, 102, 422, 102, A, 0.78)
    text(426, 102, "Equal", 7.4, M)
    assert transitions == [[99, 23, 6, 34], [97, 19, 8, 38], [109, 7, 13, 33]]
    assert np.isclose(est("CVA.HE.C_peak_stride.change")[0], -100 * 17 / 162)
    assert np.isclose(est("CVA.HE.C_ags.change")[0], -100 * 11 / 162)
    checks.update(pairs=transitions, segments=162, people=34, point_total=486)
    save()


def draw4():
    start("4", 269)
    panel(3, 9, "a", "Participant medians", 8.65)
    panel(258, 9, "b", "Large-error rate", 8.65)
    sitelegend(356, 9)
    text(3, 25, "Foot reference", 7.35, M, True)
    mid(114, 25, "Stride − step", 7.45, M, True)
    rt(244, 25, "Steps/min [95% CI]", 7.45, M, True)
    mid(309, 25, "Stride − step", 7.45, M, True)
    rt(464, 25, "Percentage points [95% CI]", 7.45, M, True)
    hr(33)
    hr(116)
    for i, lab in enumerate(["Step median", "Stride median", "Elapsed rate", "Elapsed − step"]):
        yy = 47 + 27 * i + (3 if i == 3 else 0)
        text(3, yy, lab, 7.45, INK, i in (0, 2, 3))
        if i == 1 or i == 2:
            lin(3, yy - 13.5, 465, yy - 13.5, L, 0.6)
    for m, x0, x1, x2, lo, hi, labels1, pr in [
        ("typ", 63, 150, 244, -0.8, 0.8, [-0.8, -0.4, 0, 0.4, 0.8], 3),
        ("risk", 263, 364, 464, -8, 3, [-8, -6, -4, -2, 0, 2], 2),
    ]:
        x = X(x0, x1, lo, hi)
        xgrid(x, labels1, 34, 144, True, 151, 7.15)
        for j, ref in enumerate(["step", "stride", "elapsed", "switch"]):
            for i, site in enumerate(sites):
                z = extra(
                    "All."
                    + site
                    + "."
                    + ("switch." if ref == "switch" else ref + ".stride_step.")
                    + m
                )
                assert lo <= z[1] <= z[0] <= z[2] <= hi
                direct = (
                    paired[site]["shift" if m == "typ" else "rate_shift"]
                    if j == 3
                    else paired[site][ref]["paired" if m == "typ" else "paired_rate"]
                )
                assert np.allclose(z, direct, atol=1e-08)
                yy = 41 + 27 * j + (3 if j == 3 else 0) + 12 * i
                bar(x, yy, z, C[i], shape[i], i, 4.05, 2.5, 1.07)
                rt(x2, yy, ci(z, pr, True), 7.25, INK, j == 3)
        for k in sites:
            d1 = extra("All." + k + ".switch." + m)[0]
            t1 = extra("All." + k + ".elapsed.stride_step." + m)[0]
            t0 = extra("All." + k + ".step.stride_step." + m)[0]
            assert np.isclose(d1, t1 - t0)
            assert t0 < 0 < t1 if m == "typ" else max(t0, t1) < 0
    lin(252, 17, 252, 153, G, 0.6)
    hr(160)
    panel(3, 171, "c", "Estimator with smaller error by participant", 8.25)
    panel(258, 171, "d", "Paired within each segment first", 8.25)
    lin(252, 165, 252, 266, G, 0.6)
    names = ["Stride", "Tie", "Step"]
    text(3, 188, "Rows", 7.45, M, True)
    text(3, 199, "Step ref.", 7.25, M)
    for j, site in enumerate(sites):
        left = 47 + j * 101
        side = 30
        mid(left + 45, 186, ["Forehead", "Lower back"][j], 7.75, C[j], True)
        for k, lab in enumerate(names):
            mid(left + (k + 0.5) * side, 199, lab, 7.3, M)
            if not j:
                text(3, 215 + 16 * k, lab, 7.45, INK)
        v = paired[site]["direction_rows_step_columns_elapsed"]
        assert np.sum(v) == 183
        for r, row in enumerate(v):
            for k, val in enumerate(row):
                x = left + side * k
                y = 207 + r * 16
                reversal = abs(r - k) == 2
                box(
                    x + 0.4,
                    y + 0.4,
                    side - 0.8,
                    15.2,
                    "#DCEBF1" if reversal else "#EDF0F1" if r == k else BG,
                    1,
                    INK if reversal else "#C6CFD2",
                    0.89 if reversal else 0.43,
                )
                mid(x + side / 2, y + 8, val, 9.25 if reversal else 8.15, INK, reversal)
        checks[site + "_matrix"] = v
    mid(142, 263, "Columns use the elapsed reference", 7.25, M)
    x = X(318, 374, -0.8, 0.8)
    xgrid(x, [-0.8, 0, 0.8], 203, 251, True, 261, 7.2)
    text(258, 188, "Foot reference", 7.35, M, True)
    rt(464, 188, "Stride − step (steps/min) [95% CI]", 7.35, M, True)
    hr(197, 258, 465)
    for j, k in enumerate(["step", "elapsed"]):
        text(258, 213 + 27 * j, ["Step median", "Elapsed rate"][j], 7.38, INK, j == 1)
        for i, site in enumerate(sites):
            z = paired[site][k]["paired_segment_first"]
            used[site + "." + k + ".segment_first"] = z
            assert z[0] == 0 and min(z) >= -0.25 and (max(z) <= 0.25)
            yy = 207 + j * 27 + 12 * i
            bar(x, yy, z, C[i], shape[i], i, 4.05, 2.45)
            rt(464, yy, ci(z, 3), 7.23, INK)
    checks.update(
        segments=1860,
        people=183,
        intervals=len(used),
        shift=[extra("All." + k + ".switch.typ")[0] for k in sites],
    )
    save()


def draw3():
    start("3", 255)
    ex = js(dat / "example.json")
    tab = data("reference_reclassification")
    tab = tab[tab.tolerance == 5].set_index(["site", "algorithm", "cohort"])
    status = ["Within", "Outside"]
    fixed = ex["recorded_two_interval_cadence"]
    panel(3, 8, "a", "One forehead stride estimate", 8.6)
    text(174, 8, f(fixed, 2) + " steps/min", 8.6, B, True)
    rt(465, 8, str(ex["intervals"]) + " step intervals in " + f(ex["duration_s"], 2) + " s", 7.9, M)
    text(3, 24, "Foot reference", 7.55, M, True)
    rt(113, 24, "Steps/min", 7.55, M, True)
    mid(240, 24, "Within 5 steps/min of the estimate", 7.55, TE, True)
    rt(390, 24, "Error (steps/min)", 7.4, M, True)
    rt(465, 24, "Classification", 7.5, M, True)
    hr(31)
    x = X(126, 331, 107, 122)
    box(x(fixed - 5), 32, x(fixed + 5) - x(fixed - 5), 37, "#E0F1EC")
    for off in [-5, 5]:
        lin(x(fixed + off), 32, x(fixed + off), 69, TE, 0.85, DASH, 2)
    lin(x(fixed), 31.5, x(fixed), 69, B, 1.18, "-", 3)
    for j, (label, col, mk) in enumerate([("Step median", TE, "o"), ("Elapsed rate", CR, "^")]):
        ref = ex[["foot_step", "foot_elapsed"][j]]
        dev = abs(fixed - ref)
        assert abs(dev - ex[["ae_step", "ae_elapsed"][j]]) < 1e-10 and (dev <= 5) == (j == 0)
        y = 41.5 + j * 18
        text(3, y, label, 8.15, INK)
        rt(113, y, f(ref, 2), 8.3, INK, True)
        lin(x(ref), y, x(fixed), y, col, 1.5, "-", 4)
        pt(x(ref), y, col, mk, 5.1, False)
        pt(x(fixed), y, B, "s", 4.7, True, 10)
        rt(390, y, f(dev, 2), 8.4, INK, True)
        rt(465, y, status[j], 8.25, col, True)
    for v in [fixed - 5, fixed, fixed + 5]:
        mid(x(v), 76, f(v, 2), 7.45, B if v == fixed else M, v == fixed)
    hr(85)
    panel(3, 97, "b", "Forehead stride estimates", 8.4)
    text(3, 113, "Rows use the step median", 7.55, M)
    text(3, 124, "Columns use the elapsed rate", 7.55, M)
    text(3, 153, "Step", 7.25, M, True)
    text(3, 163, "reference", 7.25, M)
    for j, (label, cohort) in enumerate([("All", "All"), ("Stroke", "CVA")]):
        line = tab.loc["HE", "stride", cohort]
        mat = [[line.both_within, line.within_to_large], [line.large_to_within, line.both_large]]
        n = int(line.all_segments)
        k = int(line.changed)
        assert np.sum(mat) == n and mat[1][0] + mat[0][1] == k
        assert mat[1][0] + mat[1][1] == line.large_step_ref
        assert mat[0][1] + mat[1][1] == line.large_elapsed_ref
        checks[label + " counts"] = mat
        x0 = 42 + 86 * j
        mid(x0 + 40, 140, label + "  (n = " + format(n, ",") + ")", 7.45, INK, True)
        for i in range(2):
            mid(x0 + 20 + 40 * i, 157, status[i], 7.35, M, False)
            if not j:
                text(3, 176 + 21 * i, status[i], 7.65, INK)
            for h in range(2):
                xx = x0 + 40 * i
                yy = 165.5 + 21 * h
                c = CR if h == 0 and i == 1 else TE if h == 1 and i == 0 else INK
                fill = (
                    "#F8E7ED"
                    if h == 0 and i == 1
                    else "#DDF1EB"
                    if h == 1 and i == 0
                    else "#F2F4F5"
                )
                box(
                    xx + 0.6,
                    yy + 0.6,
                    38.8,
                    19.8,
                    fill,
                    1,
                    c if h != i else "#CED6DA",
                    0.86 if h != i else 0.45,
                )
                mid(xx + 20, yy + 10.5, format(int(mat[h][i]), ","), 9.6, c, h != i)
        mid(x0 + 40, 220, str(k) + " changed", 8, INK, True)
        mid(x0 + 40, 236, f(100 * k / n) + "%", 9.6, B, True)
    lin(216, 91, 216, 251, G, 0.64)
    panel(223, 97, "c", "Segments reclassified", 8.4)
    text(223, 113, "Group", 7.45, M, True)
    text(255, 113, "Estimate", 7.45, M, True)
    mid(349, 113, "Percent", 7.45, M, True)
    rt(465, 113, "% [95% CI]", 7.45, M, True)
    hr(120, 223, 465)
    xr = X(299, 397, 0, 30)
    for j, g in enumerate(["All", "CVA"]):
        pos = 132 + j * 60
        if j:
            hr(181, 223, 465)
        text(223, pos, "All" if j == 0 else "Stroke", 7.5, INK, True)
        for i, site in enumerate(sites):
            for h, alg in enumerate(["step", "stride"]):
                y = pos + (i * 2 + h) * 13.4
                label = ("HE" if i == 0 else "LB") + " " + alg
                text(255, y, label, 7.3, INK)
                row = tab.loc[site, alg, g]
                point = [float(row[k]) for k in ["segments_pct", "lo", "hi"]]
                assert abs(point[0] - 100 * row.changed / row.all_segments) < 1e-07
                used[site + "." + alg + "." + g] = point
                bar(xr, y, point, C[i], shape[i], i, 4.1, 2.45, 1.05)
                rt(465, y, ci(point, 1), 7.27, INK, False)
    xgrid(xr, [0, 10, 20, 30], 122, 239, False, 247, 7.3)
    checks.update(example=ex, participants=183, stroke_participants=34)
    save()


def draw5():
    start("5", 411)
    s = data("screen")
    sr = s.sr.to_numpy()
    ae = s.ae.to_numpy()
    finite = np.isfinite(sr)
    ok = ae <= 5
    keep = sr >= 0.7
    groups = [keep & ok, keep & ~ok, ~keep & ok, ~keep & ~ok]
    assert [int(x.sum()) for x in groups] == [1504, 24, 232, 100]
    assert (~finite).sum() == 10 and len(s) == 1860 and np.isfinite(ae).all()
    panel(3, 9, "a", "Error and step regularity", 8.5)
    rt(209, 9, "All 1,860 segments", 7.45, M)
    panel(220, 9, "b", "Coverage by cohort", 8.5)
    x = X(29, 181, -0.26, 1.04)
    y = LX(139, 38, 82)
    xna = 198
    assert ae.min() >= 0 and ae.max() < 82 and (np.nanmin(sr) >= -0.26) and (np.nanmax(sr) < 1.04)
    text(29, 24, "SR <0.7" + "  (322)", 7.25, M, True)
    rt(181, 24, "SR ≥0.7" + "  (1,528)", 7.25, TE, True)
    mid(xna, 24, "(10)", 7.25, M)
    for v in [0, 1, 2, 5, 10, 20, 40, 80]:
        for left_edge, r in [(29, 181), (189, 207)]:
            lin(
                left_edge,
                y(v),
                r,
                y(v),
                M if v == 5 else G,
                0.75 if v == 5 else 0.42,
                DASH if v == 5 else "-",
                1,
            )
        rt(25, y(v), v, 7.05, INK if v == 5 else M, v == 5)
    lin(x(0.7), 33, x(0.7), 139, INK, 0.88, DASH, 2)
    for v in [-0.2, 0, 0.2, 0.4, 0.7, 1]:
        lin(x(v), 139, x(v), 142, A, 0.52)
        mid(x(v), 148, ticks(v), 7.25, INK if v == 0.7 else M, v == 0.7)
    mid(xna, 148, "NA", 7.2, M)
    text(6, 89, "Absolute error (steps/min)", 7.6, INK, True, "center", 90)
    mid(110, 160, "Step regularity (SR)", 7.65, INK, True)
    xx = x(sr)
    na = ~finite
    xx[na] = xna + swarm(y(ae[na]), 4.1, 6)
    for j in [2, 0, 3, 1]:
        take = groups[j]
        ax.scatter(
            xx[take],
            y(ae[take]),
            s=[5, 13, 6.6, 11][j],
            marker="^" if j % 2 else "o",
            facecolor=[TE, CR, "#7F8B92", "none"][j],
            edgecolors=["none", BG, "none", CR][j],
            linewidths=[0, 0.24, 0, 0.6][j],
            alpha=[0.42, 1, 0.53, 0.88][j],
            zorder=4 if not j % 2 else 7,
        )
    lin(214, 4, 214, 164, G, 0.53)
    opts = [
        ("keep", "Retained", 256, 298, 319, M, "s", True),
        ("usable", "Usable", 328, 370, 391, TE, "o", False),
        ("none", "No result", 403, 443, 465, INK, "D", False),
    ]
    text(220, 37, "Cohort", 7.3, M, True)
    mid(323, 22, "Segments (%)", 7.45, INK, True)
    mid(433, 22, "People (%)", 7.45, INK, True)
    hr(29, 255, 394)
    hr(29, 401, 465)
    for key1, title, left_edge, r, num1, c, marker, hollow in opts:
        mid((left_edge + num1) / 2, 37, title, 7.38, c, True)
        xx = X(left_edge, r, 0, 100)
        xgrid(xx, [0, 50, 100], 45, 151, False, 160, 7.1)
        for j, g in enumerate(gr):
            yy = 50 + j * 11.7 + int(j == 8) * 4
            b = j in (4, 8)
            if key1 == "keep":
                text(220, yy, {"CVA": "Stroke", "All": "All"}.get(g, g), 7.35, INK, b)
                if j == 4:
                    box(219, yy - 5.3, 247, 10.6, "#F0F4F6", 0)
            z = est(g + ".HE.sr." + key1)
            bar(xx, yy, z, c, marker, hollow, 3.3, 1.8, 0.92)
            rt(num1, yy, f(z[0]), 7.1, c, b)
    hr(138.5, 220, 465)
    hr(170)
    panel(3, 181, "c", "After stroke", 8.4)
    states = data("stroke_screen").to_numpy(dtype=int)
    assert states.shape == (34, 4) and states.sum(0).tolist() == [59, 1, 57, 45]
    assert (states[:17, :2].sum(1) > 0).all() and (states[17:, :2].sum(1) == 0).all()

    def tile(u, v, j, w=7.3, h=4.45):
        fc = [TE, CR, "#B8C4CA", "#FFFFFF"][j]
        box(u, v, w, h, fc, 2, CR if j == 3 else "none", 0.43 if j == 3 else 0.0)
        if j in (1, 3):
            lin(u + 0.8, v + h - 0.5, u + w - 0.8, v + 0.5, BG if j == 1 else CR, 0.78, z=3)

    for i, tag in enumerate(["Retained ≤5", "Retained >5", "Excluded ≤5", "Excluded >5"]):
        u = 154 + i * 80
        tile(u, 178.4, i, 9, 5.35)
        text(u + 12, 181, tag, 7.3, INK)
    for j, row in enumerate(states):
        cnt = 0
        for k, n in enumerate(row):
            for _ in range(n):
                tile(155 + j % 17 * 8.66 + int(j >= 17) * 162, 243 - 5.28 * cnt, k)
                cnt += 1
        assert cnt <= 10
    for j, label in enumerate(["17 with a retained estimate", "17 with no retained estimate"]):
        u = 154 + j * 162
        lin(u, 251, u + 148, 251, TE if not j else M, 0.92)
        mid(u + 74, 261, label, 7.5, TE if not j else M, True)
    text(3, 197, "Within 5 steps/min", 7.6, INK, True)
    for j, (lab, den) in enumerate(zip(["Of retained segments", "Of all segments"], [60, 162])):
        yy = 211 + j * 31
        text(3, yy, lab, 7.25, M)
        rt(139, yy, "59 / " + str(den), 7.6, INK, True)
        box(3, yy + 7, 101, 5, "#E1E6E8")
        box(3, yy + 7, 101 * 59 / den, 5, TE, 4)
        rt(139, yy + 9.5, f(100 * 59 / den) + "%", 7.6, TE, True)
    lin(147, 191, 147, 267, G, 0.55)
    checks.update(
        segments=1860,
        missing_SR=10,
        retained=1528,
        retained_large=24,
        stroke_states=states.sum(0).tolist(),
        stroke_any=17,
        stroke_none=17,
    )
    hr(277)
    panel(3, 289, "d", "Stroke cohort by screening threshold", 8.55)
    rows = data("screening_fixed_rule")
    rows = rows[(rows.cohort == "CVA") & (rows.algorithm == "AGS")].set_index("SR")
    for j, (name, arr) in enumerate(
        [
            ("Segments", ["Within", "Outside", "Excluded"]),
            ("Visits", ["Any within", "All >5", "None"]),
        ]
    ):
        x0 = 3 + j * 239
        mid(x0 + 114, 307, name + "  (n = " + ("162" if j == 0 else "39") + ")", 8.3, INK, True)
        hr(315, x0, x0 + 222)
        text(x0, 325, "SR", 7.5, M, True)
        for k, (lab, c) in enumerate(zip(arr, [TE, CR, M])):
            rt(x0 + 126 + 48 * k, 325, lab, 7.25, c, True)
        for i, thr in enumerate(["all", "0.5", "0.7"]):
            y = 341 + i * 19
            row = rows.loc[thr]
            if j == 0:
                vals = [row.usable, row.large_in_retained, row.segments - row.retained]
            else:
                vals = [
                    row.visits - row.visits_none_within,
                    row.visits_none_within - row.visits_none,
                    row.visits_none,
                ]
            checks[name + "_" + thr] = list(map(int, vals))
            assert sum(vals) == [162, 39][j]
            text(x0, y, ["Off", "≥0.5", "≥0.7"][i], 7.7, INK, i == 2)
            if i == 2:
                box(x0 - 1, y - 8, 225, 16, "#F0F4F6", 0)
            a0 = x0 + 26
            for k, (v, col) in enumerate(zip(vals, [TE, CR, "#CBD2D6"])):
                wd = v * 67 / sum(vals)
                if wd > 0:
                    box(a0, y - 4.6, wd, 9.2, col, 2)
                    if k == 1 and wd > 1.2:
                        for z in np.arange(0, wd + 4, 3.75):
                            stx = max(z - 4, 0.0)
                            end = min(z, wd)
                            if stx < end:
                                lin(
                                    a0 + stx,
                                    y + 4.6 - 9.2 * (stx - z + 4) / 4,
                                    a0 + end,
                                    y + 4.6 - 9.2 * (end - z + 4) / 4,
                                    BG,
                                    0.65,
                                    "-",
                                    4,
                                )
                rt(x0 + 126 + 48 * k, y, str(int(v)), 8.2, [TE, CR, M][k], i == 2)
                a0 += wd
        lin(x0 + 26, 392, x0 + 93, 392, A, 0.55)
        for z in [0, 50, 100]:
            x0a = x0 + 26 + 67 * z / 100
            lin(x0a, 392, x0a, 395, A, 0.55)
            mid(x0a, 402, str(z) + "%", 7.1, M)
    lin(234, 300, 234, 407, G, 0.54)
    save()


def drawA1():
    start("A1", 202)
    panel(3, 8, "a", "Sensor sites")
    panel(116, 8, "b", "Filtered acceleration (m/s²)", 8.55)
    sitelegend(353, 8)
    lin(109, 2, 109, 199, G, 0.55)
    art = js(dat / "schematic.json")
    u = X(3, 102, 0, 200)
    v = X(25, 169, 129, 420)
    for j, pts in enumerate(art):
        vertices = []
        codes = []
        for p in pts:
            vertices.extend(((u(x0), v(y0)) for x0, y0 in zip(p[::2], p[1::2])))
            codes.extend([1 if not codes else 2] if len(p) == 2 else [4] * 3)
        fc = ("#BFC9CF" if j in [0, 1, 5] else "#E7ECEE") if j < 6 or j == 9 else "none"
        ax.add_patch(
            PathPatch(
                MPath(vertices, codes),
                facecolor=fc,
                edgecolor=INK if j in [6, 7] else BG if j == 8 else "#53626A",
                lw=1.45 if j in [6, 8] else 0.61,
                zorder=2,
                joinstyle="round",
            )
        )
    for row in [
        [(45, 399), (68, 348), (91, 284), (135, 339), (149, 404)],
        [(50, 283), (62, 253), (91, 210)],
    ]:
        pts = [(u(x0), v(y0)) for x0, y0 in row]
        ax.plot(*zip(*pts), color=A, lw=0.81, zorder=3)
        for xx, yy in pts:
            pt(xx, yy, A, "o", 2.8, True, 4, 0.68)
    lin(8, v(420), 103, v(420), A, 0.72)
    for xx, yy, tx, ty, c, m, label in [
        (132, 146, 93, 22, B, "o", "HE"),
        (76, 261, 15, 77, ORANGE, "s", "LB"),
        (52, 406, 11, 143, INK, "D", "RF"),
        (160, 406, 97, 143, INK, "D", "LF"),
    ]:
        lin(u(xx), v(yy), tx, ty + 5, c, 0.92, z=5)
        pt(u(xx), v(yy), BG, m, 6.7, False, 6, 0.5)
        pt(u(xx), v(yy), c, m, 5.3, label == "LB", 7, 1.15)
        mid(tx, ty, label, 7.9, c, True)
    mid(54, 181, "LF   Left foot", 7.5, M)
    mid(54, 193, "RF   Right foot", 7.5, M)
    t = ev.time.to_numpy()
    x = X(145, 462, -0.17, t[-1] + 0.17)
    assert list(ev.foot[:3]) == ["L", "R", "L"]
    for lt, rt1 in [(25, 108), (144, 177)]:
        box(x(-0.09), lt, x(t[2] + 0.11) - x(-0.09), rt1 - lt, "#E9F1F4", 0)
    for r in ev.itertuples():
        xv = x(r.time)
        lin(xv, 25, xv, 108, "#8A999F", 0.58, DASH)
        mid(xv, 19.5, r.foot, 7.4, INK, True)
    for j, site in enumerate(sites):
        sig = data("wave_" + site)
        y0 = 47 + j * 43
        text(115, y0, site, 7.55, C[j], True)
        lin(145, y0, 462, y0, A, 0.54)
        for value in [2, 0, -2]:
            rt(140, y0 - 6.55 * value, ticks(value), 7.12, M)
        yy = y0 - sig.a.to_numpy() * 6.55
        xx = x(sig.s.to_numpy())
        assert xx.min() > 145 and xx.max() < 462
        ax.plot(xx, yy, lw=1.02, c=C[j], zorder=4)
        pt(
            x(ev[site + "_time"].to_numpy()),
            y0 - 6.55 * ev[site + "_peak"].to_numpy(),
            C[j],
            shape[j],
            3.64,
            j,
            7,
            0.83,
        )
        assert np.allclose(
            np.round(1000 * (ev[site + "_time"].to_numpy() - t)), ev[site + "_ms"].to_numpy()
        )
    lin(145, 108, 462, 108, A, 0.56)
    for k in range(9):
        lin(x(k), 108, x(k), 111, A, 0.6)
        mid(x(k), 117, k, 7.2, M)
    rt(464, 117, "s", 7.25, M)
    panel(116, 132, "c", "Peak time − heel-strike time (ms)", 8.42)
    box(315, 128, 11, 7, "#E9F1F4", 3, A, 0.43)
    text(329, 132, "First triplet in Fig. A2", 7.35, M)
    y = X(177, 144, -26, 80)
    for v in [-20, 0, 40, 80]:
        lin(
            145,
            y(v),
            462,
            y(v),
            A if v == 0 else G,
            0.75 if v == 0 else 0.46,
            DASH if v == 0 else "-",
        )
        rt(140, y(v), ticks(v), 7.1, M)
    vals = ev[["HE_ms", "LB_ms"]].to_numpy()
    for i, xx in enumerate(x(t)):
        lin(xx, y(vals[i, 0]), xx, y(vals[i, 1]), "#9DABB0", 0.72, z=3)
        for j in range(2):
            pt(xx, y(vals[i, j]), C[j], shape[j], 3.45, j, 7, 0.88)
    for k in range(9):
        lin(x(k), 178, x(k), 181, A, 0.5)
        mid(x(k), 186, k, 7.15, M)
    mid(301, 196, "Time from the first heel strike (s)", 7.55, INK, True)
    checks.update(
        heel_strikes=len(t), matched_peaks=len(t) * 2, event_pair_ms=vals.tolist(), sample_Hz=100
    )
    save()


def drawA2():
    start("A2", 239)
    panel(3, 8, "a", "First triplet at the forehead", 8.45)
    panel(189, 8, "b", "Timing difference D (ms)", 8.45)
    sitelegend(353, 8)
    e = ev.HE_ms.to_numpy()
    for i, x0 in enumerate([23, 89, 155]):
        mid(x0, 21, ["Left", "Right", "Left"][i], 7.35, M)
        mid(x0, 33, f(e[i], 0, True) + " ms", 7.85, B, True)
        lin(x0, 42, x0, 79, G, 0.78, DASH)
        pt(x0, 42, B, "o", 3.5)
    for left_edge, r, yy, label in [
        (23, 89, 50, "0 ms"),
        (89, 155, 50, "50 ms"),
        (23, 155, 73, "50 ms"),
    ]:
        lin(left_edge, yy, r, yy, INK, 0.87, z=4)
        for z in [left_edge, r]:
            lin(z, yy - 2.8, z, yy + 2.8, INK, 0.8, z=3)
        box((left_edge + r) / 2 - 14, yy - 4.6, 28, 9.2, BG, 5)
        mid((left_edge + r) / 2, yy, label, 7.65, INK, True)
    mid(89, 60, "Absolute step errors", 7.3, M)
    mid(89, 83, "Absolute stride error", 7.3, M)
    mid(89, 97, "D = 50 − (0 + 50)/2 = +25 ms", 8.1, INK, True)
    lin(181, 3, 181, 103, G, 0.55)
    y = X(78, 18, -70, 30)
    x = X(216, 452, 1, 13)
    box(207, 17, 18, 62, "#E9F1F4", 0)
    for k in [-60, -40, -20, 0, 20]:
        lin(207, y(k), 465, y(k), A if not k else G, 0.8 if not k else 0.45)
        rt(203, y(k), ticks(k), 7.16, M, k == 0)
    for j, k in enumerate(sites):
        z = ev[k + "_ms"].to_numpy()
        dv = np.abs(z[2:] - z[:-2]) - 0.5 * (abs(np.diff(z))[:-1] + abs(np.diff(z))[1:])
        assert len(dv) == 13 and dv.min() >= -70 and (dv.max() <= 30)
        assert j or dv[0] == 25
        for i, v in enumerate(dv):
            xx = x(i + 1) + (-2.4 if not j else 2.4)
            lin(xx, y(0), xx, y(v), C[j], 0.89, z=4)
            pt(xx, y(v), C[j], shape[j], 3.6, j, 6, 0.82)
            if j == 0:
                mid(x(i + 1), 86, i + 1, 7.1, M)
    mid(334, 98, "First heel strike in each triplet", 7.45, M)
    hr(108)
    panel(3, 119, "c", "Timing errors", 8.4)
    panel(132, 119, "d", "Participant D (ms)", 8.35)
    panel(278, 119, "e", "Median D (ms) [95% CI]", 8.35)
    p = data("local_common")
    assert p.shape == (32, 6) and p.notna().all().all()
    xt = X(29, 113, 0, 140)
    yt = X(212, 128, 0, 140)
    for z in [0, 70, 140]:
        lin(xt(z), 128, xt(z), 212, G, 0.48)
        lin(29, yt(z), 113, yt(z), G, 0.48)
        mid(xt(z), 220, z, 7.05, M)
        rt(25, yt(z), z, 7.05, M)
    lin(29, 212, 113, 128, A, 0.69)
    text(5.8, 171, "Stride (ms)", 7.4, INK, True, "center", 90)
    mid(71, 231, "Step (ms)", 7.4, INK, True)
    x = X(155, 267, 1, 32)
    y = X(212, 128, -120, 30)
    for z in [-120, -90, -60, -30, 0, 30]:
        lin(
            152, y(z), 270, y(z), A if not z else G, 0.72 if not z else 0.48, DASH if not z else "-"
        )
        rt(148, y(z), ticks(z), 7.05, M)
    for idx in [1, 8, 16, 24, 32]:
        mid(x(idx), 220, idx, 7.05, M)
    mid(211, 231, "Rank by forehead D", 7.4, INK, True)
    for k, v in p.iterrows():
        lin(x(k + 1), y(v.delta_HE), x(k + 1), y(v.delta_LB), "#94A0A7", 0.64, z=3)
    for j, site in enumerate(sites):
        xx = p["step_" + site].to_numpy()
        yy = p["stride_" + site].to_numpy()
        dv = p["delta_" + site].to_numpy()
        assert (
            min(xx.min(), yy.min()) >= 0
            and max(xx.max(), yy.max()) <= 140
            and (dv.min() >= -120)
            and (dv.max() <= 30)
        )
        ax.scatter(
            xt(xx),
            yt(yy),
            s=10.6,
            fc="none" if j else C[j],
            ec=C[j],
            marker=shape[j],
            lw=0.62 if j else 0,
            alpha=0.82,
            zorder=5,
        )
        pt(x(np.arange(1, 33)), y(dv), C[j], shape[j], 2.55, j, 6, 0.63)
    xx = X(296, 364, -22, 2)
    xgrid(xx, [-20, -10, 0], 146, 169, True, 220, 7.1)
    xgrid(xx, [-20, -10, 0], 187, 210, True, 220, 7.1, skip=[-20, -10, 0])
    for i, (k, total, label) in enumerate(
        [("common", 1314, "All triplets"), ("nonoverlap", 511, "Disjoint triplets")]
    ):
        z0 = data("local_" + k)
        y0 = 136 + 41 * i
        text(279, y0, label + "  (n = " + format(total, ",") + ")", 7.45, INK, True)
        for j, site in enumerate(sites):
            yy = y0 + 14 + 13 * j
            r = est(site + "." + k + ".delta")
            text(279, yy, site, 7.15, C[j], True)
            assert np.isclose(z0["delta_" + site].median(), r[0])
            bar(xx, yy, r, C[j], shape[j], j, 3.9)
            rt(465, yy, ci(r, 2), 7.12, INK)
    mid(373, 231, "125 segments from 32 participants", 7.2, M)
    checks.update(
        participants=32,
        segments=125,
        triplets=1314,
        disjoint=511,
        participant_values=p.size,
        example_triplets=13,
    )
    save()


def drawA3():
    start("A3", 285)
    panel(3, 9, "a", "Forehead acceleration (m/s²)", 8.6)
    keymark(243, 9, B, "o", "Recorded")
    keymark(312, 9, M, "o", "Simulated", True)
    lin(379, 9, 394, 9, A, 0.75, DASH)
    text(398, 9, "Heel strike", 7.45, M)
    xt = X(85, 462, 0, 2)
    for ts in ev.time.to_numpy()[:4]:
        lin(xt(ts), 18, xt(ts), 120, A, 0.63, DASH)
        mid(xt(ts), 127, f(ts, 2) + " s", 7.2, M)
    counts = []
    for j, hz in enumerate([100, 50, 25, 20]):
        row = data("sampling_" + str(hz))
        mt = row.s.to_numpy()
        yy = 32 + j * 25
        assert len(row) == 2 * hz and row.a.notna().all()
        assert mt.min() >= -1e-09 and mt.max() <= 2 and np.allclose(np.diff(mt), 1 / hz)
        text(3, yy, str(hz) + " Hz", 7.9, B if not j else INK, True)
        rt(62, yy, "n = " + str(len(row)), 7.2, M)
        lin(74, yy - 6.5, 74, yy + 6.5, INK, 1.06)
        lin(85, yy, 462, yy, G, 0.5)
        xx, yp = (xt(mt), yy - 6.5 * row.a.to_numpy())
        col = B if j == 0 else M
        ax.plot(xx, yp, lw=0.68, c=col, zorder=3)
        pt(xx, yp, col, "o", [1.33, 1.78, 2.36, 2.85][j], j > 0, 6, 0.63)
        counts.append(len(row))
    hr(137)
    panel(3, 148, "b", "Composite failures (%)", 8.4)
    panel(187, 148, "c", "Paired change from 100 Hz (percentage points)", 8.5)
    lin(181, 142, 181, 282, G, 0.6)
    labs = ["Step", "Stride", "AGS"]
    colors = [INK, "#465A66", "#6B4382"]
    markers = ["o", "D", "^"]
    empty = [False, True, False]
    methods = ["C_peak", "C_stride", "C_ags"]

    def method(x, y, n):
        pt(x, y, colors[n], markers[n], 3.75, empty[n])
        text(x + 6, y, labs[n], 7.45, colors[n], True)

    for j in range(3):
        method(9 + j * 56, 164, j)
    for i in range(5):
        k = i * 5
        y = X(257, 178, 0, 21)(k)
        lin(22, y, 175, y, G, 0.52)
        rt(18, y, k, 7.15, M)
    ys = X(257, 178, 0, 21)
    xl = X(36, 159, 0, 3)
    for i, hz in enumerate([100, 50, 25, 20]):
        x = xl(i)
        mid(x, 266, str(hz), 7.45, M, i in [0, 3])
        for j, method1 in enumerate(methods):
            name = (
                f"fs{hz}.{method1}.abs"
                if i
                else "HE." + ["C_peak", "C_peak_stride", "C_ags"][j] + ".R_step.failure"
            )
            r = est(name)
            assert r[1] >= 0 and r[2] <= 21
            v, lo, hi = r
            pos = x + (j - 1) * 8
            lin(pos, ys(lo), pos, ys(hi), colors[j], 1.0, z=5)
            for e in [lo, hi]:
                lin(pos - 2.2, ys(e), pos + 2.2, ys(e), colors[j], 0.73, z=6)
            pt(pos, ys(v), colors[j], markers[j], 4.1, empty[j], 7, 0.78)
    mid(97, 278, "Sampling condition (Hz)", 7.55, INK, True)
    conditions = ["fs50", "fs25", "fs20", "noise1.0", "lsb0.5", "range1.5", "lowpower25Hz+8bit4g"]
    labels2 = [
        "50 Hz",
        "25 Hz",
        "20 Hz",
        "Noise, 1.0 m/s²",
        "Quantize, 0.5 m/s²",
        "Clip at ±1.5 g",
        "25 Hz, 8 bit, ±4 g",
    ]
    text(187, 164, "Simulation", 7.3, M, True)
    hr(171, 186, 465)
    hr(210, 186, 465)
    for i, t in enumerate(labels2):
        text(187, 178 + i * 12.6 + (5 if i >= 3 else 0), t, 7.22, INK, i == 2)
    for j, m in enumerate(methods):
        x0 = 260 + 69 * j
        method(x0 + 13, 164, j)
        x = X(x0, x0 + 37.5, -1.0, 9.3)
        xgrid(x, [0, 4, 8], 173, 264, True, 276, 7.1)
        for i, k in enumerate(conditions):
            y = 178 + i * 12.6 + (5 if i >= 3 else 0)
            z = est(k + "." + m)
            assert z[1] >= -1 and z[2] <= 9.3
            bar(x, y, z, colors[j], markers[j], empty[j], 3.32, 1.84, 0.91)
            rt(x0 + 65.5, y, f(z[0], 2, True), 7.15, INK, i == 2)
    checks.update(
        recorded_rate=100,
        sample_counts=counts,
        segments=1860,
        conditions=len(conditions),
        intervals=len(used),
        step_20Hz=est("fs20.C_peak")[0],
    )
    save()


def drawS1():
    start("S1", 189)
    df = data("agreement")
    cv = df.stroke.to_numpy() == 1
    assert len(df) == 1860 and cv.sum() == 162
    vio = "#704780"
    grey = "#657B88"
    keymark(6, 8, grey, "o", "Other cohorts")
    keymark(79, 8, vio, "^", "Stroke", True)
    lin(128, 8, 146, 8, INK, 1.05)
    text(150, 8, "Mean", 7.38, M)
    lin(185, 8, 203, 8, INK, 0.81, DASH)
    text(207, 8, "95% limits of agreement", 7.38, M)
    lin(337, 8, 355, 8, INK, 1.05)
    lin(389, 8, 409, 8, "#465A66", 1.05, DASH)
    pt(346, 8, INK, "o", 3.65)
    text(359, 8, "Step", 7.5, INK)
    pt(399, 8, "#465A66", "D", 3.7, True)
    text(413, 8, "Stride", 7.5, INK)
    text(6, 94, "Forehead − lower back (steps/min)", 7.45, INK, True, "center", 90)
    y = X(155, 35, -60, 50)
    curves = []
    for j, method in enumerate(["step", "stride"]):
        left_edge = 30 + 154 * j
        r = left_edge + 119
        x = X(left_edge, r, 60, 160)
        xx = df[method + "_mean"].to_numpy()
        yy = df[method + "_diff"].to_numpy()
        assert 60 < xx.min() and xx.max() < 160 and (yy.min() > -60) and (yy.max() < 50)
        ms = {z: extra("All." + method + ".site." + z)[0] for z in ["mean", "lol", "upl", "gt5"]}
        assert np.isclose(ms["mean"], yy.mean()) and np.isclose(
            ms["gt5"], 100 * (np.abs(yy) > 5).mean()
        )
        num = int((np.abs(yy) > 5).sum())
        panel(left_edge - 1, 23, chr(97 + j), ["Step median", "Stride median"][j], 8.55)
        rt(r + 24, 23, "n = 1,860", 7.2, M)
        for v in [-60, -40, -20, 0, 20, 40]:
            lin(left_edge, y(v), r, y(v), G, 0.48)
            if not j:
                rt(left_edge - 5, y(v), ticks(v), 7.2, M)
        lin(left_edge, 35, left_edge, 155, A, 0.6)
        lin(left_edge, 155, r, 155, A, 0.6)
        for v in [60, 85, 110, 135, 160]:
            lin(x(v), 155, x(v), 158, A, 0.54)
            mid(x(v), 164, v, 7.25, M)
        ax.scatter(x(xx[~cv]), y(yy[~cv]), s=4.85, fc=grey, alpha=0.29, ec="none", zorder=3)
        ax.scatter(
            x(xx[cv]),
            y(yy[cv]),
            s=12.6,
            fc="none",
            ec=vio,
            lw=0.6,
            alpha=0.87,
            marker="^",
            zorder=4,
        )
        for tag in ["upl", "mean", "lol"]:
            v = ms[tag]
            ism = tag == "mean"
            lin(left_edge, y(v), r, y(v), INK, 1.03 if ism else 0.78, "-" if ism else DASH, 6)
            text(r + 2.8, y(v), f(v, 2, True), 7.2, INK, ism)
        vals = np.abs(yy)
        vals[np.abs(vals - 5) < 1e-09] = 5
        vals[vals < 1e-09] = 0
        assert int((vals > 5).sum()) == num
        curves.append(vals)
        checks[method] = dict(
            segments=len(xx),
            stroke=int(cv.sum()),
            above5=num,
            min=float(yy.min()),
            max=float(yy.max()),
            statistics=ms,
        )
    mid(166, 181, "Mean of forehead and lower back estimates (steps/min)", 7.65, INK, True)
    panel(335, 23, "c", "Segments above t (%)", 8.25)
    x = LX(354, 459, 60)
    yp = X(155, 35, 0, 100)
    for v in [0, 25, 50, 75, 100]:
        rt(350, yp(v), v, 7.25, M)
        lin(354, yp(v), 459, yp(v), G, 0.52)
    for v in [0, 1, 5, 20, 60]:
        lin(x(v), 155, x(v), 158, M, 0.58)
        mid(x(v), 164, v, 7.2, M, v == 5)
    lin(354, 35, 354, 155, A, 0.62)
    lin(354, 155, 459, 155, A, 0.62)
    lin(x(5), 35, x(5), 155, A, 0.74, DASH)
    for i, vals in enumerate(curves):
        positions = np.unique(np.r_[0, vals, 5, 60])
        s = 100 * (1 - np.searchsorted(np.sort(vals), positions, side="right") / len(vals))
        c = [INK, "#465A66"][i]
        m = ["o", "D"][i]
        ax.step(
            x(positions),
            yp(s),
            where="post",
            c=c,
            ls="-" if not i else (0, (3, 2)),
            lw=1.06,
            zorder=4,
        )
        n = int((vals > 5).sum())
        p = 100 * n / len(vals)
        pt(x(5), yp(p), c, m, 3.0, i, 7, 0.73)
        lin(406, 65 + 13 * i, 420, 65 + 13 * i, c, 1.02, "-" if not i else DASH)
        pt(413, 65 + 13 * i, c, m, 3.7, i, 7, 0.8)
        rt(465, 65 + 13 * i, str(n) + "  (" + f(p) + "%)", 7.3, INK, True)
    mid(433, 51, "At t = 5", 7.4, INK, True)
    mid(404, 181, "Cutoff t (steps/min)", 7.45, INK, True)
    save()


funcs = {
    "2": draw2,
    "S2": drawS2,
    "4": draw4,
    "A1": drawA1,
    "A2": drawA2,
    "A3": drawA3,
    "S1": drawS1,
    "3": draw3,
    "5": draw5,
}
with mpl.rc_context(
    {
        "font.family": font,
        "font.size": 7.6,
        "font.weight": "normal",
        "svg.hashsalt": "jbme-reference-redraw-dec27",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "path.simplify": False,
        "axes.unicode_minus": True,
        "savefig.bbox": None,
        "agg.path.chunksize": 0,
    }
):
    for k in a.ids:
        with mpl.rc_context(
            {
                "svg.hashsalt": "jbme-the-same-estimate-1228"
                if k in ["3", "5"]
                else "jbme-reference-redraw-dec27"
            }
        ):
            funcs[k]()
(d / "input_hashes.json").write_text(json.dumps(inputs, indent=2, ensure_ascii=False), "utf8")
