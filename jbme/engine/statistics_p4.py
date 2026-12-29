"""Participant bootstrap and comparisons for both reference definitions."""

import hashlib
import json
import os
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from waveforms import cache

out = Path(os.environ["JBME_CORE"])
out.mkdir(exist_ok=True)


def H(i):
    return hashlib.sha256(
        json.dumps(["voisard", "participant", str(i)], separators=(",", ":")).encode()
    ).hexdigest()


def matrix(n, B, seed, k):
    return np.random.default_rng([seed, k]).integers(0, n, (B, n), dtype=np.uint32)


K = ["participant", "cohort", "trial", "segment"]
cl = pd.read_csv(cache / "clinical.csv")
x = cl[cl.split == "test"].copy()
dev = cl[cl.split == "dev"]
traces = json.loads((cache / "trace.json").read_text())
assert len(traces) == len(x)
for i, record in zip(x.index, traces):
    trial, segment, site, t, feet, base, guided, vga = record
    assert (trial, segment, site) == tuple(x.loc[i, ["trial", "segment", "loc"]])
    x.loc[i, "vga"] = pd.to_numeric(vga, errors="coerce")
    p = base[0]
    cost = np.rint(100 * abs(np.subtract.outer(t, p))).astype(int)
    u, v = linear_sum_assignment(np.where(cost <= 15, cost, 1000000.0))
    tp = (cost[u, v] <= 15).sum()
    x.loc[i, ["n_fp", "prec", "rec"]] = [len(p) - tp, tp / len(p) if p else np.nan, tp / len(t)]
assert not set(dev.participant) & set(x.participant)
assert len(dev) == 1684 and dev.participant.nunique() == 77
assert not x.duplicated(K + ["loc"]).any()


def align(d):
    w = d.set_index(K).sort_index()
    assert w.index.is_unique and w.index.equals(h.index)
    return w.reset_index()


h = x[x["loc"] == "HE"].set_index(K).sort_index()
a, b = [align(x[x["loc"] == i]) for i in ["HE", "LB"]]
assert len(a) == 1860 and a.participant.nunique() == 183 and a.trial.nunique() == 930
assert (
    a.R_step.equals(b.R_step)
    and a.R_stride.equals(b.R_stride)
    and a.ref_suspect.equals(b.ref_suspect)
)
vga = a.vga
assert vga.isna().sum() == 42 and (vga >= 3).sum() == 174
mg = pd.read_csv(cache / "ionescu.csv")
for data, site in [(a, "HE"), (b, "LB")]:
    mm = data[["trial", "segment"]].merge(
        mg[mg["loc"] == site], on=["trial", "segment"], validate="1:1"
    )
    assert len(mm) == 1860
    for k in ["Ionescu_step", "Ionescu_stride"]:
        data[k] = mm[k]
params = json.loads(Path(__file__).with_name("draws.json").read_text())
plan = params["generator"]
hashes = {r["scope"]: r for r in params["rows"]}
frames = {"overall_test": sorted(map(H, a.participant.unique()))}
for g, group in a.groupby("cohort"):
    frames["cohort_" + g] = sorted(map(H, group.participant.unique()))


def digest(x):
    return hashlib.sha256(x).hexdigest()


draw = {}
ids = {}
for name, frame in frames.items():
    n = len(frame)
    dd = matrix(n, 10000, 20261221, plan["scopes"][name])
    assert digest(dd.tobytes()) == hashes[name]["draws_sha256"]
    assert digest(("\n".join(frame) + "\n").encode()) == hashes[name]["frame_sha256"]
    label = name.replace("cohort_", "").replace("overall_test", "All")
    draw[label] = dd
    ids[label] = frame
assert sorted(H(i) for i in a.participant.unique()) == ids["All"]
pid = a.participant.map(H)


def person(v, g="All", how="sum"):
    return pd.Series(np.asarray(v)).groupby(pid).agg(how).reindex(ids[g]).to_numpy(float)


R = {}


def save(key, val, reps, num=None, den=None):
    assert key not in R and np.isfinite(val), key
    good = reps[np.isfinite(reps)]
    lo, hi = np.quantile(good, [0.025, 0.975])
    R[key] = [float(val), float(lo), float(hi), int(10000 - len(good)), num, den]


def pct(key, num, den, g="All"):
    u, w = person(num, g), person(den, g)
    m = draw[g]
    r = w[m].sum(1)
    save(
        key,
        100 * u.sum() / w.sum(),
        np.divide(100 * u[m].sum(1), r, where=r > 0, out=np.full(len(r), np.nan)),
        int(u.sum()),
        int(w.sum()),
    )


def med(key, v, g="All", direct=False):
    y = v if direct else person(v, g, "median")
    z = y[draw[g]]
    z = z[~np.isnan(z).all(1)]
    save(
        key,
        np.nanmedian(y),
        np.nanmedian(z, axis=1) if np.isnan(y).any() else np.median(z, axis=1),
        None,
        int(np.isfinite(y).sum()),
    )


def ba(key, e):
    # Sufficient statistics of independent participant copies, with repeat multiplicities.
    n = person(e.notna())
    s = person(e)
    sq = person(e**2)
    assert min(n) > 0

    def fit(m):
        N = n[m].sum(1)
        S = s[m].sum(1)
        Q = sq[m].sum(1)
        k = m.shape[1]
        z = (s * s / n)[m].sum(1)
        W = (Q - z) / (N - k)
        B = (z - S * S / N) / (k - 1)
        f = (N * N - (n * n)[m].sum(1)) / ((k - 1) * N)
        half = 1.96 * np.sqrt(W + np.maximum(0, (B - W) / f))
        return S / N, S / N - half, S / N + half

    for field, p, r in zip(
        ["bias", "lower", "upper"], fit(np.arange(len(n))[None, :]), fit(draw["All"])
    ):
        save(key + "." + field, p[0], r)


alln = np.ones(len(a), int)


def fail(d, k="C_peak", ref="R_step"):
    return (~(d[k] - d[ref]).abs().le(5 + 1e-9)).astype(int)


def rate(key, e, den=alln, g="All"):
    large = (e.abs() > 5 + 1e-9).astype(int)
    missing = e.isna().astype(int)
    pct(key + ".large", large * den, den, g)
    pct(key + ".failure", (large + missing) * den, den, g)
    pct(key + ".conditional", large * den, (1 - missing) * den, g)
    pct(key + ".missing", missing * den, den, g)
    med(key + ".mae", e.abs().where(den.astype(bool)), g)


methods = [
    "C_peak",
    "C_peak_stride",
    "C_g_step",
    "C_g_stride",
    "C_ac",
    "C_ags",
    "Ionescu_step",
    "Ionescu_stride",
]
for d, s in [(a, "HE"), (b, "LB")]:
    for k in methods + (["A0g"] if s == "HE" else []):
        assert not np.isinf(d[k]).any()
        for ref in ["R_step", "R_stride"]:
            rate(s + "." + k + "." + ref, d[k] - d[ref])
        ba(s + "." + k, d[k] - d.R_step)
    for k, base in [
        ("C_peak_stride", "C_peak"),
        ("C_ags", "C_peak"),
        ("C_ags", "C_peak_stride"),
        ("C_ags", "C_g_stride"),
        ("C_g_stride", "C_peak_stride"),
        ("Ionescu_stride", "Ionescu_step"),
    ]:
        for ref in ["R_step", "R_stride"]:
            key = s + "." + k + "-" + base + "." + ref
            pct(key, fail(d, k, ref) - fail(d, base, ref), alln)
            assert d[[k, base]].notna().all().all()
            med(
                key + ".mae",
                person(abs(d[k] - d[ref]), how="median")
                - person(abs(d[base] - d[ref]), how="median"),
                direct=True,
            )
    for g in draw:
        for k in ["C_peak", "C_ags"]:
            pct(g + "." + s + "." + k, fail(d, k), alln, g)
            med(g + "." + s + "." + k + ".mae", abs(d[k] - d.R_step), g)
        assert set(pid[a.cohort == g]) == set(ids[g]) or g == "All"
    for g, mask in (
        [(g, alln) for g in draw]
        + [("V" + str(j), ((vga == j) if j < 3 else (vga >= 3)).astype(int)) for j in range(4)]
        + [("NA", vga.isna().astype(int))]
    ):
        key = g + "." + s + ".sr."
        grp = g if g in draw else "All"
        keep = (d.sr >= 0.7).astype(int)
        bad = fail(d, "C_ags")
        for label, num, den in [
            ("keep", keep, alln),
            ("risk", keep * bad, keep),
            ("rejected", (1 - keep), alln),
            ("lostgood", (1 - keep) * (1 - bad), 1 - bad),
            ("usable", keep * (1 - bad), alln),
            ("noSR", d.sr.isna(), alln),
        ]:
            pct(key + label, num * mask, den * mask, grp)
        u = (person(mask, grp) > 0).astype(int)
        v = u * (person(mask * keep, grp) == 0)
        m = draw[grp]
        r = u[m].sum(1)
        save(
            key + "none",
            100 * v.sum() / u.sum(),
            np.divide(100 * v[m].sum(1), r, where=r > 0, out=np.full(len(r), np.nan)),
            int(v.sum()),
            int(u.sum()),
        )
for g in draw:
    for k in ["C_peak", "C_ags"]:
        pct(g + ".site." + k, fail(a, k) - fail(b, k), alln, g)
        med(
            g + ".site." + k + ".mae",
            person(abs(a[k] - a.R_step), g, "median") - person(abs(b[k] - b.R_step), g, "median"),
            g,
            True,
        )
pct("interaction", fail(a, "C_peak_stride") - fail(a) - fail(b, "C_peak_stride") + fail(b), alln)
unflag = (~a.ref_suspect).astype(int)
pct("unflag.site", (fail(a) - fail(b)) * unflag, unflag)
for s, d in [("HE", a), ("LB", b)]:
    pct("unflag." + s, fail(d) * unflag, unflag)
b1 = a.copy()
b1["C_ref"] = a.R_step
for k in ["B1_C", "B1_ags"]:
    rate(k, b1[k] - b1.C_ref)
du = pd.read_csv(cache / "duo.csv")
assert not du.duplicated(["sub", "cond", "pass"]).any() and du["sub"].nunique() == 16
draw["DUO"] = matrix(16, 10000, 20261221, 9)
for k in ["B0_peak", "B0_ags", "B1_peak", "B1_ags"]:
    med("duo." + k, (du[k] - du.C_ref).abs().groupby(du["sub"]).median().to_numpy(), "DUO", True)
cond = pd.read_csv(cache / "sim.csv", dtype={"level": str}).merge(
    a[K], on=["trial", "segment"], validate="m:1"
)
base = a.rename(columns={"C_peak_stride": "C_stride"})
for kind, level in [
    ("fs", "50"),
    ("fs", "25"),
    ("fs", "20"),
    ("noise", "1.0"),
    ("lsb", "0.5"),
    ("range", "1.5"),
    ("lowpower", "25Hz+8bit4g"),
]:
    z = align(cond[(cond.pert == kind) & (cond.level == level)])
    assert np.allclose(base.R_step, z.R_step)
    for k, j in zip(
        ["C_peak", "C_stride", "C_ags", "C_ac"], ["C_peak", "C_peak_stride", "C_ags", "C_ac"]
    ):
        assert np.array_equal(fail(base, k), fail(a, j))
        pct(kind + level + "." + k, fail(z, k) - fail(base, k), alln)
        pct(kind + level + "." + k + ".abs", fail(z, k), alln)


def export():
    pd.DataFrame.from_dict(
        R,
        orient="index",
        columns=["estimate", "lo", "hi", "invalid_draws", "numerator", "denominator"],
    ).rename_axis("id").to_csv(out / "estimates.csv", float_format="%.12g")


export()
print(len(R), "estimates", flush=True)
# Mechanism: require chronological one-to-one alignment, both masks and alternating feet.
ix = {tuple(v): i for i, v in enumerate(a[K].values)}
streams = {}
flow = defaultdict(set)
seen = set()
for (_, row), record in zip(x.iterrows(), traces):
    trial, segment, site, t, feet, base, guided, vga_unused = record
    i = ix[tuple(row[K])]
    assert (site, i) not in seen
    seen.add((site, i))
    t = np.array(t)
    side = np.array(feet)
    assert np.isclose(60 / np.median(np.diff(t)), row.R_step)
    for branch, data in [("base", base), ("guided", guided)]:
        p = np.array(data[0])
        assert np.all(np.diff(p) > 0)
        full = len(p) == len(t) and (np.rint(100 * np.abs(p - t)) <= 15).all()
        if branch == "base":
            assert full == (row.n_fp == 0 and row.n_c == row.n_ref)
        stages = [
            True,
            not row.ref_suspect,
            full,
            len(t) >= 4 and np.all(np.diff(t) > 0) and np.all(side[:-1] != side[1:]),
            all(data[1]),
            all(data[2]),
        ]
        for j, ok in enumerate(stages):
            if not ok:
                break
            flow[site, branch, j].add(i)
        if all(stages):
            streams[site, branch, i] = (p, t, side)
            assert np.isclose(
                120 / np.median(p[2:] - p[:-2]),
                row.C_peak_stride if branch == "base" else row.C_g_stride,
            )
assert len(seen) == 3720


def status(label, ss):
    return dict(
        group=label,
        segments=len(ss),
        people=pid.iloc[sorted(ss)].nunique(),
        stroke_segments=int((a.cohort.iloc[sorted(ss)] == "CVA").sum()),
        severe_segments=int((vga.iloc[sorted(ss)] >= 3).sum()),
    )


audit = [status(".".join(map(str, k)), v) for k, v in sorted(flow.items())]
both = flow["HE", "base", 5] & flow["LB", "base", 5]
joint = both & flow["HE", "guided", 5] & flow["LB", "guided", 5]
window = {i for i in both if len(streams["HE", "base", i][0]) >= 10}
for label, ss in [("both", both), ("joint", joint), ("window", window)]:
    audit.append(status(label, ss))
pd.DataFrame(audit).to_csv(out / "flow.csv", index=False)
print(audit[-3:])


def cad(q):
    return np.array(
        [
            60 / np.median(np.diff(q)),
            120 / np.median(q[2:] - q[:-2]),
            60 * (len(q) - 1) / (q[-1] - q[0]),
        ]
    )


def summary(key, y):
    vals = np.full(len(a), np.nan)
    for i, v in y.items():
        vals[i] = v
    med(key, vals)


for site, d in [("HE", a), ("LB", b)]:
    data = defaultdict(dict)
    for i in sorted(both):
        p, t, feet = streams[site, "base", i]
        assert np.array_equal(t, streams["HE", "base", i][1])
        u = p - t
        one = np.diff(u)
        two = u[2:] - u[:-2]
        assert np.allclose(two, np.diff(p, 2) * 0 + p[2:] - p[:-2] - (t[2:] - t[:-2]))
        data["step_ms"][i] = 1000 * np.median(abs(one))
        data["stride_ms"][i] = 1000 * np.median(abs(two))
        data["delta_ms"][i] = data["stride_ms"][i] - data["step_ms"][i]
        data["LR_ms"][i] = 1000 * (np.median(u[feet == "left"]) - np.median(u[feet == "right"]))
        data["absLR_ms"][i] = abs(data["LR_ms"][i])
        for j, y in enumerate(cad(p)):
            for k, truth in enumerate(cad(t)):
                data[f"grid{j}{k}"][i] = abs(y - truth)
        data["gain"][i] = data["grid10"][i] - data["grid00"][i]
        for name, sl in [("dropfirst", slice(1, None)), ("droplast", slice(None, -1))]:
            data[name][i] = abs(cad(p[sl])[0] - cad(t[sl])[0]) - abs(cad(p)[0] - cad(t)[0])
        if i in window:
            for m in (6, 7, 8):
                for q, tag in [(p, "imu"), (t, "ref")]:
                    diff = abs(cad(q[: m + 1]) - cad(q[1 : m + 2]))
                    for j, num in enumerate(diff):
                        data[f"{tag}{m}.{j}"][i] = num
            for j in range(3):
                data[f"excess{j}"][i] = (
                    data[f"imu7.{j}"][i] - (data[f"imu6.{j}"][i] + data[f"imu8.{j}"][i]) / 2
                )
    for name, y in data.items():
        summary(site + ".strict." + name, y)
    for k in methods[:6]:
        summary(site + ".joint." + k, {i: abs(d[k].iat[i] - d.R_step.iat[i]) for i in joint})
    for k, basek in [
        ("C_peak_stride", "C_peak"),
        ("C_g_stride", "C_peak_stride"),
        ("C_ags", "C_g_stride"),
    ]:
        summary(
            site + ".joint." + k + "-" + basek,
            {
                i: abs(d[k].iat[i] - d.R_step.iat[i]) - abs(d[basek].iat[i] - d.R_step.iat[i])
                for i in joint
            },
        )
sel = (fail(a) == 1) & (~a.ref_suspect) & (a.prec >= 0.9) & (a.rec >= 0.9)
assert sel.sum() == 25 and (sel & (a.n_fp == 0) & (a.n_c == a.n_ref)).sum() == 5
assert ((fail(a) == 1) & (fail(a, "C_peak_stride") == 0)).sum() == 76
assert ((fail(a) == 0) & (fail(a, "C_peak_stride") == 1)).sum() == 33
assert (fail(a) & fail(b)).sum() == 97 and a.ref_suspect.sum() == 101
export()
print("PASS", len(R))
assert len(R) == 741
