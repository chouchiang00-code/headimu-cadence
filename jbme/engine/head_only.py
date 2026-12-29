"""Offline head-sensor-only sensitivity analysis. Produce estimates before scoring.
Clinical files and DUO targets stay in the private work area.
"""

import zipfile
from functools import lru_cache
from pathlib import Path

import comparators as e
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from scipy.signal import resample_poly
from waveforms import bp, cache, calc, duo_dir, match, offline

pr = Path("events")


def predict(a, g, valid):
    x = bp(a, 100)
    intervals = offline(a, g, valid, x)
    outputs = []
    for left_edge, r, old in intervals:
        t, pt, mask = calc(x, valid, 100, left_edge, r, left_edge, r, 0.07000000000000028)
        outputs.append((left_edge, r, t["C_peak"], t["C_peak_stride"], t["C_ags"], old))
    return outputs


def assignment(target, est):
    # Ordered, non-crossing, one-to-one alignment. Quantize overlap only to counter
    # representation-level differences at a reference grid boundary.
    n = len(target)
    m = len(est)
    assert all(x[1] <= y[0] + 1e-8 for x, y in zip(target, target[1:]))
    assert all(x[1] <= y[0] + 1e-8 for x, y in zip(est, est[1:]))
    if not n or not m:
        return {}
    overlap = np.array(
        [
            [round(max(0.0, min(r, b) - max(left_edge, a)) * 1e5) for a, b, *_ in est]
            for left_edge, r in target
        ],
        dtype=np.int64,
    )

    @lru_cache(None)
    def solve(i, j):
        if i == n or j == m:
            return (0, 0, ())
        opts = [solve(i + 1, j), solve(i, j + 1)]
        if overlap[i, j] >= 100000:
            count, total, pairs = solve(i + 1, j + 1)
            opts.append((1 + count, overlap[i, j] + total, ((i, j),) + pairs))
        return min(opts, key=lambda x: (-x[0], -x[1], x[2]))

    count, total, pp = solve(0, 0)
    # Independent unrestricted optimum checks cardinality and total overlap.
    weight = np.where(overlap >= 100000, overlap + int(overlap.sum()) + 1, 0)
    rr, cc = linear_sum_assignment(weight, maximize=True)
    pairs = [(i, j) for i, j in zip(rr, cc) if weight[i, j]]
    assert count == len(pairs) and total == sum(overlap[i, j] for i, j in pairs)
    assert len(dict(pp)) == len(set(j for i, j in pp)) == count
    return dict(pp)


def study():
    clinical = pd.read_csv(cache / "clinical.csv")
    data = clinical[(clinical["split"] == "test") & (clinical["loc"] == "HE")]
    keys = []
    tot = []
    with np.load(cache / "signals.npz") as z:
        for tr, t in data.groupby("trial", sort=False):
            t = t.sort_values("start")
            assert len(t) == 2
            out = predict(z[tr + "HE"].astype(float), z[tr + "HEg"].astype(float), z[tr + "HEv"])
            target = t[["start", "end"]].values.tolist()
            ids = assignment(target, out)
            oldid = []
            for i, row in enumerate(t.itertuples()):
                q = match(out, row.start, row.end)
                if q is not None:
                    oldid.append(out.index(q))
                    assert np.allclose(
                        [q[4], q[5]], [row.B1_ags, row.B1_C], atol=1e-8, rtol=0, equal_nan=True
                    )
                else:
                    assert np.isnan(row.B1_ags) and np.isnan(row.B1_C)
                keys.append(
                    [tr, row.segment, i in ids]
                    + (list(out[ids[i]][2:5]) if i in ids else [np.nan] * 3)
                )
            tot.append(
                [
                    tr,
                    row.cohort,
                    len(out),
                    len(ids),
                    len(oldid) - len(set(oldid)),
                    sum(np.isfinite(x[2]) for j, x in enumerate(out) if j not in ids.values()),
                    sum(np.isfinite(x[3]) for j, x in enumerate(out) if j not in ids.values()),
                ]
            )
    assert len(keys) == 1860 and len(tot) == 930
    pd.DataFrame(keys, columns="trial segment matched H_step H_stride H_AGS".split()).to_csv(
        pr / "head_clin.csv", index=False
    )
    pd.DataFrame(
        tot, columns="trial cohort detected matched old_reuse extra_step extra_stride".split()
    ).to_csv(pr / "head_clin_bouts.csv", index=False)
    print("Clinical reference-assisted and historical B1 checks passed", flush=True)


def duo():
    base = duo_dir
    keys = []
    tot = []
    with zipfile.ZipFile(base / "interim.zip") as z, zipfile.ZipFile(base / "processed.zip") as ref:
        files = sorted(
            n
            for n in z.namelist()
            if n.endswith("/HE.csv")
            and n.split("/")[1]
            in ["OG_st_control", "OG_dt_control", "OG_st_fatigue", "OG_dt_fatigue"]
        )
        assert len(files) == 64
        for fn in files:
            _, cond, sub, _ = fn.split("/")
            f = pd.read_csv(z.open(fn))
            a = resample_poly(f[["AccX", "AccY", "AccZ"]].values * 9.80665, 25, 32, axis=0)
            g = resample_poly(np.deg2rad(f[["GyrX", "GyrY", "GyrZ"]].values), 25, 32, axis=0)
            v = np.isfinite(a).all(1) & np.isfinite(g).all(1)
            out = predict(np.nan_to_num(a), np.nan_to_num(g), v)
            t, windows = e.passes(ref, cond, sub)
            target = [(w[0], w[-1]) for w in windows]
            ids = assignment(target, out)
            old = [match(out, *w) for w in target]
            assert all(rec is not None for rec in old)
            reuses = len(old) - len(set(item[:2] for item in old))
            for i in range(len(windows)):
                keys.append(
                    [cond, sub, i, i in ids]
                    + (list(out[ids[i]][2:5]) if i in ids else [np.nan] * 3)
                )
            tot.append(
                [
                    cond,
                    sub,
                    len(out),
                    len(ids),
                    reuses,
                    sum(np.isfinite(x[2]) for j, x in enumerate(out) if j not in ids.values()),
                    sum(np.isfinite(x[3]) for j, x in enumerate(out) if j not in ids.values()),
                ]
            )
    assert len(keys) == 797 and len(tot) == 64
    pd.DataFrame(keys, columns="cond sub pass matched H_step H_stride H_AGS".split()).to_csv(
        pr / "head_duo.csv", index=False
    )
    pd.DataFrame(
        tot, columns="cond sub detected matched old_reuse extra_step extra_stride".split()
    ).to_csv(pr / "head_duo_bouts.csv", index=False)
    print("DUO-GAIT head-only intervals and estimates completed", flush=True)


if __name__ == "__main__":
    pr.mkdir(exist_ok=True)
    assert assignment([(0, 2), (2, 4)], [(1, 3)]) == {0: 0}
    assert assignment([(0, 2), (2, 4)], [(0, 0.5), (0.5, 1.8), (2, 5)]) == {0: 1, 1: 2}
    assert assignment([(0, 3), (4, 5)], [(2.01, 3.8), (4.5, 5.8)]) == {}
    study()
    duo()
