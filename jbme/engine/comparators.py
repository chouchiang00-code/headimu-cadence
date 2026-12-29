"""Sensor perturbations, DUO-GAIT records and the Ionescu comparator."""

import sys
import zipfile

import numpy as np
import pandas as pd
from scipy.signal import resample_poly
from waveforms import bp, cache, calc, duo_dir, estimates, gravity, match, offline, runs


def passes(z, cond, sub):
    feet = [
        pd.read_csv(z.open(f"processed/{cond}/{sub}/{f}_foot_core_params.csv"))
        for f in ["left", "right"]
    ]
    events = np.unique(
        np.round(np.concatenate([d[["timestamps", "ic_times"]].values.ravel() for d in feet]), 5)
    )
    grid = np.arange(0, events[-1] + 1, 0.01)
    keep = np.ones(len(grid), bool)
    for d in feet:
        ok = np.zeros(len(grid), bool)
        for row in d.itertuples():
            if not row.turning_interval and not row.interrupted:
                ok[int(row.timestamps * 100) : int(row.ic_times * 100) + 1] = True
        keep &= ok
    return events, [
        e
        for left_edge, r in runs(keep)
        if len(e := events[(events >= grid[left_edge] - 1e-6) & (events <= grid[r - 1] + 1e-6)])
        >= 7
    ]


def duo():
    base = duo_dir
    z = zipfile.ZipFile(base / "interim.zip")
    ref = zipfile.ZipFile(base / "processed.zip")
    files = sorted(
        [
            n
            for n in z.namelist()
            if n.endswith("/HE.csv")
            and n.split("/")[1]
            in ["OG_st_control", "OG_dt_control", "OG_st_fatigue", "OG_dt_fatigue"]
        ]
    )
    print("DUO files", len(files), flush=True)
    rows = []
    for fn in files:
        _, cond, sub, _ = fn.split("/")
        f = pd.read_csv(z.open(fn))
        t, windows = passes(ref, cond, sub)
        a = resample_poly(f[["AccX", "AccY", "AccZ"]].values * 9.80665, 25, 32, axis=0)
        g = resample_poly(np.deg2rad(f[["GyrX", "GyrY", "GyrZ"]].values), 25, 32, axis=0)
        v = np.isfinite(a).all(1) & np.isfinite(g).all(1)
        a = np.nan_to_num(a)
        g = np.nan_to_num(g)
        x = bp(a, 100)
        bouts = offline(a, g, v, x)
        for i, e in enumerate(windows):

            def get(left_edge, r):
                return calc(x, v, 100, t[0], t[-1], left_edge, r, 0.07000000000000028)[0]

            b = get(e[0], e[-1])
            s = match(bouts, e[0], e[-1])
            rows.append(
                [
                    cond,
                    sub,
                    i,
                    60 / np.median(np.diff(e)),
                    b["C_peak"] if b["n_c"] >= 4 else np.nan,
                    b["C_ags"],
                    s[2] if s else np.nan,
                    get(*s[:2])["C_ags"] if s else np.nan,
                ]
            )
    pd.DataFrame(rows, columns="cond sub pass C_ref B0_peak B0_ags B1_peak B1_ags".split()).to_csv(
        cache / "duo.csv", index=False
    )
    print("passes", len(rows))


def sensors():
    cl = pd.read_csv(cache / "clinical.csv")
    cl = cl[(cl.split == "test") & (cl["loc"] == "HE")]
    z = np.load(cache / "signals.npz")
    rng = np.random.default_rng(20261113)
    # Trial ordering for the historical random noise stream, no stored signal arrays used.
    keys = cl.trial.drop_duplicates().tolist()
    groups = dict(list((k, d) for k, d in cl.groupby("trial")))
    rows = []
    for trial in keys:
        if trial not in groups:
            continue
        a = z[trial + "HE"].astype(float)
        v = z[trial + "HEv"]
        for sd in [0.05, 0.1, 0.2, 0.5, 1.0]:
            noise = a + rng.normal(0, sd, a.shape)
        versions = [("fs", str(100 // i), resample_poly(a, 1, i, axis=0), i) for i in [2, 4, 5]]
        g = 9.80665
        q = 8 * g / 256
        versions.extend(
            [
                ("noise", "1.0", noise, 1),
                ("lsb", "0.5", np.round(a / 0.5) * 0.5, 1),
                ("range", "1.5", np.clip(a, -1.5 * g, 1.5 * g), 1),
                (
                    "lowpower",
                    "25Hz+8bit4g",
                    np.round(np.clip(versions[1][2], -4 * g, 4 * g) / q) * q,
                    4,
                ),
            ]
        )
        for kind, level, y, k in versions:
            x = bp(y, 100 // k)
            for r in groups[trial].itertuples():
                res = calc(
                    x, v[::k], 100 // k, r.first, r.last, r.start, r.end, 0.06999999999999984
                )[0]
                rows.append(
                    [
                        trial,
                        r.segment,
                        kind,
                        level,
                        r.R_step,
                        *[res[j] for j in ["C_peak", "C_peak_stride", "C_ags", "C_ac"]],
                    ]
                )
    pd.DataFrame(
        rows, columns="trial segment pert level R_step C_peak C_stride C_ags C_ac".split()
    ).to_csv(cache / "sim.csv", index=False)
    print("simulated", len(rows))


def ionescu():
    import mobgap
    from mobgap.initial_contacts import IcdIonescu

    assert mobgap.__version__ == "1.2.0"
    z = np.load(cache / "signals.npz")
    cl = pd.read_csv(cache / "clinical.csv")
    rows = []
    for (t, s), grp in cl[cl.split == "test"].groupby(["trial", "loc"]):
        a = z[t + s].astype(float)
        vert = (a * gravity(a)).sum(1)
        for r in grp.itertuples():
            v = vert[round(r.start * 100) : round(r.end * 100) + 1]
            df = pd.DataFrame(
                {
                    "acc_is": v,
                    "acc_ml": 0.0,
                    "acc_pa": 0.0,
                    "gyr_is": 0.0,
                    "gyr_ml": 0.0,
                    "gyr_pa": 0.0,
                }
            )
            times = IcdIonescu().detect(df, sampling_rate_hz=100.0).ic_list_.ic.to_numpy() / 100.0
            rows.append([t, s, r.segment, *estimates(np.diff(np.sort(times)))])
    pd.DataFrame(rows, columns="trial loc segment Ionescu_step Ionescu_stride".split()).to_csv(
        cache / "ionescu.csv", index=False
    )
    print("Ionescu", len(rows))


if __name__ == "__main__":
    {"duo": duo, "sensors": sensors, "ionescu": ionescu}[sys.argv[1]]()
