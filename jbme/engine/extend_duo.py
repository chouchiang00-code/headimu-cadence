"""Recreate DUO-GAIT passes using the baseline and add two fixed-event cadence summaries.
Private intermediate only. Run after the clinical and DUO-GAIT estimates.
"""

import zipfile
from pathlib import Path

import comparators as e
import numpy as np
import pandas as pd
from scipy.signal import resample_poly
from waveforms import bp, cache, calc, duo_dir

data = duo_dir
private = Path("events")
private.mkdir(exist_ok=True)
cols = [
    "cond",
    "sub",
    "pass",
    "C_ref",
    "B0_peak",
    "B0_ags",
    "R_stride",
    "R_elapsed",
    "C_stride",
    "C_elapsed",
    "n_ref",
    "n_peak",
    "seconds",
]
rows = []
with zipfile.ZipFile(data / "interim.zip") as z, zipfile.ZipFile(data / "processed.zip") as ref:
    files = sorted(
        n
        for n in z.namelist()
        if n.endswith("/HE.csv")
        and n.split("/")[1] in ["OG_st_control", "OG_dt_control", "OG_st_fatigue", "OG_dt_fatigue"]
    )
    assert len(files) == 64
    for nr, fn in enumerate(files):
        _, cond, sub, _ = fn.split("/")
        f = pd.read_csv(z.open(fn))
        t, windows = e.passes(ref, cond, sub)
        a = resample_poly(f[["AccX", "AccY", "AccZ"]].values * 9.80665, 25, 32, axis=0)
        g = resample_poly(np.deg2rad(f[["GyrX", "GyrY", "GyrZ"]].values), 25, 32, axis=0)
        v = np.isfinite(a).all(1) & np.isfinite(g).all(1)
        x = bp(np.nan_to_num(a), 100)
        for k, w in enumerate(windows):
            out, peaks, valid = calc(x, v, 100, t[0], t[-1], w[0], w[-1], 0.07000000000000028)
            assert len(w) >= 7 and np.all(np.diff(w) > 0) and len(peaks) >= 4
            assert valid.all()

            def stride(z):
                return 120 / np.median(z[2:] - z[:-2])

            def elapsed(z):
                return 60 * (len(z) - 1) / (z[-1] - z[0])

            assert np.isclose(out["C_peak_stride"], stride(peaks), rtol=0, atol=1e-8)
            rows.append(
                [
                    cond,
                    sub,
                    k,
                    60 / np.median(np.diff(w)),
                    out["C_peak"],
                    out["C_ags"],
                    stride(w),
                    elapsed(w),
                    out["C_peak_stride"],
                    elapsed(peaks),
                    len(w),
                    len(peaks),
                    w[-1] - w[0],
                ]
            )
D = pd.DataFrame(rows, columns=cols)
old = pd.read_csv(cache / "duo.csv")
assert len(D) == 797 and D["sub"].nunique() == 16 and D["cond"].nunique() == 4
keys = ["cond", "sub", "pass"]
assert D[keys].equals(old[keys])
for col in ["B0_peak", "B0_ags", "C_ref"]:
    u = D[col].to_numpy()
    v = old[col].to_numpy()
    assert np.allclose(u, v, rtol=0, atol=1e-8, equal_nan=True)
    print("Reproduced", col, len(u), "largest absolute deviation", float(np.max(abs(u - v))))
assert not D.isna().any().any()
D.to_csv(private / "duo_extra.csv", index=False)
print("fixed settings, 797 passes checked")
