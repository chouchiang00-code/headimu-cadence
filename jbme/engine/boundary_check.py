"""Effect of mapping the original margin and validity rules exactly to a 100-Hz grid."""

import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
from waveforms import bp, cache, peaks

dst = Path(os.environ["JBME_REVIEW"])
frame = pd.read_csv(cache / "clinical.csv")
t = frame[frame["split"] == "test"].copy()
trace = json.loads((cache / "trace.json").read_text("utf8"))
assert len(trace) == len(t) == 3720
rows = []
waves = {}
flags = 0
at16 = 0
with np.load(cache / "signals.npz") as sig:
    for (trial, seg, site, tt, ft, base, gd, vga), w in zip(trace, t.itertuples()):
        assert (trial, seg, site) == (w.trial, w.segment, w.loc)
        ti = np.round(np.asarray(tt) * 100).astype(int)
        iv = np.diff(ti)
        flag = any(a == b for a, b in zip(ft, ft[1:])) or 5 * max(iv) >= 8 * np.median(iv)
        assert flag == w.ref_suspect
        if site == "HE":
            flags += int(flag)
            at16 += int(5 * max(iv) == 8 * np.median(iv))
        key = trial + site
        if key not in waves:
            if len(waves) > 16:
                waves.clear()
            acc = sig[key].astype(float)
            v = sig[key + "v"]
            x = bp(acc, 100)
            waves[key] = v, x
        v, x = waves[key]
        ix = np.asarray([w.first, w.last, w.start, w.end]) * 100
        assert np.max(abs(ix - np.rint(ix))) < 1e-8
        left_edge, r, start, end = np.rint(ix).astype(int)
        pk = peaks(x, v, max(0, left_edge - 100), min(len(x), r + 100), 30)
        lag = 7 if site == "HE" else 10
        pk = pk[(pk - lag >= start - 10) & (pk - lag <= end + 10)]
        legacy = np.rint(100 * np.asarray(base[0]) + lag).astype(int)
        same = np.array_equal(legacy, pk)
        valid = np.asarray([v[i : j + 1].all() for i, j in zip(pk, pk[1:])], bool)
        step = np.diff(pk)[valid]
        assert len(step) >= 3
        fst = 6000 / np.median(step)
        snd = 12000 / np.median(step[:-1] + step[1:])
        rows.append(
            [
                site,
                w.participant,
                not same,
                w.C_peak,
                w.C_peak_stride,
                fst,
                snd,
                6000 / np.median(iv),
                6000 * (len(ti) - 1) / (ti[-1] - ti[0]),
            ]
        )
assert flags == 101
z = pd.DataFrame(
    rows, columns="site who membership origstep origstride step stride rstep relapsed".split()
)
results = {"nflags": flags, "flag_ties": at16}
for site, d in z.groupby("site"):
    u = {"segments": len(d), "different_peak_set": int(d.membership.sum())}
    for m in ["step", "stride"]:
        u[m + "_changed"] = int((abs(d[m] - d["orig" + m]) > 1e-8).sum())
    for target in ["rstep", "relapsed"]:
        a, b = [(d[m] - d[target]).abs() for m in ["step", "stride"]]
        for m in ["step", "stride"]:
            u[target + "_" + m + "_large"] = int((abs(d[m] - d[target]) > 5 + 1e-9).sum())
            u[target + "_" + m + "_reclass"] = int(
                (
                    (abs(d[m] - d[target]) > 5 + 1e-9)
                    != (abs(d["orig" + m] - d[target]) > 5 + 1e-9)
                ).sum()
            )
        change = b.groupby(d.who).median() - a.groupby(d.who).median()
        u[target + "_paired_error_change"] = float(change.median())
        u[target + "_paired_rate_change"] = float(
            100 * ((b > 5 + 1e-9).mean() - (a > 5 + 1e-9).mean())
        )
    results[site] = u
(dst / "grid_boundaries.json").write_text(json.dumps(results, indent=1), "utf8")
print(results)
