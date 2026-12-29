"""Regenerate numerical inputs for Figures 2–5, S1–S2 and A1–A3.
The output directory contains individual observations and must stay local.
"""

import hashlib
import json
import os
import shutil
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.signal import butter, resample_poly, sosfiltfilt

out = d = Path("plot_inputs")
out.mkdir(exist_ok=True)
core = Path(os.environ["JBME_CORE"])
clinical = Path(os.environ["JBME_CLINICAL_TABLES"])
paired = Path(os.environ["JBME_PAIRED"])
review = Path(os.environ["JBME_REVIEW"])


def js(p):
    return json.loads(p.read_text(encoding="utf-8-sig"))


def read(p):
    return Path(p)


def table(p):
    return pd.read_csv(read(p + ".csv"))


def save(df, n):
    df.to_csv(d / (n + ".csv"), index=False, lineterminator="\n")


lag = js(Path("dev_calibration.json"))["lags_s"]
a = pd.read_csv(core / "estimates.csv")
b = pd.read_csv(core / "new_results.csv").rename(
    columns={"lower": "lo", "upper": "hi", "invalid": "invalid_draws"}
)
pool = pd.concat([a, b]).drop_duplicates("id")
save(pool, "estimates")
for f in [
    clinical / "example.json",
    clinical / "reference_reclassification.csv",
    clinical / "screening_fixed_rule.csv",
    paired / "paired_check.json",
    Path(__file__).with_name("schematic.json"),
]:
    shutil.copyfile(f, d / f.name)
clinical = table("work/clinical")
test = clinical.query("split=='test'").copy()
test["error"] = abs(test.C_peak - test.R_step)
people = test.groupby(["cohort", "participant", "loc"]).error.median().unstack().reset_index()
assert len(people) == 183 and people[["HE", "LB"]].notna().all().all()
people[["cohort", "HE", "LB"]].sort_values(["cohort", "HE", "LB"]).to_csv(
    out / "paired.csv", index=False
)
he = test[test["loc"] == "HE"].copy()
assert len(he) == 1860 and he.C_ags.notna().all()
he["ae"] = abs(he.C_ags - he.R_step)
he[["sr", "ae"]].sort_values("sr").to_csv(out / "screen.csv", index=False)
stroke = he[he.cohort == "CVA"]
e = stroke[["C_peak", "C_peak_stride", "C_ags"]].sub(stroke.R_step, axis=0).abs().to_numpy()
assert np.isfinite(e).all() and (e > 5 + 1e-9).sum(0).tolist() == [57, 40, 46]
order = np.lexsort((e[:, 2], e[:, 1], e[:, 0]))
pd.DataFrame(e[order], columns=["step", "stride", "AGS"]).to_csv(
    out / "stroke_errors.csv", index=False
)
states = []
for _, dd in stroke.groupby("participant"):
    good = dd.ae <= 5 + 1e-9
    kept = dd.sr >= 0.7
    states.append(sorted(np.where(kept, np.where(good, 0, 1), np.where(good, 2, 3))))
states.sort(key=lambda v: (-sum(z < 2 for z in v), -len(v), v))
counts = np.array([[r.count(i) for i in range(4)] for r in states])
assert counts.shape == (34, 4) and counts.sum() == 162 and (counts[:, :2].sum(1) == 0).sum() == 17
pd.DataFrame(counts, columns=["kept_ok", "kept_above", "excluded_ok", "excluded_above"]).to_csv(
    out / "stroke_screen.csv", index=False
)
# Same complete-match rule and event window as the source plates.
seq = json.loads(read("work/trace.json").read_text())
sig = np.load(read("work/signals.npz"))
c = stroke[~stroke.ref_suspect]
valid = set(zip(c.trial, c.segment))
pairs = {}
for tr, seg, loc, t, foot, bb, *rest in seq:
    if (
        (tr, seg) in valid
        and len(t) >= 4
        and len(t) == len(bb[0])
        and np.max(np.rint(100 * abs(np.array(bb[0]) - t))) <= 15
        and all(bb[1] + bb[2])
        and all(i != j for i, j in zip(foot, foot[1:]))
    ):
        pairs.setdefault((tr, seg), {})[loc] = np.array(bb[0]), np.array(t), foot
[(trial, seg)] = [k for k in pairs if len(pairs[k]) == 2]
ev = pairs[trial, seg]
t = ev["HE"][1]
assert len(t) == 15 and np.array_equal(t, ev["LB"][1])
events = {"time": t - t[0], "foot": [k[0].upper() for k in ev["HE"][2]]}


def band(a, hz):
    return sosfiltfilt(
        butter(3, [0.6, 3], fs=hz, btype="bandpass", output="sos"), np.linalg.norm(a, axis=1)
    )


for loc in ["HE", "LB"]:
    key = trial + loc
    v = band(sig[key].astype(float), 100)
    ts = np.arange(len(v)) / 100 - lag[loc + "_A1"]
    ok = (ts >= t[0] - 0.14) & (ts <= t[-1] + 0.14)
    ix = np.rint((ev[loc][0] + lag[loc + "_A1"]) * 100).astype(int)
    assert sig[key + "v"][ok].all() and np.all(v[ix] >= v[ix - 1]) and np.all(v[ix] >= v[ix + 1])
    events[loc + "_ms"] = np.rint((ev[loc][0] - t) * 1000).astype(int)
    events[loc + "_time"] = ts[ix] - t[0]
    events[loc + "_peak"] = v[ix]
    pd.DataFrame({"s": ts[ok] - t[0], "a": v[ok]}).to_csv(
        out / ("wave_" + loc + ".csv"), index=False
    )
pd.DataFrame(events).to_csv(out / "events.csv", index=False)
a = sig[trial + "HE"].astype(float)
for k in [1, 2, 4, 5]:
    hz = 100 // k
    v = band(a if k == 1 else resample_poly(a, 1, k, axis=0), hz)
    ts = np.arange(len(v)) / hz - lag["HE_A1"] - t[0]
    ok = (ts >= -1e-8) & (ts < 2 - 1e-8)
    assert ok.sum() == 2 * hz
    pd.DataFrame({"s": ts[ok], "a": v[ok]}).to_csv(out / f"sampling_{hz}.csv", index=False)
s = js(review / "checks.json")
keys = [
    key
    for key in s
    if key.startswith("All.") and any(x in key for x in [".stride_step.", ".switch.", ".site."])
]
(d / "extra.json").write_text(json.dumps({k: s[k] for k in keys}, indent=1), "utf8")
r = js(d / "paired_check.json")
assert r["full"]["HE"]["direction_rows_step_columns_elapsed"] == [
    [53, 1, 60],
    [1, 0, 3],
    [20, 2, 43],
]
for loc in ["HE", "LB"]:
    for a in ["step", "elapsed", "stride"]:
        for b, c in [("typ", "paired"), ("risk", "paired_rate")]:
            y = r["full"][loc][a][c]
            e = s["All." + loc + "." + a + ".stride_step." + b]
            assert np.allclose(y, [e[k] for k in ["v", "lo", "hi"]], atol=1e-7), (y, e)
t0 = table("work/clinical")
t0 = t0[t0.split == "test"].sort_values(["participant", "cohort", "trial", "segment"])
he, lb = [t0[t0["loc"] == k].reset_index(drop=True) for k in ["HE", "LB"]]
ids = ["participant", "cohort", "trial", "segment"]
assert he[ids].equals(lb[ids]) and not he[ids].duplicated().any()
assert len(he) == 1860 and he.participant.nunique() == 183
out = pd.DataFrame({"stroke": (he.cohort == "CVA").astype(int)})
for name, col in [("step", "C_peak"), ("stride", "C_peak_stride")]:
    out[name + "_mean"] = (he[col] + lb[col]) / 2
    out[name + "_diff"] = he[col] - lb[col]
    out[name + "_HE"] = abs(he[col] - he.R_step)
    out[name + "_LB"] = abs(lb[col] - lb.R_step)
save(out.sample(frac=1, random_state=20261227), "agreement")
e = out[["step_HE", "step_LB"]].to_numpy()
print(
    "large errors, site pairs",
    np.bincount((e[:, 0] > 5).astype(int) + 2 * (e[:, 1] > 5).astype(int)),
)
t1 = table("work/local_timing")
for k, total in [("common", 1314), ("nonoverlap", 511)]:
    a = t1[t1["sample"] == k]
    assert len(a) == 250 and a.participant.nunique() == 32 and a.n.sum() == 2 * total
    p = a.groupby(["participant", "loc"])[["step", "stride", "delta"]].median().unstack()
    p.columns = ["_".join(i) for i in p.columns]
    p = p.sort_values(["delta_HE", "delta_LB", "step_HE"], kind="stable").reset_index(drop=True)
    assert p.shape == (32, 6) and p.notna().all().all()
    save(p, "local_" + k)

files = [p for p in d.iterdir() if p.is_file() and p.name != "inputs.json"]
hashes = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(files)}
(d / "inputs.json").write_text(json.dumps(hashes, indent=2), "utf8")
