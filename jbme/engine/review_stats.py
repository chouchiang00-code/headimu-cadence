"""Post hoc paired measurement checks for JBME. Local-only records, aggregate outputs.
Use the reconstructed participant split and frozen participant draws. No model tuning, exclusions
for outlier status, null hypothesis tests, or clinical decision threshold selection.
"""

import hashlib
import json
import os
import zipfile
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from waveforms import cache, clinical_zip

project = Path.cwd()
pr = Path("events")
pr.mkdir(exist_ok=True)
out = Path(os.environ["JBME_REVIEW"])
out.mkdir(parents=True, exist_ok=True)


def H(i):
    return hashlib.sha256(
        json.dumps(["voisard", "participant", str(i)], separators=(",", ":")).encode()
    ).hexdigest()


def save_json(val, fn):
    (out / fn).write_text(
        json.dumps(
            val, ensure_ascii=False, indent=1, allow_nan=False, default=lambda obj: obj.item()
        ),
        "utf8",
    )


def load_csv(f):
    return pd.read_csv(f)


def clinical():
    qc = load_csv(project / "qc_trials.csv")
    qc = qc.loc[(qc.set == "test") & qc.exclusion.isna()].set_index("trial")
    assert len(qc) == 930
    clinical = load_csv(cache / "clinical.csv")
    d = clinical[clinical["split"] == "test"].copy()
    assert len(d) == 3720 and d["participant"].nunique() == 183 and set(d.trial) == set(qc.index)
    meta = {}
    with zipfile.ZipFile(clinical_zip) as z:
        paths = {Path(n).name[:-10]: n for n in z.namelist() if n.endswith("_meta.json")}
        for k, r in qc.iterrows():
            m = json.loads(z.read(paths[k]))
            assert r.participant == m["subject"] and r["visit"] == m["session"]
            meta[k] = (
                int(m["session"]),
                int(m["trial"]),
                int(m["daysSinceFirstSession"]),
                r["sensor_type"],
            )
    extra = json.loads((cache / "trace.json").read_text("utf8"))
    assert len(extra) == len(d)
    for ix, rec in zip(d.index, extra):
        trial, seg, site, ref, feet, original, guided, vga = rec
        assert (trial, seg, site) == tuple(d.loc[ix, ["trial", "segment", "loc"]])
        steps, ok, vm = map(np.asarray, original)
        t = np.array(ref)
        assert (
            len(t) >= 4
            and len(steps) >= 4
            and np.all(np.diff(steps) > 0)
            and np.all(np.diff(t) > 0)
        )
        assert len(ok) == len(steps) - 1 and len(vm) == len(ok)
        lag = {"HE": 0.06999999999999984, "LB": 0.10000000000000142}[site]
        iv = np.diff(steps + lag)[ok]

        def same(x, y):
            return np.isclose(x, y, rtol=0, atol=1e-8)

        assert same(60 / np.median(np.diff(t)), d.at[ix, "R_step"])
        assert same(120 / np.median(t[2:] - t[:-2]), d.at[ix, "R_stride"])
        assert same(60 / np.median(iv), d.at[ix, "C_peak"])
        assert same(120 / np.median(iv[:-1] + iv[1:]), d.at[ix, "C_peak_stride"])
        d.loc[ix, ["visit", "order", "days", "hardware"]] = [str(i) for i in meta[trial]]
        d.loc[ix, ["R_elapsed", "C_elapsed", "allvalid", "vga"]] = [
            60 * (len(t) - 1) / (t[-1] - t[0]),
            60 * (len(steps) - 1) / (steps[-1] - steps[0]),
            int(all(ok)),
            pd.to_numeric(vga, errors="coerce"),
        ]
    for k in ["visit", "order", "days"]:
        d[k] = pd.to_numeric(d[k]).astype(int)
    d["ps"] = d.participant.map(H)
    d["C_step"] = d.C_peak
    d["C_stride"] = d.C_peak_stride
    d["C_AGS"] = d.C_ags
    d["unitvisit"] = d.groupby(["participant", "visit"]).ngroup()
    d["firstvisit"] = d["visit"].eq(d.groupby(["participant"])["visit"].transform("min"))
    d["firstwalk"] = d.firstvisit & d["order"].eq(
        d["order"].where(d.firstvisit).groupby(d["participant"]).transform("min")
    )
    assert (
        d.groupby("participant")["days"].min()
        == d[d.firstvisit].groupby("participant")["days"].min()
    ).all()
    keys = ["participant", "cohort", "trial", "segment"]
    a, b = [d[d["loc"] == s].sort_values(keys).reset_index(drop=True) for s in ["HE", "LB"]]
    assert a[keys].equals(b[keys])
    for k in [
        "R_step",
        "R_stride",
        "R_elapsed",
        "ref_suspect",
        "firstvisit",
        "firstwalk",
        "vga",
        "unitvisit",
    ]:
        assert a[k].equals(b[k])
    assert len(a) == 1860 and a["ps"].nunique() == 183 and a.unitvisit.nunique() == 231
    assert a.firstwalk.sum() == 366 and a.firstvisit.sum() >= 366
    assert a.groupby("unitvisit").ps.nunique().max() == 1
    assert (a.groupby("trial")["order"].size() == 2).all()
    return a, b


def external():
    d = load_csv(pr / "duo_extra.csv").rename(
        columns={"B0_peak": "C_step", "B0_ags": "C_AGS", "C_ref": "R_step"}
    )
    d["ps"] = d["sub"]
    d["cohort"] = "DUO"
    assert len(d) == 797 and d["ps"].nunique() == 16
    return d


a, b = clinical()
du = external()
record = {}
reps = 10000
base_est = load_csv(Path(os.environ["JBME_CORE"]) / "estimates.csv").set_index("id")


def add(k, v, r, num=None, den=None):
    assert k not in record, k
    y = r[np.isfinite(r)]
    assert np.isfinite(v) and y.size > 0, k
    lo, hi = np.quantile(y, [0.025, 0.975])
    record[k] = {
        "v": float(v),
        "lo": float(lo),
        "hi": float(hi),
        "num": num,
        "den": den,
        "invalid": reps - len(y),
    }


def compare_core(k, key):
    r = record[k]
    ref = base_est.loc[key]
    assert np.allclose(
        [r["v"], r["lo"], r["hi"]],
        ref[["estimate", "lo", "hi"]].to_numpy(float),
        rtol=0,
        atol=2.0e-8,
    ), (k, key, r, ref)


class Frame:
    def __init__(self, d, g, stream):
        self.g = g
        self.n = len(d)
        p, self.pid = np.unique(d.ps, return_inverse=True)
        m = len(p)
        self.m = m
        self.draw = np.random.default_rng([20261221, stream]).integers(
            0, m, (reps, m), dtype=np.uint32
        )
        if g != "DUO":
            item = next(
                r
                for r in json.loads((Path(__file__).with_name("draws.json")).read_text())["rows"]
                if r["stream"] == stream
            )
            assert hashlib.sha256(self.draw.tobytes()).hexdigest() == item["draws_sha256"]
            assert (
                hashlib.sha256(("\n".join(map(str, p)) + "\n").encode()).hexdigest()
                == item["frame_sha256"]
            )
        self.freq = (
            np.bincount((self.draw + np.arange(reps)[:, None] * m).ravel(), minlength=m * reps)
            .reshape((reps, m))
            .astype(float)
        )
        self.unit = np.ones(len(d))
        self.ones = np.ones(m)
        self.N = self.reduce(self.unit)
        self.NB = self.freq @ self.N

    def reduce(self, seq):
        return np.bincount(self.pid, weights=np.asarray(seq, float), minlength=self.m)

    def median(self, seq):
        return (
            pd.Series(np.asarray(seq, float))
            .groupby(self.pid)
            .median()
            .reindex(range(self.m))
            .to_numpy()
        )

    def median_result(self, k, r):
        r = np.asarray(r, float)
        assert np.isfinite(r).all(), k
        add(k, np.median(r), np.median(r[self.draw], axis=1), None, len(r))

    def ratio(self, k, n, d=None, cluster=False, mult=100.0):
        if d is None:
            d = self.ones if cluster else self.unit
        u, v = (
            (np.asarray(n, float), np.asarray(d, float))
            if cluster
            else (self.reduce(n), self.reduce(d))
        )
        ub, vb = self.freq @ u, self.freq @ v
        with np.errstate(invalid="ignore", divide="ignore"):
            add(k, mult * u.sum() / v.sum(), mult * ub / vb, u.sum(), v.sum())

    def pooled(self, k, x, root=False):
        v = self.reduce(x)
        f = np.sqrt if root else lambda z: z
        add(k, f(v.sum() / self.n), f((self.freq @ v) / self.NB), None, self.n)

    def quant(self, x, probs):
        """Exact linear interpolation on the repeated rows of resampled participants."""
        seq = np.asarray(x, float)
        assert np.all(np.isfinite(seq))
        order = np.argsort(seq, kind="stable")
        v = seq[order]
        p = self.pid[order]
        ans = np.empty((len(probs), reps))
        for i in range(0, reps, 200):
            ct = self.freq[i : i + 200, p].astype(np.int32).cumsum(axis=1, dtype=np.int32)
            for k, q in enumerate(probs):
                t = (ct[:, -1] - 1) * q
                u = np.floor(t).astype(np.int32)
                v1 = np.ceil(t).astype(np.int32)
                a = (ct > u[:, None]).argmax(axis=1)
                b = (ct > v1[:, None]).argmax(axis=1)
                ans[k, i : i + 200] = v[a] + (t - u) * (v[b] - v[a])
        for i in (0, 24, 771, 9999):
            assert np.allclose(
                np.quantile(np.repeat(seq, self.freq[i, self.pid].astype(int)), probs),
                ans[:, i],
                atol=1.0e-10,
            )
        return np.quantile(seq, probs), ans

    def model_limits(self, x):
        """ANOVA variance components with varying cluster sizes, as in the parent analysis."""
        n = self.N
        s = self.reduce(x)
        q = self.reduce(x * x)
        k = self.m

        def vals(freq):
            N = freq @ n
            S = freq @ s
            Q = freq @ q
            Z = freq @ (s * s / n)
            W = (Q - Z) / (N - k)
            B = (Z - S * S / N) / (k - 1)
            r = (N - (freq @ (n * n)) / N) / (k - 1)
            span = 1.96 * np.sqrt(W + np.maximum(0, (B - W) / r))
            return S / N, S / N - span, S / N + span

        return vals(self.ones), vals(self.freq)


# A strict cutoff excludes mathematical equality. Confirm ties separately using
# integer sample counts and rational arithmetic for the clinical peak estimators.
EPS = 1e-9


def exceeds(x, cut=5):
    return abs(x) > cut + EPS


def grid(d, frame, site):
    prefix = frame.g + "." + site + "."
    diag = {}
    for ref in ["step", "stride", "elapsed"]:
        q = {}
        med = {}
        for k in ["step", "stride", "elapsed", "AGS"]:
            e = (d["C_" + k] - d["R_" + ref]).abs().to_numpy()
            assert np.isfinite(e).all()
            q[k] = exceeds(e).astype(float)
            med[k] = frame.median(e)
            field = prefix + ref + "." + k
            frame.median_result(field + ".typ", med[k])
            frame.ratio(field + ".risk", q[k])
            if frame.g == "All" and ref != "elapsed" and k in ["step", "stride", "AGS"]:
                nm = {"step": "C_peak", "stride": "C_peak_stride", "AGS": "C_ags"}[k]
                compare_core(field + ".typ", site + "." + nm + ".R_" + ref + ".mae")
                compare_core(field + ".risk", site + "." + nm + ".R_" + ref + ".large")
            if frame.g == "DUO" and ref == "step" and k in ["step", "AGS"]:
                compare_core(field + ".typ", "duo.B0_" + ("peak" if k == "step" else "ags"))
        for alt in ["stride", "elapsed", "AGS"]:
            field = prefix + ref + "." + alt + "_step"
            frame.median_result(field + ".typ", med[alt] - med["step"])
            frame.ratio(field + ".risk", q[alt] - q["step"])
            if frame.g == "All" and ref != "elapsed" and alt != "elapsed":
                nm = "C_peak_stride" if alt == "stride" else "C_ags"
                compare_core(field + ".typ", site + "." + nm + "-C_peak.R_" + ref + ".mae")
                compare_core(field + ".risk", site + "." + nm + "-C_peak.R_" + ref)
        if frame.g == "All" and ref == "step":
            for alt in ["stride", "AGS"]:
                diag[alt] = [
                    int(np.sum((q["step"] == 1) & (q[alt] == 0))),
                    int(np.sum((q["step"] == 0) & (q[alt] == 1))),
                ]
    return diag


def robust(d, frame, site):
    prefix = frame.g + "." + site + "."
    x = d.C_step.to_numpy() - d.R_step.to_numpy()
    y = d.C_stride.to_numpy() - d.R_step.to_numpy()

    def risk(z, t):
        return exceeds(z, t).astype(int)

    delta = risk(y, 5) - risk(x, 5)
    for t in [3, 5, 10]:
        key = prefix + "cut." + str(t)
        u, v = risk(x, t), risk(y, t)
        for j, r in [("step", u), ("stride", v), ("change", v - u)]:
            frame.ratio(key + "." + j, r)
    if frame.g == "DUO":
        return
    if frame.g == "All":
        for subsets, ids in (
            [
                ("no_flag", ~d.ref_suspect),
                ("first_visit", d.firstvisit),
                ("first_walk", d.firstwalk),
                ("intact", d.allvalid == 1),
            ]
            + [("sensor." + sensor, d.hardware == sensor) for sensor in sorted(d.hardware.unique())]
            + [("omit." + c, d.cohort != c) for c in sorted(d.cohort.unique())]
        ):
            mask = ids.to_numpy().astype(float)
            k = prefix + subsets
            for j, r in [("step", risk(x, 5)), ("stride", risk(y, 5)), ("change", delta)]:
                frame.ratio(k + "." + j, mask * r, mask)
            record[k + ".change"]["people"] = int(d.loc[ids, "ps"].nunique())
        for k, z in [("step", x), ("stride", y)]:
            frame.pooled(prefix + k + ".rmse", z * z, root=True)
        rs = [np.sqrt((frame.freq @ frame.reduce(j * j)) / frame.NB) for j in [x, y]]
        add(
            prefix + "rmse.change", np.sqrt(np.mean(y * y)) - np.sqrt(np.mean(x * x)), rs[1] - rs[0]
        )
        u0, u = frame.quant(abs(x), [0.95, 0.99])
        v0, v = frame.quant(abs(y), [0.95, 0.99])
        for j, q in enumerate(["q95", "q99"]):
            add(prefix + q + ".step", u0[j], u[j])
            add(prefix + q + ".stride", v0[j], v[j])
            add(prefix + q + ".change", v0[j] - u0[j], v[j] - u[j])
    for k, r in [("step", risk(x, 5)), ("stride", risk(y, 5)), ("change", delta)]:
        frame.ratio(prefix + "equal." + k, frame.reduce(r) / frame.N, cluster=True)
    per = frame.reduce(delta)
    frame.ratio(prefix + "improved", per < 0, cluster=True)
    frame.ratio(prefix + "worsened", per > 0, cluster=True)
    frame.ratio(prefix + "unchanged", per == 0, cluster=True)


def agreement(k, x, frame):
    x = np.array(x, float)
    prefix = frame.g + "." + k + "."
    (av, lo, hi), (avb, lob, hib) = frame.model_limits(x)
    for label, val, rep in [("mean", av, avb), ("lol", lo, lob), ("upl", hi, hib)]:
        add(prefix + label, val, rep)
    frame.ratio(prefix + "outside", (x < lo) | (x > hi))
    frame.ratio(prefix + "gt5", exceeds(x))
    frame.median_result(prefix + "typ", frame.median(abs(x)))
    q, r = frame.quant(x, [0.025, 0.975])
    for j, name in enumerate(["q025", "q975"]):
        add(prefix + name, q[j], r[j])


def pair(s, t, frame):
    for k in ["step", "stride", "AGS"]:
        key = frame.g + "." + k
        first = s["C_" + k].to_numpy()
        second = t["C_" + k].to_numpy()
        ref = s.R_step.to_numpy()
        u, v = exceeds(first - ref), exceeds(second - ref)
        frame.ratio(key + ".discord", u != v)
        frame.ratio(key + ".direct_both_ok", exceeds(first - second) & ~u & ~v)
        frame.ratio(key + ".direct_both_out", exceeds(first - second) & u & v)
        frame.ratio(key + ".discord_pairs_gt5", exceeds(first - second) & (u != v))
        agreement(k + ".site", first - second, frame)
        if frame.g == "All" and k != "AGS":
            for tag, values in [("HE", first), ("LB", second)]:
                agreement(k + "." + tag, values - ref, frame)
                for label, field in [("mean", "bias"), ("lol", "lower"), ("upl", "upper")]:
                    compare_core(
                        key + "." + tag + "." + label,
                        tag + "." + ("C_peak" if k == "step" else "C_peak_stride") + "." + field,
                    )


def screening(d, frame):
    bad = exceeds((d.C_AGS - d.R_step).to_numpy())
    for k in ["none", "0.3", "0.5", "0.6", "0.7"]:
        retained = np.ones(len(d), dtype=bool) if k == "none" else (d.sr >= float(k)).to_numpy()
        prefix = frame.g + ".screen." + k + "."
        frame.ratio(prefix + "retained", retained)
        frame.ratio(prefix + "risk", retained & bad, retained)
        frame.ratio(prefix + "usable", retained & (~bad))
        frame.ratio(prefix + "no_person", frame.reduce(retained) == 0, cluster=True)
        frame.ratio(
            prefix + "no_first_walk",
            frame.reduce(retained & d.firstwalk.to_numpy()) == 0,
            cluster=True,
        )
        frame.ratio(
            prefix + "no_first_visit",
            frame.reduce(retained & d.firstvisit.to_numpy()) == 0,
            cluster=True,
        )
        first = ~d["unitvisit"].duplicated(keep="first").to_numpy()
        n_in_visit = pd.Series(retained).groupby(d.unitvisit).transform("sum").to_numpy()
        frame.ratio(prefix + "no_visit", (n_in_visit == 0) & first, first)
        if k == "0.7":
            for newk, oldk in [
                ("retained", "keep"),
                ("risk", "risk"),
                ("usable", "usable"),
                ("no_person", "none"),
            ]:
                compare_core(prefix + newk, frame.g + ".HE.sr." + oldk)


frame = Frame(a, "All", 0)


def stroke(d):
    return d[d.cohort == "CVA"].reset_index(drop=True)


cs = Frame(stroke(a), "CVA", 3)
ext = Frame(du, "DUO", 9)
for f, u, v in [(frame, a, b), (cs, stroke(a), stroke(b))]:
    for lab, w in [("HE", u), ("LB", v)]:
        print(f.g, lab, grid(w, f, lab), flush=True)
        robust(w, f, lab)
    pair(u, v, f)
    screening(u, f)
grid(du, ext, "head")
robust(du, ext, "head")


def switches(d, f, prefix):
    diffs = []
    risk_n = []
    for ref in ["R_step", "R_elapsed"]:
        es = (d.C_step - d[ref]).abs()
        et = (d.C_stride - d[ref]).abs()
        diffs.append(f.median(et) - f.median(es))
        risk_n.append(exceeds(et).astype(int) - exceeds(es).astype(int))
    meas = [np.median(q) for q in diffs]
    dd = [np.median(q[f.draw], axis=1) for q in diffs]
    add(prefix + ".switch.typ", meas[1] - meas[0], dd[1] - dd[0])
    f.ratio(prefix + ".switch.risk", risk_n[1] - risk_n[0])
    for key in ["typ", "risk"]:
        assert np.isclose(
            record[prefix + ".switch." + key]["v"],
            record[prefix + ".elapsed.stride_step." + key]["v"]
            - record[prefix + ".step.stride_step." + key]["v"],
        )


def heads(d, f, kk):
    isduo = f.g == "DUO"
    filename = "duo" if isduo else "clin"
    detected = load_csv(pr / f"head_{filename}_bouts.csv")
    chead = load_csv(pr / f"head_{filename}.csv")
    if f.g == "CVA":
        detected = detected[detected.cohort == "CVA"]
    join = d.merge(chead, on=kk, how="left", validate="1:1")
    assert d[kk].equals(join[kk]) and len(join) == len(d)
    assert not join.matched.isna().any() and join.matched.sum() == detected.matched.sum()
    assert join.loc[~join.matched, "H_step"].isna().all()
    summary = {
        "records": len(detected),
        "targets": len(join),
        "matched": int(join.matched.sum()),
        "unmatched": int((~join.matched).sum()),
        "detected": int(detected.detected.sum()),
        "extra": int((detected.detected - detected.matched).sum()),
        "additional_step_estimates": int(detected.extra_step.sum()),
        "additional_stride_estimates": int(detected.extra_stride.sum()),
        "original_reused": int(detected.old_reuse.sum()),
    }
    for ref in ["step", "elapsed"]:
        pair = {}
        means = {}
        pref = f.g + ".head_only." + ref
        for method in ["step", "stride", "AGS"]:
            q = join["H_" + method]
            error = (q - join["R_" + ref]).abs()
            assert not np.isinf(error).any()
            miss = error.isna().to_numpy()
            bad = exceeds(error).to_numpy()
            pair[method] = (bad | miss).astype(int)
            k = pref + "." + method
            f.ratio(k + ".failure", pair[method])
            f.ratio(k + ".missing", miss)
            f.ratio(k + ".large", bad)
            f.ratio(k + ".conditional", bad, ~miss)
            means[method] = f.median(error)
            valid = np.isfinite(means[method])
            zz = means[method][f.draw]
            assert np.all(np.any(np.isfinite(zz), axis=1))
            add(
                k + ".typ",
                np.nanmedian(means[method]),
                np.nanmedian(zz, axis=1),
                None,
                int(valid.sum()),
            )
        f.ratio(pref + ".change", pair["stride"] - pair["step"])
        flag = (join.H_step.notna() & join.H_stride.notna()).to_numpy()
        f.ratio(pref + ".common.change", flag * (pair["stride"] - pair["step"]), flag)
    return summary


def reference_sensitivity(d, f, site):
    for tag, mask in [("unflagged", ~d.ref_suspect), ("firstwalk", d.firstwalk)]:

        def err(ref, c):
            return f.median((d[c] - d[ref]).abs().where(mask))

        shifts = []
        for ref in ["R_step", "R_elapsed"]:
            v = err(ref, "C_stride") - err(ref, "C_step")
            z = v[f.draw]
            assert np.any(np.isfinite(z), axis=1).all()
            shifts.append((np.nanmedian(v), np.nanmedian(z, axis=1)))
            add("All." + site + "." + tag + "." + ref, *shifts[-1], None, int(np.isfinite(v).sum()))
        add(
            "All." + site + "." + tag + ".switch",
            shifts[1][0] - shifts[0][0],
            shifts[1][1] - shifts[0][1],
        )


for label, t in [("HE", a), ("LB", b)]:
    reference_sensitivity(t, frame, label)
info = {}
for f, u, v in [(frame, a, b), (cs, stroke(a), stroke(b)), (ext, du, None)]:
    if v is None:
        switches(u, f, f.g + ".head")
    else:
        switches(u, f, f.g + ".HE")
        switches(v, f, f.g + ".LB")
    dev = (u.R_elapsed - u.R_step).abs()
    f.ratio(f.g + ".foot.gt5", exceeds(dev))
    f.median_result(f.g + ".foot.typ", f.median(dev))
    info[f.g] = heads(u, f, ["cond", "sub", "pass"] if v is None else ["trial", "segment"])
print("head", info)
save_json(info, "head_flow.json")
save_json(record, "checks.json")
table = pd.DataFrame.from_dict(record, orient="index")
table.index.name = "id"
table.to_csv(out / "review_estimates.csv", float_format="%.12g")
print("Final estimates", len(record), Counter(t["invalid"] for t in record.values()))
