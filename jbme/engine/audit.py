"""Development folds, matching, triplets and sensitivity analyses."""

import hashlib
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from waveforms import cache

out = Path(os.environ["JBME_CORE"])
out.mkdir(exist_ok=True)


def H(s):
    return hashlib.sha256(s.encode()).hexdigest()


cl = pd.read_csv(cache / "clinical.csv")
dev = cl[(cl.split == "dev") & (cl["loc"] == "HE")].copy()
test = cl[cl.split == "test"].copy()
assert not set(dev.participant) & set(test.participant)
assert (
    len(dev) == 842
    and dev.participant.nunique() == 77
    and len(test) == 3720
    and test.participant.nunique() == 183
)
keys = ["C_peak", "C_peak_stride", "C_ac", "Med3", "Med3g", "C_ags", "AGS65", "AGS75"]
fail = ~dev[keys].sub(dev.R_step, axis=0).abs().le(5 + 1e-9)
errs = dev[keys].sub(dev.R_step, axis=0).abs()
summary = []
for k in keys:
    summary.append(
        [
            k,
            errs[k].groupby(dev.participant).median().median(),
            (errs[k] > 5 + 1e-9).sum(),
            dev[k].isna().sum(),
            fail[k].sum(),
            *[(errs.loc[dev.cohort == g, k] > 5 + 1e-9).mean() * 100 for g in ("CVA", "RIL")],
        ]
    )
tab = pd.DataFrame(
    summary, columns="method typical large missing failed CVA_percent RIL_percent".split()
)
tab.to_csv(out / "development.csv", index=False)
print(tab.to_string(index=False))
fold = {}
for g, y in dev.groupby("cohort", sort=True):
    for who in sorted(y.participant.unique(), key=lambda s: H("P4-fold|" + s)):
        assert who not in fold
        fold[who] = len(fold) % 5 + 1
dev["fold"] = dev.participant.map(fold)
dev[["participant", "cohort", "trial", "segment", "fold", "R_step"] + keys].to_csv(
    cache / "reconstructed_dev.csv", index=False
)
scores = []
rank = []
for i in range(1, 6):
    val = dev.fold == i
    training = fail.loc[~val].sum()
    best = training.idxmin()
    assert not set(dev.participant[val]) & set(dev.participant[~val])
    scores.append(
        [
            i,
            dev.participant[val].nunique(),
            sum(val),
            best,
            (training == training.min()).sum(),
            fail.loc[val, best].sum(),
            fail.loc[val, "C_peak"].sum(),
            fail.loc[val, "C_ags"].sum(),
        ]
    )
    for k in keys:
        rank.append([i, k, sum(~val), training[k], sum(val), fail.loc[val, k].sum(), best == k])
pd.DataFrame(
    rank,
    columns="fold method training_n training_fail validation_n validation_fail selected".split(),
).to_csv(out / "rank.csv", index=False)
cv = pd.DataFrame(
    scores,
    columns="fold people segments winner n_tied winner_failed step_failed AGS_failed".split(),
)
print(cv.to_string(index=False))
cv.to_csv(out / "folds.csv", index=False)
assert cv.segments.sum() == 842 and cv.people.sum() == 77


def pairing(t, p):
    # DP, maximum cardinality followed by minimum L1 cost. Ties: diagonal, drop peak, drop reference.
    prev = [(0, 0.0, ())] * (len(p) + 1)
    for i, u in enumerate(t):
        cur = [(0, 0.0, ())]
        for j, v in enumerate(p):
            cand = [cur[-1], prev[j + 1]]
            q = prev[j]
            delta = round(abs(v - u) * 100)
            if delta <= 15:
                cand.insert(0, (q[0] - 1, q[1] + delta, q[2] + ((i, j),)))
            cur.append(min(cand, key=lambda z: z[:2]))
        prev = cur
    cost = np.rint(100 * abs(np.subtract.outer(t, p))).astype(int)
    r, s = linear_sum_assignment(np.where(cost <= 15, cost, 1000000.0))
    sel = cost[r, s]
    sel = sel[sel <= 15]
    assert len(sel) == -prev[-1][0] and np.isclose(sel.sum(), prev[-1][1])
    return dict(prev[-1][2])


def triplets(row):
    t, p, side = row["t"], row["p"], row["foot"]
    match = pairing(t, p)
    found = {}
    for i in range(len(t) - 2):
        if i not in match:
            continue
        j = match[i]
        if match.get(i + 1) != j + 1 or match.get(i + 2) != j + 2:
            continue
        if (
            not all(row["mask"][j : j + 2])
            or not t[i] < t[i + 1] < t[i + 2]
            or not side[i] == side[i + 2] != side[i + 1]
        ):
            continue
        delta = 10 * np.rint(100 * (np.array(p[j : j + 3]) - t[i : i + 3]))
        step = np.mean(abs(np.diff(delta)))
        stride = abs(delta[2] - delta[0])
        affected = np.array(side[i : i + 3]) == row["affected"]
        assert 0 < sum(affected) < 3
        contrast = np.mean(delta[affected]) - np.mean(delta[~affected])
        found[i] = [step, stride, stride - step, contrast]
    return found, len(match)


data = json.loads((cache / "stroke.json").read_text())
assert len(data) == 324
pairs = {(u["trial"], u["segment"], u["loc"]): u for u in data}
flow = []
measure = []
for (t, s, loc), row in pairs.items():
    if loc != "HE":
        continue
    other = pairs[t, s, "LB"]
    assert row["t"] == other["t"] and row["affected"] == other["affected"]
    p = row["participant"]
    he, nh = triplets(row)
    lb, nl = triplets(other)
    joint = sorted(he.keys() & lb.keys())
    strict = (
        not row["flag"]
        and nh == nl == len(row["t"]) == len(row["p"]) == len(other["p"])
        and all(row["mask"])
        and all(other["mask"])
    )
    flow.append(
        [
            p,
            t,
            s,
            row["flag"],
            len(row["t"]),
            nh,
            nl,
            len(row["p"]) - nh,
            len(other["p"]) - nl,
            bool(he),
            bool(lb),
            len(joint),
            strict,
        ]
    )
    if row["flag"] or not joint:
        continue
    disjoint = []
    for i in joint:
        if not disjoint or i >= disjoint[-1] + 3:
            disjoint.append(i)
    for sample, idx in [("common", joint), ("nonoverlap", disjoint)]:
        for site, z in [("HE", he), ("LB", lb)]:
            measure.append(
                [p, t, s, site, sample, len(idx), *np.median([z[i] for i in idx], axis=0)]
            )
f = pd.DataFrame(
    flow,
    columns="participant trial segment flag strikes HE_match LB_match HE_extra LB_extra HE_local LB_local common strict".split(),
)
assert len(f) == 162 and sum(f.strict) == 1 and f.participant.nunique() == 34
m = pd.DataFrame(
    measure, columns="participant trial segment loc sample n step stride delta side".split()
)
m.to_csv(cache / "local_timing.csv", index=False)
D = {}
pop = {}
saved = json.loads(Path(__file__).with_name("draws.json").read_text())["rows"]
for label, who, stream in [("CVA", f.participant, 3), ("All", test.participant, 0)]:
    pop[label] = sorted(
        who.unique(),
        key=lambda x: H(json.dumps(["voisard", "participant", x], separators=(",", ":"))),
    )
    n = len(pop[label])
    u = np.random.default_rng([20261221, stream]).integers(0, n, (10000, n), dtype=np.uint32)
    first = next(d for d in saved if d["stream"] == stream)
    assert (
        hashlib.sha256(u.tobytes()).hexdigest() == first["draws_sha256"]
        and H(
            "\n".join(
                H(json.dumps(["voisard", "participant", v], separators=(",", ":")))
                for v in pop[label]
            )
            + "\n"
        )
        == first["frame_sha256"]
    )
    D[label] = u
reported = []


def result(label, pt, reps, num, den):
    good = reps[np.isfinite(reps)]
    reported.append([label, pt, *np.quantile(good, [0.025, 0.975]), num, den, 10000 - len(good)])


def pct(label, df, numer, denom, group="CVA"):
    def count(values):
        return (
            pd.Series(np.asarray(values))
            .groupby(df.participant.to_numpy())
            .sum()
            .reindex(pop[group], fill_value=0)
            .to_numpy()
        )

    a, b = count(numer), count(denom)
    u = D[group]
    w = b[u].sum(1)
    result(
        label,
        100 * a.sum() / b.sum(),
        np.divide(100 * a[u].sum(1), w, out=np.full(len(w), np.nan), where=w > 0),
        a.sum(),
        b.sum(),
    )


for (site, sample), q in m.groupby(["loc", "sample"]):
    for k in ["step", "stride", "delta", "side"]:
        v = q.groupby("participant")[k].median().reindex(pop["CVA"]).to_numpy()
        result(
            site + "." + sample + "." + k,
            np.nanmedian(v),
            np.nanmedian(v[D["CVA"]], axis=1),
            q.n.sum(),
            np.isfinite(v).sum(),
        )
for g in ["All", "CVA"]:
    for s in ["HE", "LB"]:
        z = test[(test["loc"] == s) & ((test.cohort == g) | (g == "All"))].copy()
        for k, b in [
            ("raw_step", "C_peak"),
            ("raw_ags", "C_ags"),
            ("C_peak_stride", "C_peak"),
            ("C_ags", "C_peak"),
        ]:

            def fl(col):
                return (~(z[col] - z.R_step).abs().le(5 + 1e-9)).astype(int)

            a, base = fl(k), fl(b)
            one = np.ones(len(z), int)
            for tag, v in [
                ("failure", a),
                ("change", a - base),
                ("new", a * (1 - base)),
                ("corrected", base * (1 - a)),
                ("missing", z[k].isna()),
            ]:
                pct(g + "." + s + "." + k + "." + tag, z, v, one, g)
for s in ["HE", "LB"]:
    pct("CVA." + s + ".missed", f, f.strikes - f[s + "_match"], f.strikes)
    pct("CVA." + s + ".extra", f, f[s + "_extra"], f[s + "_match"] + f[s + "_extra"])
    pct("CVA." + s + ".recall", f, f[s + "_match"], f.strikes)
    pct("CVA." + s + ".precision", f, f[s + "_match"], f[s + "_match"] + f[s + "_extra"])
cohort = test[(test["loc"] == "HE") & (test.cohort == "CVA")].merge(
    f, on=["participant", "trial", "segment"], validate="1:1"
)
assert cohort.flag.equals(cohort.ref_suspect)
included = (~cohort.flag) & (cohort.common > 0)
for label, sel in [
    ("all", np.ones(len(f), bool)),
    ("unflagged", ~cohort.flag),
    ("HEonly_eligible", (~cohort.flag) & cohort.HE_local),
    ("LBonly_eligible", (~cohort.flag) & cohort.LB_local),
    ("common", included),
    ("not_common", ~included),
    ("strict", cohort.strict),
]:
    y = cohort[sel]
    step = abs(y.C_peak - y.R_step) > 5 + 1e-9
    print(label, len(y), y.participant.nunique(), step.sum())
    if label == "all":
        flowout = []
    flowout.append(
        [
            label,
            len(y),
            y.participant.nunique(),
            int(step.sum()),
            int((abs(y.C_ags - y.R_step) > 5 + 1e-9).sum()),
            int((y.sr >= 0.7).sum()),
        ]
    )
pd.DataFrame(
    flowout, columns="stage segments people HE_step_large HE_AGS_large HE_retained".split()
).to_csv(out / "stroke_flow.csv", index=False)
r = pd.DataFrame(reported, columns="id estimate lower upper numerator denominator invalid".split())
r.to_csv(out / "new_results.csv", index=False)
print(
    r[r.id.str.contains("common|recall|precision|change|raw.*failure")]
    .round(3)
    .to_string(index=False)
)

# Added after the first P4 split: assess sensitivity, never change the frozen estimator.
byid = fail.groupby(dev.participant).sum()
people = dev[["participant", "cohort"]].drop_duplicates()
selected = []
repeats = []
for rep in range(200):
    members = []
    for g, y in people.groupby("cohort"):
        members.extend(sorted(y.participant, key=lambda s: H(f"P4-repeat|{rep}|{s}")))
    q = byid.loc[members].values
    total = q.sum(0)
    oof = 0
    for j in range(5):
        hold = q[j::5].sum(0)
        train = total - hold
        win = train.argmin()
        selected.append([rep, j + 1, keys[win], int((train == train.min()).sum()), int(hold[win])])
        oof += hold[win]
    repeats.append(oof)
repeated = pd.DataFrame(selected, columns="repeat fold winner tied validation_failed".split())
repeated.to_csv(out / "sensitivity.csv", index=False)
print(
    "sensitivity",
    repeated.winner.value_counts().to_dict(),
    "ties",
    (repeated.tied > 1).sum(),
    "OOF failures",
    np.quantile(repeats, [0, 0.5, 1]),
)
sensitivity = []
for loc in ["HE", "LB"]:
    y = test[test["loc"] == loc]
    for baseline, k in [("C_peak", "raw_step"), ("C_ags", "raw_ags")]:
        assert not y[[k, baseline]].isna().any().any()
        diff = abs(y[k] - y[baseline])
        old = abs(y[baseline] - y.R_step) > 5 + 1e-9
        new = abs(y[k] - y.R_step) > 5 + 1e-9
        sensitivity.append(
            [
                loc,
                k,
                int(old.sum()),
                int(new.sum()),
                int((old != new).sum()),
                np.median(diff),
                np.quantile(diff, 0.95),
                max(diff),
            ]
        )
pd.DataFrame(sensitivity, columns="site method original raw changed median p95 max".split()).to_csv(
    out / "packets.csv", index=False
)
