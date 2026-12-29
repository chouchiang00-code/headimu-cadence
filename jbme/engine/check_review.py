"""Local, exploratory audit of the two reference definitions in short clinical walks.
Does not create manuscript figures. Writes only aggregate/deidentified results.
Use the estimates rebuilt by the preceding steps.
"""

import hashlib
import itertools
import json
import os
import sys
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path

import numpy as np
import pandas as pd
from calibrate import split_digest

P = Path.cwd()
W = P / "work"
out = Path(os.environ["JBME_CLINICAL_TABLES"])
out.mkdir(exist_ok=True, parents=True)
qcpath = P / "qc_trials.csv"


def sha(x):
    return hashlib.sha256(x).hexdigest()


def load(f):
    return json.loads(f.read_text("utf-8-sig"))


def hid(i):
    return sha(json.dumps(["voisard", "participant", str(i)], separators=(",", ":")).encode())


# Switches can depend on exact ties. Reconstruct 100-Hz sample counts and
# evaluate baseline cadence with rational arithmetic until the bootstrap.
def ticks(sec):
    z = np.asarray(sec) * 100
    assert np.abs(z - z.round()).max() < 1e-7
    y = list(map(int, z.round()))
    assert all(t > s for s, t in itertools.pairwise(y))
    return y


def med(x):
    s = sorted(x)
    n = len(s)
    assert n
    return (s[n // 2] + s[(n - 1) // 2]) * F(1, 2)


def estimates(t, mask=None):
    iv = [b - a for a, b in itertools.pairwise(t)]
    if mask is not None:
        assert len(mask) == len(iv)
        iv = [i for i, b in zip(iv, mask) if b]
    assert len(iv) >= 3 and min(iv) > 0
    return [
        F(6000) / med(iv),
        F(12000) / med([a + b for a, b in itertools.pairwise(iv)]),
        F(6000 * (len(t) - 1), t[-1] - t[0]),
    ]


def paired(e0, e1):
    return [b - a for a, b in zip(e0, e1, strict=True)]


def signs(x):
    return np.array([(v > 0) - (v < 0) for v in x], dtype=int)


def bools(x):
    return np.asarray(x, dtype=bool)


def farr(x):
    return np.asarray([float(v) for v in x])


def si(x):
    return int(np.sum(x))


def status(x):
    return [si(x < 0), si(x == 0), si(x > 0)]


def txt(d):
    return (
        json.dumps(d, indent=2, ensure_ascii=False, allow_nan=False, default=lambda v: v.item())
        + "\n"
    )


def csv(d, name):
    pd.DataFrame(d).to_csv(
        out / (name + ".csv"), index=False, float_format="%.8f", encoding="utf-8-sig"
    )


def ci(x):
    return list(map(float, np.quantile(x, [0.025, 0.975])))


def interval(x, c):
    return [float(x)] + ci(c)


files = [
    W / "clinical.csv",
    W / "trace.json",
    W / "ionescu.csv",
    Path(__file__).with_name("draws.json"),
    qcpath,
]
manifest = {x.name: sha(x.read_bytes()) for x in files}

assert (
    split_digest(pd.read_csv(qcpath))
    == "2b92200518152bc88662221d010e604d78524c98ff68fc0d6f68090490b83eb1"
)
cl = pd.read_csv(files[0]).query("split=='test'").reset_index(drop=True)
trace = load(files[1])
det = pd.read_csv(files[2]).set_index(["trial", "segment", "loc"])
qc = (
    pd.read_csv(qcpath, usecols=["trial", "participant", "cohort", "visit", "exclusion", "set"])
    .query("set=='test' and exclusion.isna()")
    .set_index("trial")
)
assert det.index.is_unique and qc.index.is_unique
assert len(cl) == len(trace) == 3720 and len(qc) == 930
assert set(qc.index) == set(cl.trial)
rec = {}
for r, z in zip(cl.itertuples(), trace, strict=True):
    trial, seg, site, t, side, base, _, vga = z
    assert (r.trial, r.segment, r.loc) == (trial, seg, site)
    assert qc.at[trial, "participant"] == r.participant and qc.at[trial, "cohort"] == r.cohort
    ft = ticks(t)
    ref = estimates(ft)
    peaks = ticks(base[0])
    pred = estimates(peaks, base[1])
    assert np.allclose(
        farr(ref[:2] + pred[:2]),
        [r.R_step, r.R_stride, r.C_peak, r.C_peak_stride],
        rtol=0,
        atol=1e-8,
    )
    key = (trial, seg)
    row = rec.setdefault(
        key,
        {
            "foot_times": ft,
            "pid": r.participant,
            "visit": (r.participant, int(qc.at[trial, "visit"])),
            "cohort": r.cohort,
            "ref": ref,
            "vga": vga,
            "flag": r.ref_suspect,
        },
    )
    assert row["ref"] == ref and row["pid"] == r.participant and site not in row
    row[site] = pred
    row[site + "sr"] = r.sr
    row[site + "ags"] = r.C_ags
    row[site + "ion"] = det.at[(trial, seg, site), "Ionescu_stride"]
    row[site + "lag"] = (
        max(abs(u - v) for u, v in zip(ft, peaks))
        if (
            len(ft) == len(peaks)
            and len(ft) >= 4
            and not r.ref_suspect
            and all(base[1])
            and all(base[2])
        )
        else np.inf
    )
rows = list(rec.values())
n = len(rows)
assert n == 1860 and all("HE" in r and "LB" in r for r in rows)
N = 183
who = sorted({r["pid"] for r in rows}, key=hid)
ix = {h: k for k, h in enumerate(who)}
p = np.array([ix[r["pid"]] for r in rows])
assert len(who) == N
vis = [r["visit"] for r in rows]
ids = [np.flatnonzero(p == q) for q in range(N)]
assert len(set(vis)) == 231
group = np.array([rows[k[0]]["cohort"] for k in ids])
assert all(group[j] == d["cohort"] for j, d in zip(p, rows))
schedule = load(Path(__file__).with_name("draws.json"))


# Draws use the original hashed participant order and archived random stream.
def design(g):
    name = "overall_test" if g == "All" else "cohort_" + g
    which = np.flatnonzero(np.ones(N, bool) if g == "All" else group == g)
    hashes = next(v for v in schedule["rows"] if v["scope"] == name)
    size = len(which)
    draws = np.random.default_rng([20261221, schedule["generator"]["scopes"][name]]).integers(
        0, size, (10000, size), dtype=np.uint32
    )
    assert sha(draws.tobytes()) == hashes["draws_sha256"]
    assert sha(("\n".join(hid(who[k]) for k in which) + "\n").encode()) == hashes["frame_sha256"]
    return which, draws


designs = {g: design(g) for g in ["All"] + sorted(set(group))}
B = designs["All"][1]


def by_person(q):
    return [med([q[k] for k in x]) for x in ids]


def bootmed(q):
    x = farr(q)
    return med(q), np.median(x[B], axis=1)


def weight_matrix(g):
    which, draw = designs[g]
    w = np.zeros((len(draw), N), dtype=np.int32)
    np.add.at(w, (np.arange(len(draw))[:, None], which[draw]), 1)
    return w


wt = {g: weight_matrix(g) for g in ["All", "CVA"]}


# Ratio of resampled totals. Count every copy of a drawn participant and keep
# all of that participant's observations together, also when resampling a subgroup.
def prop(x, mask=None, g="All"):
    a = np.asarray(x, int)
    mask = np.ones(n, bool) if mask is None else np.asarray(mask, bool)
    if g != "All":
        mask = mask & (group[p] == g)
    num = np.bincount(p, weights=a * mask, minlength=N).astype(np.int32)
    den = np.bincount(p, weights=mask, minlength=N).astype(np.int32)
    bot = wt[g] @ den
    assert np.min(bot) > 0
    return 100 * num.sum() / den.sum(), 100.0 * (wt[g] @ num) / bot


def pc(x, mask=None, g="All"):
    return interval(*prop(x, mask, g))


refnames = ["step", "stride", "elapsed"]
outputs = ["step", "stride"]
# Preserve the sensor/segment pairing until the requested summary is formed.
# In arrays of directional counts the order is stride closer, tie, step closer.
errors = {}
sites = {}
central = {}
label = []
flips = []
tail = []
magnitudes = []
for s in ["HE", "LB"]:
    central[s] = {}
    contrasts = []
    for j, name in enumerate(refnames):
        e0, e1 = err = [[abs(r[s][k] - r["ref"][j]) for r in rows] for k in range(2)]
        errors[s, name] = err
        if j == 0:
            sites[s] = by_person(e0)
        m0, m1 = by_person(e0), by_person(e1)
        ac = paired(m0, m1)
        sc = paired(e0, e1)
        dc = by_person(sc)
        t0, t1 = bootmed(m0), bootmed(m1)
        ma = bootmed(ac)
        mc = bootmed(dc)
        contrasts.append(ma)
        central[s][name] = {
            "typical_step": interval(*t0),
            "typical_stride": interval(*t1),
            "marginal_difference": interval(t1[0] - t0[0], t1[1] - t0[1]),
            "paired_participant": interval(*ma),
            "paired_segment_first": interval(*mc),
            "directions_marginal_by_participant": status(signs(ac)),
            "directions_segment_first_by_participant": status(signs(dc)),
            "directions_raw_segments": status(signs(sc)),
        }
        if j == 0:
            ac0, sc0 = ac, sc
        if j == 2:
            for lev, v0, v1 in [("person", ac0, ac), ("segment", sc0, sc)]:
                flip = signs(v0) * signs(v1) == -1
                if lev == "segment":
                    cross = bools(
                        [
                            (2 * r["ref"][0] - sum(r[s][:2])) * (2 * r["ref"][2] - sum(r[s][:2]))
                            < 0
                            and r[s][0] != r[s][1]
                            for r in rows
                        ]
                    )
                    assert np.array_equal(cross, flip)
                for tol in [F(0), F(1, 2), F(1), F(2), F(5)]:
                    rev = flip & bools([min(abs(a), abs(b)) > tol for a, b in zip(v0, v1)])
                    stat = (
                        pc(rev)
                        if lev == "segment"
                        else interval(100 * rev.mean(), 100 * rev[B].mean(axis=1))
                    )
                    magnitudes.append(
                        {
                            "site": s,
                            "unit": lev,
                            "both_absolute_gaps_strictly_over": float(tol),
                            "switches": si(rev),
                            "total": len(rev),
                            "pct": stat[0],
                            "lo": stat[1],
                            "hi": stat[2],
                        }
                    )
            flipped = signs(ac0) * signs(ac) == -1
            norev = np.array([not flip[z].any() for z in ids])
            unchanged = np.array([all(sc0[z] == sc[z] for z in zz) for zz in ids])
            central[s]["changes"] = {
                "reversed": si(flipped),
                "segments_reversed": si(flip),
                "without_segment_reversal": si(flipped & norev),
                "unchanged_all_differences": si(flipped & unchanged),
            }
        # In this comparison the reference stays fixed. The algorithm changes.
        for cutoff in [3, 5, 10]:
            f0, f1 = [bools([v > cutoff for v in col]) for col in err]
            mid = pc(f1.astype(int) - f0.astype(int))
            tail.append(
                {
                    "site": s,
                    "reference": name,
                    "tolerance": cutoff,
                    "step_large": si(f0),
                    "stride_large": si(f1),
                    "resolved": si(f0 & ~f1),
                    "new": si(f1 & ~f0),
                    "diff_pp": mid[0],
                    "lo": mid[1],
                    "hi": mid[2],
                }
            )
    central[s]["shift"] = interval(
        contrasts[2][0] - contrasts[0][0], contrasts[2][1] - contrasts[0][1]
    )

    # Here only the reference changes. Each individual reading stays fixed.
    for k, o in enumerate(outputs):
        for cutoff in [3, 5, 10]:
            m, e = [bools([v > cutoff for v in errors[s, ref][k]]) for ref in ["step", "elapsed"]]
            rms = m & ~e
            added = e & ~m
            changed = m ^ e
            for g in ["All", "CVA"]:
                groupmask = np.ones(n, bool) if g == "All" else group[p] == g
                sw = pc(changed, g=g)
                net = pc(e.astype(int) - m.astype(int), g=g)
                assert si(changed & groupmask) == si(rms & groupmask) + si(added & groupmask)
                label.append(
                    {
                        "site": s,
                        "algorithm": o,
                        "cohort": g,
                        "tolerance": cutoff,
                        "all_segments": si(groupmask),
                        "large_step_ref": si(m & groupmask),
                        "large_elapsed_ref": si(e & groupmask),
                        "large_to_within": si(rms & groupmask),
                        "within_to_large": si(added & groupmask),
                        "changed": si(changed & groupmask),
                        "segments_pct": sw[0],
                        "lo": sw[1],
                        "hi": sw[2],
                        "people_with_any_change": len(set(p[changed & groupmask])),
                        "net_pp": net[0],
                        "net_lo": net[1],
                        "net_hi": net[2],
                        "both_large": si(m & e & groupmask),
                        "both_within": si((~m) & (~e) & groupmask),
                    }
                )
            if cutoff == 5:
                clean = bools([not row["flag"] for row in rows])
                eq = 100 * np.array([changed[zz].mean() for zz in ids])
                flips.append(
                    {
                        "site": s,
                        "algorithm": o,
                        "clean_n": si(clean),
                        "clean_changed": si(clean & changed),
                        "pct_clean": pc(changed, clean),
                        "pct_equal_person_weight": interval(np.mean(eq), np.mean(eq[B], axis=1)),
                        "exactly_five": [
                            sum(v == 5 for v in errors[s, ref][k]) for ref in ["step", "elapsed"]
                        ],
                    }
                )
csv(label, "reference_reclassification")
csv(magnitudes, "reversal_size")
csv(tail, "algorithm_comparison")
(out / "paired.json").write_text(txt(central), "utf-8")
(out / "reclassification_sensitivity.json").write_text(txt(flips), "utf-8")
# A3. Same cluster resampling unit and percentile procedure, different sampling frames.
site_diff = paired(sites["LB"], sites["HE"])
cistat = []
for g, (which, draws) in designs.items():
    values = [site_diff[k] for k in which]
    arr = farr(values)
    a, b, c = interval(med(values), np.median(arr[draws], axis=1))
    m = len(values) // 2
    cistat.append(
        {
            "cohort": g,
            "n": len(which),
            "segments": sum(len(ids[k]) for k in which),
            "negative": si(arr < 0),
            "equal": si(arr == 0),
            "positive": si(arr > 0),
            "le_point_one": si(abs(arr) <= 0.1),
            "estimate": a,
            "lo": b,
            "hi": c,
            "near_center_left": sorted(arr)[m - 1],
            "near_center_right": sorted(arr)[m + 1],
        }
    )
csv(cistat, "site_bootstrap")
# A4 and B5. Fixed original SR threshold; no changes to calibration or detector parameters.
scr = []
ags = farr([r["HEags"] for r in rows])
ion = farr([r["HEion"] for r in rows])
ref = farr([r["ref"][0] for r in rows])
assert np.isfinite(ags).all() and np.isfinite(ion).all()
post = group[p] == "CVA"
sr = farr([r["HEsr"] for r in rows])


def outcomes(x, gmask):
    sel = np.flatnonzero(gmask)
    zz = np.flatnonzero(x & gmask)
    return len(set(p[sel])) - len(set(p[zz])), len({vis[i] for i in sel}) - len(
        {vis[i] for i in zz}
    )


def large(x):
    return (abs(x - ref) > 5) & ~np.isclose(abs(x - ref), 5, atol=1e-8, rtol=0)


flags = {
    "step": bools([v > 5 for v in errors["HE", "step"][0]]),
    "stride": bools([v > 5 for v in errors["HE", "step"][1]]),
    "AGS": large(ags),
    "Ionescu stride": large(ion),
}
assert [si(mask) for mask in flags.values()] == [169, 126, 124, 108]
for g in ["All", "CVA"]:
    sel = group[p] == g if g != "All" else np.ones(n, bool)
    for theta in [None, 0.5, 0.7]:
        keep = (sr >= theta) if theta is not None else np.ones(n, bool)
        keepg = keep & sel
        np0, nv0 = outcomes(keep, sel)
        for est, err in flags.items():
            ok = keep & ~err
            usable = pc(ok, g=g)
            conditional = pc(~err, mask=keep, g=g)
            diff = pc(ok.astype(int) - (keep & ~flags["AGS"]).astype(int), g=g)
            npu, nvu = outcomes(ok, sel)
            scr.append(
                {
                    "site": "HE",
                    "cohort": g,
                    "SR": "all" if theta is None else theta,
                    "algorithm": est,
                    "segments": si(sel),
                    "retained": si(keepg),
                    "large_in_retained": si(err & keepg),
                    "usable": si(ok & sel),
                    "conditional_pct": conditional[0],
                    "conditional_lo": conditional[1],
                    "conditional_hi": conditional[2],
                    "usable_pct": usable[0],
                    "usable_lo": usable[1],
                    "usable_hi": usable[2],
                    "usable_minus_AGS_pp": diff[0],
                    "diff_lo": diff[1],
                    "diff_hi": diff[2],
                    "visits": len({vis[i] for i in np.flatnonzero(sel)}),
                    "visits_none": nv0,
                    "visits_none_within": nvu,
                    "people": len(set(p[sel])),
                    "people_none": np0,
                    "people_none_within": npu,
                    "removed_within": si(sel & ~keep & ~err),
                    "removed_large": si(sel & ~keep & err),
                }
            )
csv(scr, "screening_fixed_rule")
vga = (
    pd.to_numeric(pd.Series([r["vga"] for r in rows]), errors="coerce")
    .clip(upper=3)
    .fillna(-1)
    .to_numpy()
)
vga_rows = []
none = defaultdict(int)
strata = defaultdict(int)
K = sr >= 0.7
for lev in [0, 1, 2, 3, -1]:
    mask = vga == lev
    for i in set(p[mask]):
        strata[i] += 1
    for i in set(p[mask]) - set(p[mask & K]):
        none[i] += 1
    vga_rows.append(
        {
            "VGA": "Missing" if lev == -1 else str(lev) if lev != 3 else "3+",
            "segments": si(mask),
            "people": len(set(p[mask])),
            "none": len(set(p[mask]) - set(p[mask & K])),
        }
    )
vga_stats = {
    "strata": vga_rows,
    "multiple_strata": sum(v >= 2 for v in strata.values()),
    "none_in_any_stratum_distinct": len(none),
    "none_at_least_two_strata": sum(v >= 2 for v in none.values()),
    "no_result_in_one_but_somewhere_else": len(set(none) & set(p[K])),
    "no_result_in_all": N - len(set(p[K])),
}
(out / "VGA.json").write_text(txt(vga_stats), "utf8")
timing = []
for eps in [5, 10, 15]:
    both = bools([max(r["HElag"], r["LBlag"]) <= eps for r in rows])
    timing.append(
        {
            "samples": eps,
            "segments": si(both),
            "people": len(set(p[both])),
            "stroke_segments": si(both & post),
        }
    )
assert timing[-1]["segments"] == 160
csv(timing, "strict_matching")
assert si(K) == 1528 and si(K & post) == 60
assert [si(K & post & ~mask) for mask in flags.values()] == [54, 57, 59, 58]
assert vga_stats["no_result_in_all"] == 24
(out / "inputs.json").write_text(
    txt(
        {
            "environment": [sys.version, np.__version__, pd.__version__],
            "input_sha256": manifest,
            "clusters": len(who),
            "segments": n,
            "draws": len(B),
        }
    ),
    "utf8",
)
print(
    "PASS. Matched 1,860 test segments, 183 participants and all resampling frames. Aggregate outputs only."
)


# Additional checks on reclassification. Retain subject clusters; labels use exact ratios.
recheck = []
for side in ["HE", "LB"]:
    e0, e2 = errors[side, "step"][1], errors[side, "elapsed"][1]
    a1 = np.array([v > 5 for v in e0])
    a2 = np.array([v > 5 for v in e2])
    clean = np.array([not row["flag"] for row in rows])
    matched = np.array([max(row["HElag"], row["LBlag"]) <= 15 for row in rows])
    for g in ["All", "CVA"]:
        gm = np.ones(n, bool) if g == "All" else group[p] == g
        for typ, sub in [
            ("all", np.ones(n, bool)),
            ("unflagged", clean),
            ("flagged", ~clean),
            ("both_sites_fully_matched", matched),
        ]:
            mask = sub & gm
            # Suppress confidence intervals for very sparse strata.
            c = (
                pc(a1 ^ a2, sub, g)
                if len(set(p[mask])) > 15
                else [100 * si((a1 ^ a2) & mask) / si(mask), None, None]
            )
            recheck.append(
                {
                    "site": side,
                    "subgroup": g,
                    "subset": typ,
                    "n": si(mask),
                    "people": len(set(p[mask])),
                    "within_both": si(mask & ~a1 & ~a2),
                    "large_both": si(mask & a1 & a2),
                    "large_to_within": si(mask & a1 & ~a2),
                    "within_to_large": si(mask & ~a1 & a2),
                    "any_switch": si(mask & (a1 ^ a2)),
                    "pct": c[0],
                    "lo": c[1],
                    "hi": c[2],
                }
            )
    if side == "HE":

        def gap(q):
            return abs(rows[q]["ref"][0] - rows[q]["ref"][2])

        pool = sorted(np.flatnonzero((a1 ^ a2) & clean), key=gap)
        assert len(pool) == 94
        i = pool[(len(pool) - 1) // 2]
        meta = rows[i]
        times = meta["foot_times"]
        assert estimates(times) == meta["ref"]
        example = {
            "selection": "Lower of two central observations by absolute difference of reference rates among 94 unflagged HE two-interval reclassifications.",
            "rank": (len(pool) + 1) // 2,
            "foot_events": len(times),
            "intervals": len(times) - 1,
            "median_s": float(med(np.diff(times).tolist()) / 100),
            "duration_s": (times[-1] - times[0]) / 100,
            "recorded_two_interval_cadence": float(meta["HE"][1]),
            "foot_step": float(meta["ref"][0]),
            "foot_elapsed": float(meta["ref"][2]),
            "ae_step": float(e0[i]),
            "ae_elapsed": float(e2[i]),
        }
        (out / "example.json").write_text(txt(example), "utf-8")
csv(recheck, "label_subsets")
# Verify visit denominators against reference choice at the fixed SR>=0.7 screen.
new_screen = []
for g in ["All", "CVA"]:
    sel = group[p] == g if g != "All" else np.ones(n, bool)
    ref2 = farr([r["ref"][2] for r in rows])
    for k, x in [
        ("step", farr([r["HE"][0] for r in rows])),
        ("stride", farr([r["HE"][1] for r in rows])),
        ("AGS", ags),
        ("Ionescu stride", ion),
    ]:
        ok1 = sel & K & ~flags[k]
        ok2 = sel & K & (abs(x - ref2) <= 5 + 1e-8)

        def vs(b):
            return {vis[j] for j in np.flatnonzero(b)}

        new_screen.append(
            {
                "cohort": g,
                "estimator": k,
                "segments": si(sel),
                "retained": si(sel & K),
                "within_step": si(ok1),
                "within_elapsed": si(ok2),
                "changed": si(ok1 ^ ok2),
                "visits": len(vs(sel)),
                "visits_retained": len(vs(sel & K)),
                "visits_any_within_step": len(vs(ok1)),
                "visits_any_within_elapsed": len(vs(ok2)),
                "visits_changed": len(vs(ok1) ^ vs(ok2)),
            }
        )
csv(new_screen, "screening_two_references")
dufile = P / "events/duo_extra.csv"
du = pd.read_csv(dufile)
assert len(du) == 797 and du["sub"].nunique() == 16
assert du[["B0_peak", "C_stride", "C_ref", "R_elapsed"]].notna().all().all()
duo = {}
for k in ["B0_peak", "C_stride"]:
    e = [abs(du[k] - du[h]) for h in ["C_ref", "R_elapsed"]]
    assert min(abs(e[0] - 5).min(), abs(e[1] - 5).min()) > 0.001
    duo[k] = {
        "n": len(du),
        "people": 16,
        "step_large": si(e[0] > 5),
        "elapsed_large": si(e[1] > 5),
        "changed": si((e[0] > 5) ^ (e[1] > 5)),
    }
for h in ["C_ref", "R_elapsed"]:
    mae = [abs(du[k] - du[h]).groupby(du["sub"]).median() for k in ["B0_peak", "C_stride"]]
    duo["participant_median_difference_" + h] = float((mae[1] - mae[0]).median())
duo["sha256"] = sha(dufile.read_bytes())
(out / "DUO_check.json").write_text(txt(duo), "utf-8")

print("PASS. Stratified totals and visit denominators checked.")


# Cross-tabulate two different events: disagreement between the foot targets
# and reclassification of a fixed wearable estimate. Keep all ties exact.
gap_check = []
for site in ("HE", "LB"):
    for group_name in ("All", "CVA"):
        selected = [r for r in rows if group_name == "All" or r["cohort"] == group_name]
        for method_index, method in enumerate(("step", "stride")):
            for large_gap in (False, True):
                selected_gap = [
                    r for r in selected if (abs(r["ref"][0] - r["ref"][2]) > 5) == large_gap
                ]
                before = bools([abs(r[site][method_index] - r["ref"][0]) > 5 for r in selected_gap])
                after = bools([abs(r[site][method_index] - r["ref"][2]) > 5 for r in selected_gap])
                gap_check.append(
                    {
                        "site": site,
                        "sample": group_name,
                        "estimator": method,
                        "foot_gap_over_5": int(large_gap),
                        "n": len(selected_gap),
                        "within_to_large": si(after & ~before),
                        "large_to_within": si(before & ~after),
                        "changed": si(before ^ after),
                        "unchanged": si(before == after),
                    }
                )
csv(gap_check, "gap_crossings")
print("Calculated reference gaps and transitions using exact fractions.")
