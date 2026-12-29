"""Recalculate the cadence contrasts displayed in Figure 4 and Tables S5, S14, S20 and S22.
No case identifiers are written. Python 3.12, NumPy, pandas.
"""

import hashlib
import json
import os
from decimal import ROUND_HALF_EVEN, Decimal
from fractions import Fraction
from pathlib import Path

import numpy as np
import pandas as pd

out = Path(os.environ["JBME_PAIRED"])
out.mkdir(parents=True, exist_ok=True)
work = Path("work")


def read(x):
    return json.loads(x.read_text("utf-8-sig"))


def digest(x):
    return hashlib.sha256(x).hexdigest()


def H(i):
    return digest(json.dumps(["voisard", "participant", str(i)], separators=(",", ":")).encode())


draws = read(Path(__file__).with_name("draws.json"))
a = pd.read_csv(work / "clinical.csv")
a = a[a["split"] == "test"].sort_index().reset_index(drop=True)
m = read(work / "trace.json")
assert len(m) == len(a) == 3720
units = sorted(a.participant.unique(), key=H)
idx = {k: i for i, k in enumerate(units)}
n = len(units)
assert n == 183
B = np.random.default_rng([20261221, 0]).integers(0, n, (10000, n), dtype=np.uint32)
r0 = next(r for r in draws["rows"] if r["stream"] == 0)
assert digest(B.tobytes()) == r0["draws_sha256"]
assert digest(("\n".join(map(H, units)) + "\n").encode()) == r0["frame_sha256"]


def tick(x):
    z = np.array(x) * 100
    assert np.max(abs(z - np.rint(z))) < 1.0e-7
    return list(map(int, np.rint(z)))


def mid(x):
    z = sorted(x)
    length = len(z)
    if not length:
        return None
    return (
        (z[length // 2] + z[(length - 1) // 2]) / 2
        if isinstance(z[length // 2], Fraction)
        else Fraction(z[length // 2] + z[(length - 1) // 2], 2)
    )


def ref(t):
    ints = [j - i for i, j in zip(t, t[1:])]
    assert min(ints) > 0
    return [
        6000 / mid(ints),
        12000 / mid([v + w for v, w in zip(ints, ints[1:])]),
        Fraction(6000 * (len(t) - 1), t[-1] - t[0]),
    ]


def sensor(z):
    p = tick(z[0])
    iv = [j - i for i, j, ok in zip(p, p[1:], z[1]) if ok]
    assert len(iv) >= 3
    return [
        6000 / mid(iv),
        12000 / mid([a + b for a, b in zip(iv, iv[1:])]),
        Fraction(6000 * (len(p) - 1), p[-1] - p[0]),
    ]


def full(z, t):
    p = tick(z[0])
    return (
        len(p) == len(t) and all(abs(x - y) <= 15 for x, y in zip(p, t)) and all(z[1]) and all(z[2])
    )


rows = {}
sitematch = {"HE": set(), "LB": set()}
joint = {"HE": set(), "LB": set()}
for rec, row in zip(m, a.itertuples()):
    trial, seg, site, feet, left_right, base, guided, vga = rec
    assert (trial, seg, site) == (row.trial, row.segment, row.loc)
    t = tick(feet)
    v = ref(t)
    z = sensor(base)
    assert np.allclose(
        [float(x) for x in v[:2] + z[:2]],
        [row.R_step, row.R_stride, row.C_peak, row.C_peak_stride],
        atol=1.0e-8,
        rtol=0,
    )
    key = (idx[row.participant], trial, seg)
    iv = np.diff(t)
    flag = any(x == y for x, y in zip(left_right, left_right[1:])) or 5 * max(iv) >= 8 * np.median(
        iv
    )
    assert flag == row.ref_suspect
    d = rows.setdefault(
        key, {"who": key[0], "cohort": row.cohort, "foot": v, "flag": flag, "n": len(t)}
    )
    assert site not in d and v == d["foot"]
    d[site] = z
    if len(t) >= 4 and not flag and full(base, t):
        sitematch[site].add(key)
        if full(guided, t):
            joint[site].add(key)
assert len(rows) == 1860
ok = sitematch["HE"] & sitematch["LB"]
n1 = joint["HE"] & joint["LB"]
assert len(ok) == 160 and ok == n1
assert sum(rows[k]["cohort"] == "CVA" for k in ok) == 1 and len({k[0] for k in ok}) == 72
assert sum(rows[k]["n"] >= 10 for k in ok) == 153


def stat(est, x):
    z = x[np.isfinite(x)]
    lo, hi = np.quantile(z, [0.025, 0.975], method="linear")
    return [float(est), float(lo), float(hi)]


def participant(q, people):
    out = [[] for _ in range(n)]
    for v, k in zip(q, people):
        out[k].append(v)
    return [mid(g) for g in out]


def paired(x, y):
    return [b - a if a is not None else None for a, b in zip(x, y)]


def boot(x):
    q = np.array([float(v) if v is not None else np.nan for v in x])
    e = mid([u for u in x if u is not None])
    if np.isfinite(q).all():
        z = np.median(q[B], axis=1)
    else:
        z = np.nanmedian(q[B], axis=1)
    assert np.isfinite(z).all()
    return e, z


def rates(failed, people):
    v = np.bincount(people, weights=np.array(failed, float), minlength=n)
    den = np.bincount(people, minlength=n)
    resamp = (100 * v[B].sum(1)) / den[B].sum(1)
    return Fraction(100 * int(v.sum()), len(people)), resamp


def contrast(u, v):
    return u[0] - v[0], u[1] - v[1]


def bothstat(x, y):
    return stat(*contrast(x, y))


R = {}
for name, ss in [
    ("full", list(rows)),
    ("matched", sorted(ok)),
    ("clean", [k for k in rows if not rows[k]["flag"]]),
]:
    recs = [rows[k] for k in ss]
    people = [r["who"] for r in recs]
    R[name] = {"people": len(set(people)), "segments": len(ss)}
    for site in ["HE", "LB"]:
        siteout = R[name][site] = {}
        workstat = {}
        directions = {}
        orders = {}
        for ix, refname in enumerate(["step", "stride", "elapsed"]):
            e = [[abs(r[site][j] - r["foot"][ix]) for r in recs] for j in range(3)]
            person = [participant(v, people) for v in e]
            y = [boot(v) for v in person]
            sums = [rates([z > 5 for z in v], people) for v in e]
            pt = boot(paired(person[0], person[1]))
            directions[refname] = [
                int(x > 0) - int(x < 0) for x in paired(person[0], person[1]) if x is not None
            ]
            rr = contrast(sums[1], sums[0])
            segdiff = [b - a for a, b in zip(e[0], e[1])]
            alt = participant(segdiff, people)
            ds = boot(alt)
            orders[refname] = ds
            siteout[refname] = dict(
                step=stat(*y[0]),
                stride=stat(*y[1]),
                elapsed=stat(*y[2]),
                paired=stat(*pt),
                paired_rate=stat(*rr),
                paired_segment_first=stat(*ds),
                alternative_signs=[
                    sum(v is not None and (int(v > 0) - int(v < 0)) == sign for v in alt)
                    for sign in (-1, 0, 1)
                ],
                unrounded_segment_ties=sum(v == 0 for v in segdiff),
                rate_by_method=[stat(*t) for t in sums],
                counts=[sum(v > 5 for v in col) for col in e],
                subjects_by_delta=[
                    sum(
                        v is not None and np.sign(float(v)) == sign
                        for v in paired(person[0], person[1])
                    )
                    for sign in (-1, 0, 1)
                ],
            )
            workstat[refname] = (pt, rr)
            if name == "full" and site == "LB" and refname == "step":
                high = np.quantile(y[1][1], 0.975)
                assert high == 1.125
                i = int(0.975 * (len(B) - 1))
                s = np.sort(y[1][1])
                assert s[i] == s[i + 1] == 1.125
                source = [q for q in person[1] if q == Fraction(9, 8)]
                assert len(source) > 0
                R["endpoint_check"] = dict(
                    exact_numerator=9,
                    exact_denominator=8,
                    n_people=len(source),
                    interpolated_positions=[i + 1, i + 2],
                    numbers=[float(s[i]), float(s[i + 1])],
                    display=str(
                        Decimal("1.125").quantize(Decimal("0.01"), rounding=ROUND_HALF_EVEN)
                    ),
                )
        siteout["shift"] = bothstat(workstat["elapsed"][0], workstat["step"][0])
        siteout["rate_shift"] = bothstat(workstat["elapsed"][1], workstat["step"][1])
        siteout["segment_first_shift"] = bothstat(orders["elapsed"], orders["step"])
        dt = np.zeros((3, 3), int)
        for x, y in zip(directions["step"], directions["elapsed"]):
            dt[x + 1, y + 1] += 1
        assert (
            list(dt.sum(1)) == siteout["step"]["subjects_by_delta"]
            and list(dt.sum(0)) == siteout["elapsed"]["subjects_by_delta"]
        )
        siteout["direction_rows_step_columns_elapsed"] = dt.tolist()
        print(
            name,
            site,
            dt.tolist(),
            "step",
            np.round(siteout["step"]["paired"], 4),
            "elapsed",
            np.round(siteout["elapsed"]["paired"], 4),
            "change",
            np.round(siteout["shift"], 4),
        )
print("Verified 1.125:", R["endpoint_check"])
(out / "paired_check.json").write_text(json.dumps(R, indent=2, default=lambda x: x.item()), "utf8")


# Extended analytic check. All 183 participants, 1860 segments and both sites, with no additional selection.
# A reversal requires opposite strict signs under the two references; equality is a separate category.
# For s and t fixed and distinct, |s-r|=|t-r| precisely at r=(s+t)/2.
# Use exact rational cadences, independent of printed precision and floating-point tolerances.
outcome = {}
for site in ("HE", "LB"):
    data = list(rows.values())
    who = [entry["who"] for entry in data]
    E = {}
    tab = np.zeros((3, 3), int)
    same_est = 0
    midties = [0, 0]
    overlap = 0
    by_seg = []
    units_by_rev = []
    for name, i in [("step", 0), ("elapsed", 2)]:
        es = [abs(d[site][0] - d["foot"][i]) for d in data]
        et = [abs(d[site][1] - d["foot"][i]) for d in data]
        unit = paired(participant(es, who), participant(et, who))
        E[name] = dict(seg=paired(es, et), unit=unit)

    def sign(x):
        return int(x > 0) - int(x < 0)

    for k, d in enumerate(data):
        s, t = d[site][:2]
        a, b = d["foot"][0], d["foot"][2]
        cen = (s + t) / 2
        same_est += s == t
        pa = sign(E["step"]["seg"][k])
        pb = sign(E["elapsed"]["seg"][k])
        tab[pa + 1, pb + 1] += 1
        eq = pa == 0 or pb == 0
        midties[0] += s != t and a == cen
        midties[1] += s != t and b == cen
        direct = pa * pb < 0
        assert eq == (s == t or cen in (a, b))
        assert direct == (s != t and min(a, b) < cen < max(a, b))
        by_seg.append(int(direct))
        if direct:
            units_by_rev.append(d["who"])
    assert tab.sum() == len(data) == 1860
    Q = np.array(
        [int(sign(x) * sign(y) < 0) for x, y in zip(E["step"]["unit"], E["elapsed"]["unit"])]
    )
    assert int(Q.sum()) == 80 - int(site == "LB")
    share = stat(*rates(by_seg, who))
    prop = stat(100 * Q.mean(), 100 * Q[B].mean(1))

    def rev_mag(name):
        arr = E[name]["unit"]
        v = [abs(y) if ok else None for ok, y in zip(Q, arr)]
        return stat(*boot(v))

    counts = np.bincount(who, minlength=n)
    switches = np.bincount(who, weights=by_seg, minlength=n)
    assert (counts > 0).all()
    multiples = np.bincount(units_by_rev, minlength=n)
    outcome[site] = dict(
        n_participants=n,
        n_segments=len(data),
        participants_reversed=int(Q.sum()),
        participant_percent_ci=prop,
        participant_median_abs_gap_in_reversals={name: rev_mag(name) for name in E},
        segment_table_rows_step_cols_elapsed_stride_tie_step=tab.tolist(),
        same_sensor_estimates=same_est,
        midpoint_ties_distinct=midties,
        segments_reversed=sum(by_seg),
        segment_percent_ci=share,
        zero_within_segment_differences=[int(sum(t == 0 for t in E[i]["seg"])) for i in E],
        participants_with_a_reversed_segment=len(set(units_by_rev)),
        participants_reversed_without_any_segment_reversal=int(sum((multiples == 0) & (Q == 1))),
        participants_equal_weight_segment_reversal_pct=stat(
            100 * np.mean(switches / counts), 100 * (switches / counts)[B].mean(1)
        ),
        counts_per_subject=[int(min(counts)), int(np.median(counts)), int(max(counts))],
    )
print(json.dumps(outcome, indent=1))
(out / "switch_checks.json").write_text(json.dumps(outcome, indent=2), "utf8")
