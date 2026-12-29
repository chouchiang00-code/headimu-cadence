"""Recalculate event-based clinical classifications with integer ticks and fractions.
For the head-only check use the same motion/turn detector, enumerate all possible
assignments for each walk, and recalculate peak estimates without the cadence module.
"""

import csv
import json
import os
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from itertools import product
from pathlib import Path
from statistics import median

import numpy as np
from scipy.signal import find_peaks
from waveforms import bp, cache, offline

project = Path.cwd()
pr = Path("events")
pr.mkdir(exist_ok=True)
out = Path(os.environ["JBME_REVIEW"])
out.mkdir(parents=True, exist_ok=True)

record = json.loads((out / "checks.json").read_text("utf8"))


def r(x):
    return list(csv.DictReader(x.open(encoding="utf-8-sig")))


table = [t for t in r(cache / "clinical.csv") if t["split"] == "test"]
targets = {}
refs = {}
locs = defaultdict(dict)
groups = defaultdict(list)
h = {(x["trial"], x["segment"]): x for x in r(pr / "head_clin.csv")}
cnt = Counter()
den = Counter()
med = defaultdict(lambda: defaultdict(list))
ties = Counter()
classified = 0


def collect(label, x, y, crit=5):
    global classified
    diff = abs(x - y)
    if diff == crit:
        ties[label] += 1
    cnt[label] += int(diff > crit)
    den[label] += 1
    classified += 1


def calc(t, ok=None):
    ticks = list(map(int, t))
    assert all(a < b for a, b in zip(ticks, ticks[1:]))
    spans = [b - a for a, b in zip(ticks, ticks[1:])]
    if ok is not None:
        spans = [x for x, y in zip(spans, ok) if y]
    step = Fr(6000) / Fr(median(spans)) if len(spans) > 1 else None
    stride = (
        Fr(12000) / Fr(median([u + v for u, v in zip(spans, spans[1:])]))
        if len(spans) > 2
        else None
    )
    return dict(
        step=step,
        stride=stride,
        elapsed=Fr(6000 * (len(ticks) - 1), ticks[-1] - ticks[0]) if len(ticks) > 1 else None,
    )


traces = json.loads((cache / "trace.json").read_text(encoding="utf8"))
assert len(table) == len(traces) == 3720
for row, rec in zip(table, traces):
    tr, seg, location, t, feet, pk, guide, vga = rec
    key = (row["trial"], row["segment"])
    assert key == (tr, str(seg)) and location == row["loc"]
    lag = 7 if location == "HE" else 10
    assert max(abs(x * 100 - round(x * 100)) for x in t + pk[0]) < 1e-6
    r0 = calc([round(x * 100) for x in t])
    v = calc([round(x * 100) + lag for x in pk[0]], pk[1])
    if key in refs:
        assert refs[key] == r0
    refs[key] = r0
    locs[key][location] = v
    if location == "HE":
        groups[tr].append((float(row["start"]), float(row["end"]), key))
        collect("All.foot.gt5", r0["step"], r0["elapsed"])
    for what, est in [("step", "C_peak"), ("stride", "C_peak_stride")]:
        assert abs(float(v[what]) - float(row[est])) < 1e-8
        for cutoff in [3, 10]:
            collect(f"All.{location}.cut.{cutoff}.{what}", v[what], r0["step"], cutoff)
    for ref, a in r0.items():
        for step, b in v.items():
            tag = f"All.{location}.{ref}.{step}"
            collect(tag + ".risk", a, b)
            med[tag][row["participant"]].append(abs(a - b))
assert len(locs) == len(h) == 1860 and len(groups) == 930
for key, x in locs.items():
    for m in ["step", "stride"]:
        collect(f"All.{m}.site.gt5", x["HE"][m], x["LB"][m])
for k, v in med.items():
    m = {p: median(e) for p, e in v.items()}
    assert len(m) == 183 and abs(float(median(m.values())) - record[k + ".typ"]["v"]) < 1e-8
    if k.endswith(".stride"):
        pref = k.rsplit(".", 1)[0]
        value = median([v - median(med[pref + ".step"][p]) for p, v in m.items()])
        assert abs(float(value) - record[pref + ".stride_step.typ"]["v"]) < 1e-8


def estimate(x, v, left_edge, r):
    r0 = min(len(x), int((r + 1) * 100))
    l0 = max(0, int((left_edge - 1) * 100))
    y = x[l0:r0]
    sd = 1.4826 * np.median(np.abs(y - np.median(y)))
    ix = find_peaks(y, distance=30, prominence=max(0.12, 1.5 * sd))[0] + l0
    t = ix / 100 - 0.07000000000000028
    use = (t >= left_edge - 0.1) & (t <= r + 0.1) & v[ix]
    original = ((t[use] + 0.07000000000000028) * 100).astype(int)
    validity = [v[i : j + 1].all() for i, j in zip(original, original[1:])]
    return calc(ix[use], validity)


matched = 0
total = 0
with np.load(cache / "signals.npz") as z:
    for tr, g in groups.items():
        targets = sorted(g)
        assert len(g) == 2
        a = z[tr + "HE"].astype(float)
        w = z[tr + "HEg"].astype(float)
        v = z[tr + "HEv"]
        x = bp(a, 100)
        bouts = offline(a, w, v, x)
        total += len(bouts)
        cand = []
        for j, k in product(range(-1, len(bouts)), repeat=2):
            if j >= 0 and k >= 0 and j >= k:
                continue
            path = tuple((i, left_edge) for i, left_edge in enumerate([j, k]) if left_edge >= 0)
            dur = [
                round(
                    (
                        min(targets[i][1], bouts[left_edge][1])
                        - max(targets[i][0], bouts[left_edge][0])
                    )
                    * 100
                )
                for i, left_edge in path
            ]
            if all(time >= 100 for time in dur):
                cand.append((-len(path), -sum(dur), path))
        assign = dict(min(cand)[2])
        matched += len(assign)
        for i, (_, __, key) in enumerate(targets):
            pred = (
                estimate(x, v, *bouts[assign[i]][:2])
                if i in assign
                else {"step": None, "stride": None}
            )
            assert (i in assign) == (h[key]["matched"] == "True")
            for m in ["step", "stride"]:
                b = pred[m]
                s = h[key]["H_" + m]
                assert (b is None) == (s == "")
                if b is not None:
                    assert abs(float(b) - float(s)) < 1e-8
                for ref in ["step", "elapsed"]:
                    k = "All.head_only." + ref + "." + m
                    if b is not None:
                        collect(k + ".large", refs[key][ref], b)
                    cnt[k + ".missing"] += int(b is None)
                    den[k + ".missing"] += 1
assert total == 1868 and matched == 1831
for k in den:
    assert cnt[k] == record[k]["num"], (k, cnt[k], record[k]["num"])
    if ".large" not in k:
        assert den[k] == record[k]["den"]
for ref in ["step", "elapsed"]:
    for m in ["step", "stride"]:
        p = "All.head_only." + ref + "." + m
        assert cnt[p + ".large"] + cnt[p + ".missing"] == record[p + ".failure"]["num"]
assert cnt["All.head_only.step.step.large"] == 172 and cnt["All.head_only.step.step.missing"] == 32
answer = {
    "clinical_reference_segments": len(refs),
    "head_detected": total,
    "head_matched": matched,
    "nonmissing_exact_comparisons": classified,
    "exact_cutoff_counts": dict(ties),
    "verified_aggregate_numerators": len(den) + 4,
    "verified_typical_errors_and_contrasts": len(med) + 6,
}
(out / "integer_check.json").write_text(json.dumps(answer, indent=2), "utf8")
print(answer)
