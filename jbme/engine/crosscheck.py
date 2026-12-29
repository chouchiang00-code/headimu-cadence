"""Check aggregate results against exported cadence columns instead of recomputing from peaks."""

import hashlib
import json
import os
from pathlib import Path

import pandas as pd

P = Path.cwd()
W = P / "work"
out = Path(os.environ["JBME_CLINICAL_TABLES"])
out.mkdir(exist_ok=True, parents=True)
qcpath = P / "qc_trials.csv"

cl = pd.read_csv(P / "work" / "clinical.csv")
a = cl.query("split=='test'").copy()
trace = json.loads((P / "work" / "trace.json").read_text())
a["R_elapsed"] = [60 * (len(z[3]) - 1) / (z[3][-1] - z[3][0]) for z in trace]
a["VGA"] = pd.to_numeric([z[-1] for z in trace], errors="coerce")
a = a.merge(pd.read_csv(P / "work" / "ionescu.csv"), on=["trial", "segment", "loc"], validate="1:1")
qc = pd.read_csv(qcpath).query("set=='test' & exclusion.isna()")
a = a.merge(qc[["trial", "visit", "participant"]], on=["trial", "participant"], validate="m:1")
d = a.query("loc=='HE'").reset_index(drop=True)
assert len(d) == 1860 and d.groupby(["participant", "visit"]).ngroups == 231

measure = json.loads((out / "paired.json").read_text())
new = pd.read_csv(out / "reference_reclassification.csv")
ranks = pd.read_csv(out / "reversal_size.csv")
tables = pd.read_csv(out / "screening_fixed_rule.csv")
cols = ["C_peak", "C_peak_stride"]
for site, grp in a.groupby("loc"):
    h = grp.reset_index(drop=True)
    pid = h.participant
    store = []
    signs = {}
    for name in ["step", "stride", "elapsed"]:
        err = h[cols].sub(h["R_" + name], axis=0).abs()
        diff = err.C_peak_stride - err.C_peak
        diff[abs(diff) < 1e-8] = 0
        mm = err.groupby(pid).median()
        pdif = mm.C_peak_stride - mm.C_peak
        pdif[abs(pdif) < 1e-8] = 0
        paired = diff.groupby(pid).median()
        paired[abs(paired) < 1e-8] = 0
        y = measure[site][name]
        assert abs(y["paired_participant"][0] - pdif.median()) < 1e-8
        assert abs(y["paired_segment_first"][0] - paired.median()) < 1e-8
        for key, v in [
            ("directions_marginal_by_participant", pdif),
            ("directions_segment_first_by_participant", paired),
            ("directions_raw_segments", diff),
        ]:
            assert y[key] == [(v < 0).sum(), (v == 0).sum(), (v > 0).sum()]
        signs[name] = (pdif, diff)
        store.append(err)
    for r in ranks.loc[ranks.site == site].itertuples():
        ind = int(r.unit == "segment")
        p1, p2 = signs["step"][ind], signs["elapsed"][ind]
        rev = (
            ((p1 * p2) < 0)
            & (abs(p1) > r.both_absolute_gaps_strictly_over + 1e-8)
            & (abs(p2) > r.both_absolute_gaps_strictly_over + 1e-8)
        )
        assert rev.sum() == r.switches
    for r in new.loc[new.site == site].itertuples():
        col = cols[int(r.algorithm == "stride")]
        mask = h.cohort.eq("CVA") if r.cohort == "CVA" else pd.Series(True, index=h.index)
        u, v = [(e[col][mask] > r.tolerance + 1e-8) for e in (store[0], store[2])]
        assert (len(u), sum(u), sum(v), sum(u ^ v), sum(u & ~v), sum(v & ~u)) == (
            r.all_segments,
            r.large_step_ref,
            r.large_elapsed_ref,
            r.changed,
            r.large_to_within,
            r.within_to_large,
        )
        assert pid[mask][u ^ v].nunique() == r.people_with_any_change
        assert abs(100 * (u ^ v).mean() - r.segments_pct) < 1e-7


def visits(df):
    return df.groupby(["participant", "visit"]).ngroups


scols = {
    "step": "C_peak",
    "stride": "C_peak_stride",
    "Ionescu stride": "Ionescu_stride",
    "AGS": "C_ags",
}
for r in tables.itertuples():
    x = d if r.cohort == "All" else d.loc[d.cohort == "CVA"]
    k = x.sr >= float(r.SR) if r.SR != "all" else pd.Series(True, index=x.index)
    ok = k & (abs(x[scols[r.algorithm]] - x.R_step) <= 5 + 1e-8)

    assert (int(k.sum()), int(ok.sum()), visits(x) - visits(x[k]), visits(x) - visits(x[ok])) == (
        r.retained,
        r.usable,
        r.visits_none,
        r.visits_none_within,
    )
    assert (
        x.participant.nunique() - x[k].participant.nunique(),
        x.participant.nunique() - x[ok].participant.nunique(),
    ) == (r.people_none, r.people_none_within)
manifest = json.loads((out / "inputs.json").read_text())
for file in [
    P / "work" / "clinical.csv",
    P / "work" / "ionescu.csv",
    P / "work" / "trace.json",
    Path(__file__).with_name("draws.json"),
    qcpath,
]:
    assert hashlib.sha256(file.read_bytes()).hexdigest() == manifest["input_sha256"][file.name]
print(
    "PASS. Cross-checked the main paired point estimates, directional counts, reversal margins, threshold transitions, fixed-screen counts and visit denominators. Same source records; not external validation."
)


for r in pd.read_csv(out / "gap_crossings.csv").itertuples():
    x = a.loc[a["loc"].eq(r.site)].copy()
    if r.sample == "CVA":
        x = x.loc[x.cohort.eq("CVA")]
    y = x.loc[((x.R_step - x.R_elapsed).abs() > 5 + 1e-8) == bool(r.foot_gap_over_5)]
    u = (y[scols[r.estimator]] - y.R_step).abs() > 5 + 1e-8
    v = (y[scols[r.estimator]] - y.R_elapsed).abs() > 5 + 1e-8
    assert (len(y), sum(~u & v), sum(u & ~v), sum(u ^ v), sum(u == v)) == (
        r.n,
        r.within_to_large,
        r.large_to_within,
        r.changed,
        r.unchanged,
    )
print("PASS. Verified all 16 rows of the foot reference gap cross-tabulation.")


# Reconstruct the single illustrative case (Table S20D and Section 4.1).
# No participant ID, segment ID, visit label or raw record is written.
illustrations = []
for _, person in d.groupby("participant"):
    absolute = [person[cols].sub(person[ref], axis=0).abs() for ref in ["R_step", "R_elapsed"]]
    delta = [y.C_peak_stride - y.C_peak for y in absolute]
    gaps = [y.C_peak_stride.median() - y.C_peak.median() for y in absolute]
    if min(map(abs, gaps)) < 1e-8 or gaps[0] * gaps[1] >= 0:
        continue
    if min(abs(delta[0])) <= 1e-8 or max(abs(delta[0] - delta[1])) >= 1e-8:
        continue
    illustrations.append((delta, gaps))
assert len(illustrations) == 1
delta, gaps = illustrations[0]
assert [round(t, 3) for t in gaps] == [1.822, -2.113]
assert [round(t.median(), 3) for t in delta] == [-0.424, -0.424]
assert [round(t, 3) for t in delta[0]] == [11.957, -2.714, -1.512, 0.663]
print(
    "PASS. The four paired contrasts agree under both references. Separately computed medians reverse their order."
)


# The same visit can contain several retained readings (Table S23B).
reftab = pd.read_csv(out / "screening_two_references.csv")
for r in reftab.itertuples():
    u = d if r.cohort == "All" else d.loc[d.cohort == "CVA"]
    q = u[u.sr >= 0.7]
    matched = q[["R_step", "R_elapsed"]].sub(q[scols[r.estimator]], axis=0).abs() <= 5 + 1e-9
    by_visit = matched.groupby([q.participant, q.visit]).any()
    assert (
        len(u),
        len(q),
        *matched.sum().tolist(),
        sum(matched.R_step != matched.R_elapsed),
        visits(u),
        len(by_visit),
        *by_visit.sum().tolist(),
        sum(by_visit.R_step != by_visit.R_elapsed),
    ) == (
        r.segments,
        r.retained,
        r.within_step,
        r.within_elapsed,
        r.changed,
        r.visits,
        r.visits_retained,
        r.visits_any_within_step,
        r.visits_any_within_elapsed,
        r.visits_changed,
    )
    if (r.cohort, r.estimator) == ("CVA", "AGS"):
        assert (
            sum(matched.R_step & ~matched.R_elapsed) == 4
            and sum(~matched.R_step & matched.R_elapsed) == 1
        )
        assert (
            sum(by_visit.R_step & ~by_visit.R_elapsed) == 0
            and sum(~by_visit.R_step & by_visit.R_elapsed) == 1
        )
print(
    "PASS. Retained readings and visits were checked under both references for all eight fixed-screen comparisons."
)
