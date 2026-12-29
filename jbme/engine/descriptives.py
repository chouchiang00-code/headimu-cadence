"""Generate Table 1, the development screen grid and Results denominators."""

import json
import os
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd
from waveforms import cache, clinical_zip

COHORTS = ("HS", "HOA", "KOA", "ACL", "CVA", "PD", "CIPN", "RIL", "All")


def development_grid(dev):
    """Use only eligible development walks. Zero-fill missing SR for this search only."""
    rows = []
    for site in ("HE", "LB"):
        group = dev.loc[(dev["loc"] == site) & dev.C_peak.notna()]
        assert len(group) == 842 and group.participant.nunique() == 77
        large = (group.C_ags - group.R_step).abs() > 5 + 1e-9
        for cutoff in (0, 0.3, 0.4, 0.5, 0.6, 0.7):
            for minimum in (0, 80, 90, 95, 100):
                keep = (group.sr.fillna(0) >= cutoff) & (group.C_ags >= minimum)
                rows.append(
                    dict(
                        site=site,
                        SR=cutoff,
                        min_cadence=minimum,
                        retained=int(keep.sum()),
                        coverage_pct=100 * keep.mean(),
                        large=int((keep & large).sum()),
                        large_pct_retained=100 * large[keep].mean(),
                    )
                )
    grid = pd.DataFrame(rows)
    qualified = grid[grid.large_pct_retained <= 3].sort_values(
        ["retained", "SR", "min_cadence"], ascending=[False, True, True]
    )
    grid["selected"] = grid.index.isin(qualified.drop_duplicates("site").index)
    assert grid.loc[grid.selected, ["SR", "min_cadence"]].values.tolist() == [[0.7, 0], [0.7, 0]]
    return grid


def cohort_summary(qc):
    """Count one record per person at the first eligible visit."""
    eligible = qc.loc[qc.exclusion.isna()]
    first = eligible.sort_values(["visit", "trial"]).drop_duplicates("participant").copy()
    with ZipFile(clinical_zip) as archive:
        members = {Path(p).name[:-10]: p for p in archive.namelist() if p.endswith("_meta.json")}
        first["gender"] = [json.loads(archive.read(members[t]))["gender"] for t in first.trial]
    assert len(first) == 260 and first.gender.isin(["F", "M"]).all()
    out = []
    for group in COHORTS:
        people = first if group == "All" else first.loc[first.cohort == group]
        test = people.loc[people.set == "test"]
        walks = eligible[eligible.participant.isin(test.participant)]
        out.append(
            dict(
                cohort=group,
                all_people=len(people),
                development=len(people) - len(test),
                test=len(test),
                min_age=int(test.age.min()),
                max_age=int(test.age.max()),
                F=int((test.gender == "F").sum()),
                M=int((test.gender == "M").sum()),
                segments=len(walks) * 2,
            )
        )
    return pd.DataFrame(out)


def segment_summary(qc, clinical):
    walks = qc.loc[(qc.set == "test") & qc.exclusion.isna()]
    counts = walks.groupby("participant").size()
    m = clinical.loc[(clinical.split == "test") & (clinical["loc"] == "HE")]
    summary = {
        "test_people": len(counts),
        "test_visits": len(walks.drop_duplicates(["participant", "visit"])),
        "test_walks": len(walks),
        "test_segments": len(m),
        "walks_min_median_max": counts.quantile([0, 0.5, 1]).tolist(),
        "duration_quartiles_s": (m.end - m.start).quantile([0.25, 0.5, 0.75]).tolist(),
        "foot_strike_quartiles": m.n_ref.quantile([0.25, 0.5, 0.75]).tolist(),
        "median_reference_spm": float(m.R_step.median()),
    }
    assert summary["test_visits"] == 231 and len(m) == 1860 and len(counts) == 183
    return summary


def main():
    qc = pd.read_csv("qc_trials.csv")
    clinical = pd.read_csv(cache / "clinical.csv")
    cal = json.loads(Path("dev_calibration.json").read_text(encoding="utf8"))
    assert cal["band_lo_hz"] == 0.6 and cal["gate_threshold_dps"] == 30
    assert np.allclose(
        [cal["lags_s"][k] for k in ("HE_A0g", "HE_A1", "LB_A1")],
        [0.06, 0.07, 0.1],
        atol=1e-12,
        rtol=0,
    )
    out = Path(os.environ["JBME_CORE"])
    out.mkdir(parents=True, exist_ok=True)
    cohort_summary(qc).to_csv(out / "cohorts.csv", index=False)
    development_grid(clinical[clinical.split == "dev"]).to_csv(
        out / "regularity_grid.csv", index=False
    )
    summary = segment_summary(qc, clinical)
    (out / "segments.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False), encoding="utf8"
    )
    (out / "calibration.json").write_text(
        json.dumps(cal, indent=2, allow_nan=False), encoding="utf8"
    )
    print("Checked eligibility, development screen and test-segment denominators.")


if __name__ == "__main__":
    main()
