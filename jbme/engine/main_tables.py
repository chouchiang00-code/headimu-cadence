"""Map unrounded results into the four main manuscript tables.

Table 2 has one row per reference, site and estimator. Table 3 holds the
reference fixed while the estimator changes. The inverse comparison with the
reading held fixed is in clinical/reference_reclassification.csv (Table S21).
"""

import json
import os
import shutil
from pathlib import Path

import numpy as np
import pandas as pd


def export(root):
    out = root / "main"
    out.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(root / "core/cohorts.csv", out / "table_1.csv")
    estimates = json.loads((root / "review/checks.json").read_text(encoding="utf8"))
    pairs = pd.read_csv(root / "core/new_results.csv").set_index("id")
    screen = pd.read_csv(root / "clinical/screening_fixed_rule.csv").set_index(
        ["cohort", "SR", "algorithm"]
    )
    assert screen.index.is_unique and pairs.index.is_unique

    accuracy = []
    for reference in ("step", "stride", "elapsed"):
        for site in ("HE", "LB"):
            for method in ("step", "stride", "elapsed", "AGS"):
                key = f"All.{site}.{reference}.{method}"
                err = estimates[key + ".typ"]
                risk = estimates[key + ".risk"]
                accuracy.append(
                    dict(
                        foot_reference=reference,
                        site=site,
                        estimator=method,
                        typical_spm=err["v"],
                        lower_spm=err["lo"],
                        upper_spm=err["hi"],
                        above=int(risk["num"]),
                        n=int(risk["den"]),
                        pct=risk["v"],
                    )
                )
    transitions = []
    for cohort in ("All", "CVA"):
        for site in ("HE", "LB"):
            base = int(estimates[f"{cohort}.{site}.step.step.risk"]["num"])
            for method, key in [("stride", "C_peak_stride"), ("AGS", "C_ags")]:
                prefix = f"{cohort}.{site}.{key}."
                change = pairs.loc[prefix + "change"]
                resolved = int(pairs.at[prefix + "corrected", "numerator"])
                new = int(pairs.at[prefix + "new", "numerator"])
                after = int(estimates[f"{cohort}.{site}.step.{method}.risk"]["num"])
                assert base - resolved + new == after
                assert pairs.at[prefix + "missing", "numerator"] == 0
                assert np.isclose(100 * (new - resolved) / change.denominator, change.estimate)
                transitions.append(
                    dict(
                        cohort=cohort,
                        site=site,
                        method=method,
                        step_above=base,
                        resolved=resolved,
                        new=new,
                        method_above=after,
                        change_pp=change.estimate,
                        lower_pp=change.lower,
                        upper_pp=change.upper,
                    )
                )
    coverage = []
    for cohort in ("All", "CVA"):
        for method in ("step", "stride", "Ionescu stride", "AGS"):
            before = screen.loc[(cohort, "all", method)]
            after = screen.loc[(cohort, "0.7", method)]
            assert after.retained == after.large_in_retained + after.usable
            assert np.isclose(after.usable_pct, 100 * after.usable / after.segments)
            coverage.append(
                dict(
                    cohort=cohort,
                    estimator=method,
                    above_before=before.large_in_retained,
                    above_after=after.large_in_retained,
                    within=after.usable,
                    retained=after.retained,
                    eligible=after.segments,
                    coverage_pct=after.usable_pct,
                    lower_pct=after.usable_lo,
                    upper_pct=after.usable_hi,
                )
            )
    for i, rows in enumerate([accuracy, transitions, coverage], 2):
        pd.DataFrame(rows).to_csv(out / f"table_{i}.csv", index=False)
    print("Exported main Tables 1–4 with numeric, unrounded columns.")


if __name__ == "__main__":
    export(Path(os.environ["JBME_CORE"]).parent)
