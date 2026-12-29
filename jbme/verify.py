"""Verify an existing run independently of the calculation scripts."""

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

EXPECTED = Path(__file__).with_name("benchmarks") / "aggregates.json"
FIGURE_IDS = ("1", "2", "3", "4", "5", "S1", "S2", "A1", "A2", "A3")
PRIMARY_TABLES = {
    "core/estimates.csv": 741,
    "core/new_results.csv": 104,
    "review/review_estimates.csv": 685,
}


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def row(path, **selectors):
    hits = [r for r in read_csv(path) if all(str(x) == r[k] for k, x in selectors.items())]
    if len(hits) != 1:
        raise ValueError(f"Expected one row in {path.name} for {selectors}, got {len(hits)}")
    return hits[0]


def normalize(x):
    """Treat LF and CRLF alike, preserve field names, and round results to six decimals."""
    if isinstance(x, dict):
        return {k: normalize(v) for k, v in sorted(x.items())}
    if isinstance(x, list):
        return [normalize(v) for v in x]
    if x is None or isinstance(x, bool):
        return x
    try:
        v = float(x)
    except (ValueError, TypeError):
        return x
    if not math.isfinite(v):
        raise ValueError(f"Nonfinite result: {x}")
    return round(v, 6) or 0.0


def signature(path):
    if path.suffix == ".csv":
        contents = read_csv(path)
    else:
        contents = read_json(path)
        if path.name == "DUO_check.json":
            contents.pop("sha256")  # raw CSV newline conventions
    payload = json.dumps(normalize(contents), separators=(",", ":"), ensure_ascii=True)
    return hashlib.sha256(payload.encode("ascii")).hexdigest()


def require(ok, label):
    if not ok:
        raise ValueError("Reproduction check failed: " + label)


def check_tables(folder, expected):
    failures = [
        name
        for name, hs in expected.items()
        if not (folder / name).is_file() or signature(folder / name) != hs
    ]
    require(not failures, "aggregate differences in " + ", ".join(failures))
    for name, n in PRIMARY_TABLES.items():
        values = read_csv(folder / name)
        require(len(values) == len(set(x["id"] for x in values)) == n, name)
    return len(expected)


def check_highlights(folder):
    ref = folder / "clinical/reference_reclassification.csv"
    rates = row(ref, site="HE", algorithm="stride", cohort="All", tolerance=5)
    stroke = row(ref, site="HE", algorithm="stride", cohort="CVA", tolerance=5)

    def counts(r, names):
        return tuple(int(r[k]) for k in names.split())

    keys = "all_segments within_to_large large_to_within changed large_step_ref large_elapsed_ref both_large"
    require(counts(rates, keys) == (1860, 105, 42, 147, 126, 189, 84), "forehead crossings")
    require(counts(stroke, keys) == (162, 13, 13, 26, 40, 40, 27), "post-stroke crossings")
    paired = read_json(folder / "clinical/paired.json")["HE"]
    v = [paired[k]["paired_participant"][0] for k in ("step", "elapsed")]
    require([round(x, 3) for x in v] == [-0.299, 0.195], "within-participant differences")
    require(round(paired["shift"][0], 3) == 0.495, "paired shift")
    require(
        all(abs(paired[k]["paired_segment_first"][0]) < 1e-9 for k in ("step", "elapsed")),
        "segment-first comparisons",
    )
    screened = row(folder / "clinical/screening_two_references.csv", cohort="CVA", estimator="AGS")
    require(
        counts(
            screened,
            "segments retained within_step within_elapsed changed visits visits_retained visits_any_within_step visits_any_within_elapsed",
        )
        == (162, 60, 59, 56, 5, 39, 20, 19, 20),
        "screened segments and visits",
    )
    df = read_csv(folder / "core/sensitivity.csv")
    require(
        len(df) == 1000 and sum(r["winner"] == "C_ags" for r in df) == 789,
        "reconstructed training folds",
    )
    require(read_json(folder / "clinical/DUO_check.json")["C_stride"]["changed"] == 3, "DUO-GAIT")
    return {
        "forehead_changed": int(rates["changed"]),
        "stroke_changed": int(stroke["changed"]),
        "stroke_large_under_both": int(stroke["both_large"]),
        "paired_spm": v,
        "stroke_within_step": int(screened["within_step"]),
        "stroke_visits_no_output": int(screened["visits"]) - int(screened["visits_retained"]),
    }


def verify(out, figures="auto"):
    table = out / "tables"
    count = check_tables(table, read_json(EXPECTED))
    result = check_highlights(table)
    if figures == "auto":
        manifest = out / "run.json"
        figures = read_json(manifest)["figures"] if manifest.exists() else "none"
    ids = [i for i in FIGURE_IDS if figures == "all" or (figures == "results" and i != "1")]
    for i in ids:
        file = out / "figures" / f"Figure_{i}.pdf"
        with file.open("rb") as f:
            require(f.read(5) == b"%PDF-" and file.stat().st_size > 4000, file.name)
        if i != "1":
            log = read_json(file.with_suffix(".json"))
            require(log["label"] == i and not log["warnings"], "figure layout " + i)
    return {
        "aggregate_files": count,
        "estimate_rows": sum(PRIMARY_TABLES.values()),
        "verified_figure_files": len(ids),
        "highlights": result,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--figures", choices=["auto", "none", "results", "all"], default="auto")
    args = parser.parse_args()
    print(json.dumps(verify(args.out, args.figures), indent=2))
