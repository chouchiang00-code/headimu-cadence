"""Check Table S11 against the archived estimates without distributing rows.

Each reference digest covers an entire sorted field, including its missingness
mask. Within a matching bin all finite values differ by less than 1e-8. Multiple
grid origins reduce sensitivity to roundoff at a bin edge. A failure requires
inspection and does not by itself establish a difference larger than 1e-8.
The original maximum error requires direct access to the historical exports.
"""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

ARCHIVE = Path(__file__).resolve().parents[1] / "benchmarks" / "historical.json"
WIDTH = 1e-8
# Grid origins as fractions of a bin
ORIGINS = (0.0, 0.2, 0.4, 0.6, 0.8)
CLINICAL_KEYS = "participant cohort trial segment loc"
CLINICAL_FIELDS = (
    "R_step R_stride n_ref n_c C_peak C_peak_stride C_g_step C_g_stride C_ac C_ags sr ref_suspect"
)
# order and fields from the original direct comparison
SPECS = {
    "dev": ("v18_ext_dev.csv", CLINICAL_KEYS, CLINICAL_FIELDS),
    "test": ("v18_ext_test.csv", CLINICAL_KEYS, CLINICAL_FIELDS),
    "vertical": ("test_segments.csv", "trial segment", "A0g"),
    "B1": ("v18_b1_segments.csv", "trial segment", "C_ref B1_C B1_ags"),
    "DUO": ("v18_duogait_passes.csv", "sub cond pass", "C_ref B0_peak B0_ags B1_peak B1_ags"),
    "simulation": (
        "v19_sensor_req_rows.csv",
        "trial segment pert level",
        "R_step C_peak C_stride C_ags C_ac",
    ),
    "Ionescu": ("v19_mobgap_segments.csv", "trial segment loc", "Ionescu_step Ionescu_stride"),
}


def read_frames(work):
    clinical = pd.read_csv(work / "clinical.csv")
    subjects = {k: clinical[clinical.split == k] for k in ("dev", "test")}
    forehead = subjects["test"].query("loc=='HE'")
    subjects.update(
        vertical=forehead,
        B1=forehead.rename(columns={"R_step": "C_ref"}),
        DUO=pd.read_csv(work / "duo.csv"),
        simulation=pd.read_csv(work / "sim.csv", dtype={"level": str}),
        Ionescu=pd.read_csv(work / "ionescu.csv"),
    )
    # Scope the simulations to the seven published perturbations.
    return {k: sort(k, v) for k, v in subjects.items()}


def sort(label, frame):
    _, keys, fields = SPECS[label]
    ordered = frame.set_index(keys.split()).sort_index()
    if not ordered.index.is_unique:
        raise ValueError(f"Duplicate keys in {label}")
    return ordered[fields.split()]


def archived(label, path, index):
    frame = pd.read_csv(path, dtype={"level": str})
    if label == "vertical":
        frame = frame.query("method=='A0g' and loc=='HE'").rename(columns={"C_imu": "A0g"})
    frame = sort(label, frame)
    if label == "simulation":
        frame = frame.loc[index]
    if not frame.index.equals(index):
        raise ValueError(f"Historical key mismatch for {label}")
    return frame


def sha(payload):
    return hashlib.sha256(payload).hexdigest()


def fingerprint(frame):
    keys = frame.index.to_frame(index=False).to_csv(index=False, lineterminator="\n").encode("utf8")
    results = {"rows": len(frame), "ordered_keys": sha(keys), "fields": {}}
    for field in frame:
        v = frame[field].to_numpy(dtype="float64")
        if np.isinf(v).any() or np.any(np.abs(v[np.isfinite(v)]) > 1e6):
            raise ValueError("Nonfinite or out-of-range field: " + field)
        missing = np.isnan(v)
        bins = np.nan_to_num(v) / WIDTH
        results["fields"][field] = {
            "missing": sha(missing.tobytes()),
            "grids": [sha(np.floor(bins + offset).astype("<i8").tobytes()) for offset in ORIGINS],
        }
    return results


def check(label, frame, expected):
    actual = fingerprint(frame)
    if any(actual[k] != expected[k] for k in ("rows", "ordered_keys")):
        raise ValueError(f"Row-key mismatch: {label}")
    for field, spec in expected["fields"].items():
        new = actual["fields"][field]
        if new["missing"] != spec["missing"]:
            raise ValueError(f"Missingness mismatch: {label}/{field}")
        if not any(x == y for x, y in zip(new["grids"], spec["grids"], strict=True)):
            raise ValueError(f"No matching numerical digest: {label}/{field}")
    return {
        "analysis": label,
        "rows": len(frame),
        "fields": len(frame.columns),
        "missingness_verified": True,
        "within_1e-8_verified": True,
    }


def direct_comparison(label, new, old):
    for field in new:
        x = new[field].to_numpy(float)
        y = old[field].to_numpy(float)
        yield {
            "analysis": label,
            "field": field,
            "targets": len(x),
            "tolerance": WIDTH,
            "missing_disagreements": int((np.isnan(x) != np.isnan(y)).sum()),
            "differing": int((np.abs(x - y) > WIDTH).sum()),
            "maximum_abs_diff": float(np.nanmax(np.abs(x - y))),
            "missing": int(np.isnan(x).sum()),
        }


def run(work, out, history=None):
    expected = json.loads(ARCHIVE.read_text(encoding="utf8"))
    checked = []
    direct = []
    for label, frame in read_frames(work).items():
        checked.append(check(label, frame, expected[label]))
        if history:
            old = archived(label, history / SPECS[label][0], frame.index)
            direct.extend(direct_comparison(label, frame, old))
    if sum(x["fields"] for x in checked) != 40:
        raise AssertionError("Incomplete historical audit")
    out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(checked).to_csv(out / "s11_check.csv", index=False)
    if direct:
        report = pd.DataFrame(direct)
        report.to_csv(out / "s11_direct.csv", index=False)
        if report.missing_disagreements.sum() or report.differing.sum():
            raise ValueError("Direct historical comparison failed")
    print("S11: all 40 historical field comparisons passed.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, default=Path("work"))
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--historical", type=Path, help="Optional folder of seven author exports")
    args = parser.parse_args()
    run(args.work, args.out, args.historical)
