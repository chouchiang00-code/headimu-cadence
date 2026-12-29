"""Rebuild eligibility, allocation, and lag calibration from the Voisard archive.

The repository's original trial loader, signal checks and stratified allocation
are reused. Only one trial needs to be on disk at a time. Member paths from the
ZIP are never used as extraction destinations.
"""

import hashlib
import json
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import run_pipeline as original
from headimu import io_voisard as loader
from headimu import pipeline as pl

SUFFIXES = (
    "_meta.json",
    "_processed_data.txt",
    "_processed.txt",
    "_raw_data_HE.txt",
    "_raw_data_LB.txt",
)


def read_trial(z, key, tmp, cfg):
    folder = Path(tmp)
    tid = Path(key).name
    if not tid or any(s in tid for s in ("/", "\\", ":", "..")):
        raise ValueError("Unexpected trial name")
    stored = []
    try:
        for ext in SUFFIXES:
            src = key + ext
            if src in z.NameToInfo:
                dest = folder / (tid + ext)
                dest.write_bytes(z.read(src))
                stored.append(dest)
        return loader.load_trial(tid, folder, cfg)
    finally:
        for p in stored:
            p.unlink()


def split_digest(frame):
    """Hash only the ordered trial membership used in the analysis."""
    payload = (
        frame[["trial", "participant", "cohort", "visit", "sensor_type", "exclusion", "set"]]
        .fillna({"exclusion": ""})
        .to_csv(index=False, lineterminator="\n")
    )
    return hashlib.sha256(payload.encode("utf8")).hexdigest()


def calibrate(dev, cfg):
    """Replicate run_pipeline.cmd_run's development pass on cached trial objects."""
    calibration = {"band_lo_candidates": {}}
    choices = []

    def evaluate(lo, lags, thresholds):
        return [pl.evaluate_trial(t, cfg, lo, lags, thresholds, 0, 0, ("HE",)) for t in dev]

    for lo in cfg["detect"]["band_lo_candidates_hz"]:
        lag = {}
        for t in dev:
            for loc, branches in [("HE", pl.HE_BRANCHES), ("LB", pl.LB_BRANCHES)]:
                if loc in t.sensors:
                    for branch in branches:
                        lag.setdefault(f"{loc}_{branch}", []).extend(
                            pl.lag_pairs(t, cfg, lo, loc, branch)
                        )
        lags = {k: float(np.median(vals or [0.0])) for k, vals in sorted(lag.items())}
        seg = pd.DataFrame([r for s, _, _ in evaluate(lo, lags, []) for r in s])
        s = seg[(seg.method == "A1") & (seg["loc"] == "HE")]
        med = s.assign(abs_eC=s.e_C.abs()).groupby("participant")[["abs_eC", "halving"]].median()
        score = float(med.abs_eC.median()), float(s.halving.mean())
        calibration["band_lo_candidates"][lo] = {
            "median_abs_eC_spm": score[0],
            "halving_rate": score[1],
            "lags_s": lags,
        }
        choices.append((score, lo, lags))
    _, lo, lags = min(choices, key=lambda a: a[0])
    gate = pd.DataFrame(
        [r for _, _, g in evaluate(lo, lags, cfg["gate"]["threshold_candidates_dps"]) for r in g]
    )
    gscore = (
        gate.assign(j=gate.turn_sensitivity - gate.straight_false_mark)
        .groupby(["threshold_dps", "participant"])["j"]
        .mean()
        .groupby("threshold_dps")
        .mean()
    )
    calibration.update(
        band_lo_hz=lo,
        lags_s=lags,
        gate_threshold_dps=float(gscore.idxmax()),
        gate_dev_youden=gscore.to_dict(),
    )
    return calibration


def main(src, out):
    out.mkdir(exist_ok=True, parents=True)
    cfg = original.load_cfg()
    with TemporaryDirectory(dir=out) as tmp, ZipFile(src) as archive:
        keys = sorted(
            (fn[:-10] for fn in archive.namelist() if fn.endswith("_meta.json")), key=str.casefold
        )
        assert len(keys) == len({Path(k).name for k in keys}) == 1356
        records = []
        for i, key in enumerate(keys):
            if not i % 250:
                print("Eligibility", i, "of", len(keys), flush=True)
            records.append(pl.qc_trial(read_trial(archive, key, tmp, cfg), cfg))
        qc = pd.DataFrame(records)
        qc.loc[
            qc.trial.isin(cfg["io"]["exclude_trials"]) & qc.exclusion.fillna("").eq(""), "exclusion"
        ] = "listed_in_dataset_paper_as_empty"
        split = original.split_participants(qc[qc.participant.notna()], cfg)
        qc = qc.merge(split, on="participant", how="left", validate="m:1")
        qc.to_csv(out / "qc_trials.csv", index=False, lineterminator="\n")
        eligible = qc.loc[qc.exclusion.fillna("").eq("")]
        assert eligible.groupby("set").size().to_dict() == {"dev": 421, "test": 930}
        assert eligible.groupby("set").participant.nunique().to_dict() == {"dev": 77, "test": 183}
        assert qc.groupby("participant")["set"].nunique().max() == 1
        assert (
            split_digest(qc) == "2b92200518152bc88662221d010e604d78524c98ff68fc0d6f68090490b83eb1"
        ), "Unexpected allocation"
        print("Ordered allocation", split_digest(qc), flush=True)
        dev_ids = set(eligible.loc[eligible.set.eq("dev"), "trial"])
        dev = [read_trial(archive, key, tmp, cfg) for key in keys if Path(key).name in dev_ids]
    print("Calibrating from the 421 development walks", flush=True)
    calibration = calibrate(dev, cfg)
    (out / "dev_calibration.json").write_text(
        json.dumps(calibration, indent=2, allow_nan=False), encoding="utf8"
    )
    print(
        "Chosen lower band edge (Hz), lags (s), gate (deg/s):",
        calibration["band_lo_hz"],
        calibration["lags_s"],
        calibration["gate_threshold_dps"],
    )


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
