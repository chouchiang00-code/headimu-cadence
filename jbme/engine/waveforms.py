"""Direct ZIP waveform implementation. No imports from the original analysis."""

import io
import json
import os
import zipfile
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.ndimage import median_filter, uniform_filter1d
from scipy.signal import butter, find_peaks, sosfiltfilt

clinical_zip = Path(os.environ.get("JBME_CLINICAL", "dataset.zip"))
duo_dir = Path(os.environ.get("JBME_DUO", "."))
cache = Path("work")


def runs(m):
    return np.flatnonzero(np.diff(np.r_[0, m, 0])).reshape(-1, 2)


def grid(y):
    counter = y[:, 0]
    delta = np.diff(counter)
    idx = np.cumsum(np.r_[0, np.rint(delta + (delta < -32768) * 65536)]).astype(int)
    if not np.isfinite(counter).all() or idx[-1] > 20 * len(y) or np.any(np.diff(idx) < 0):
        idx = np.arange(len(y))
    ind, first = np.unique(idx, return_index=True)
    a = np.full((idx[-1] + 1, 6), np.nan)
    a[ind] = y[first, 1:7]
    return fill(a, True)


def fill(a, raw=False):
    valid = np.isfinite(a).all(1)
    v = valid.copy()
    if not valid.all():
        t = np.arange(len(a))
        for j in range(a.shape[1]):
            a[~valid, j] = np.interp(t[~valid], t[valid], a[valid, j])
        if raw:
            for left_edge, r in runs(~valid):
                if left_edge > 0 and r < len(a) and r - left_edge <= 5:
                    v[left_edge:r] = True
    return a, v


@lru_cache(None)
def sos(fs):
    return butter(3, [0.6, 3], btype="bandpass", fs=fs, output="sos")


def bp(a, fs):
    return sosfiltfilt(sos(fs), np.linalg.norm(a, axis=1))


def gravity(a):
    g = sosfiltfilt(butter(2, 0.3, fs=100, output="sos"), a, axis=0)
    return g / np.linalg.norm(g, axis=1)[:, None]


def peaks(x, v, left_edge, r, spacing):
    y = x[left_edge:r]
    threshold = max(0.12, 1.5 * (1.4826 * np.median(abs(y - np.median(y)))))
    k = find_peaks(y, distance=max(1, round(spacing)), prominence=threshold)[0] + left_edge
    return k[v[k]]


def ac(y, fs):
    n = len(y)
    if n < 1.8 * fs:
        return np.nan, np.nan
    z = y - y.mean()
    corr = np.correlate(z, z, "full")[n - 1 :] / np.arange(n, 0, -1)
    if corr[0] <= 0:
        return np.nan, np.nan
    corr /= corr[0]
    left_edge = int(0.3 * fs)
    r = int(0.9 * fs)
    candidates = find_peaks(corr[left_edge : r + 1], prominence=0.05)[0] + left_edge
    if not candidates.size:
        return np.nan, np.nan
    high = corr[candidates].max()
    k = next(i for i in candidates if high <= 0 or corr[i] >= 0.6 * high)
    left, center, right = corr[k - 1 : k + 2]
    den = left + right - 2 * center
    lag = (k + (0.5 * (left - right) / den if den else 0)) / fs
    return lag, corr[round(lag * fs)]


def estimates(iv):
    return (
        60 / np.median(iv) if len(iv) >= 2 else np.nan,
        120 / np.median(iv[1:] + iv[:-1]) if len(iv) >= 3 else np.nan,
    )


def calc(x, v, fs, first, last, a, b, lag, dev=False, record=None):
    left_edge = max(0, int((first - 1) * fs))
    r = min(len(v), int((last + 1) * fs))

    def detect(space):
        ix = peaks(x, v, left_edge, r, space * fs)
        p = ix / fs - lag
        use = (p >= a - 0.1) & (p <= b + 0.1)
        ix = ix[use]
        p = p[use]
        origin = p + lag
        it = (origin * fs).astype(int)
        ok = np.array([v[i : j + 1].all() for i, j in zip(it, it[1:])], bool)
        exact = np.array([v[i : j + 1].all() for i, j in zip(ix, ix[1:])], bool)
        if record is not None:
            record.append([p.tolist(), ok.tolist(), exact.tolist()])
        return (*estimates(np.diff(origin)[ok]), p, ok & exact)

    st, sd, p, mask = detect(0.30)
    T, sr = ac(x[int(a * fs) : int(b * fs)], fs)
    auto = 60 / T if np.isfinite(T) else np.nan

    def guide(k):
        return detect(min(0.70, max(0.25, k * T)))[:2] if np.isfinite(T) else (st, sd)

    gs, gd = guide(0.55)

    def blend(g):
        return 0.5 * (g + auto) if np.isfinite(auto) else g

    res = dict(
        C_peak=st,
        C_peak_stride=sd,
        C_ac=auto,
        C_g_step=gs,
        C_g_stride=gd,
        C_ags=blend(gd),
        sr=sr,
        n_c=len(p),
    )
    if dev:
        res.update(
            Med3=np.nanmedian([st, sd, auto]),
            Med3g=np.nanmedian([gd, sd, auto]),
            AGS65=blend(guide(0.65)[1]),
            AGS75=blend(guide(0.75)[1]),
        )
    return res, p, mask


def bridge(m, n):
    gaps = runs(~m)
    for left_edge, r in gaps:
        if left_edge and r < len(m) and r - left_edge <= n:
            m[left_edge:r] = True
    return m


def offline(acc, gyr, v, x):
    rate = np.abs(np.einsum("ij,ij->i", gravity(acc), gyr)) * 180 / np.pi
    walk = bridge(uniform_filter1d(x * x, 200, mode="nearest") > 0.18**2, 100)
    gate = np.zeros(len(v), bool)
    for left_edge, r in runs(median_filter(rate, 15, mode="nearest") > 30):
        if r - left_edge >= 30:
            gate[max(0, left_edge - 20) : r + 20] = True
    turn = np.zeros(len(v), bool)
    for left_edge, r in runs(bridge(gate, 50)):
        if sum(rate[left_edge:r]) / 100 >= 90:
            turn[left_edge:r] = True
    segments = []
    for left_edge, r in runs(walk):
        if r - left_edge < 300:
            continue
        idx = peaks(x, v, left_edge, r, 30)
        for i, j in runs(~turn[left_edge:r]) + left_edge:
            if j - i < 200:
                continue
            t = idx[(idx >= i) & (idx < j)] / 100
            segments.append(
                (i / 100, j / 100, 60 / np.median(np.diff(t)) if len(t) >= 4 else np.nan)
            )
    return segments


def match(segments, a, b):
    if not segments:
        return None
    s = max(segments, key=lambda t: min(t[1], b) - max(t[0], a))
    return s if min(s[1], b) - max(s[0], a) >= 1 else None


def clinical():
    cache.mkdir(exist_ok=True)
    z = zipfile.ZipFile(clinical_zip)
    paths = {Path(n).name[:-10]: n[:-10] for n in z.namelist() if n.endswith("_meta.json")}
    qc = pd.read_csv(Path("qc_trials.csv"))
    qc = qc[qc.exclusion.isna()]
    assert len(paths) == 1356 and len(qc) == 1351
    cal = json.loads((Path("dev_calibration.json")).read_text())["lags_s"]
    rows = []
    events = []
    pack = {}
    trace = []
    for num, q in enumerate(qc.itertuples()):
        if num % 150 == 0:
            print("trials", num, flush=True)
        prefix = paths[q.trial]
        m = json.loads(z.read(prefix + "_meta.json"))
        assert m["freq"] == 100 and m["subject"] == q.participant and m["pathologyKey"] == q.cohort
        strikes = sorted((pt[1] / 100, s) for s in ["left", "right"] for pt in m[s + "GaitEvents"])
        t = np.array([u for u, s in strikes])
        side = np.array([s for u, s in strikes])
        a0, b0 = sorted(np.array(m["uturnBoundaries"]) / 100)
        df = pd.read_csv(
            io.BytesIO(z.read(prefix + "_processed_data.txt")),
            sep="\t",
            usecols=lambda s: s[:2] in ("HE", "LB") and ("_Acc_" in s or "_Gyr_" in s),
        )
        for loc in ["HE", "LB"]:
            names = [loc + "_" + thing + "_" + axis for thing in ["Acc", "Gyr"] for axis in "XYZ"]
            data, valid = fill(df[names].to_numpy(float, copy=True))
            raw, vr = grid(
                pd.read_csv(
                    io.BytesIO(z.read(prefix + "_raw_data_" + loc + ".txt")),
                    sep="\t",
                    usecols=range(7),
                ).to_numpy(float)
            )
            valid &= np.pad(vr, (0, max(0, len(data) - len(vr))))[: len(data)]
            acc = data[:, :3]
            x = bp(acc, 100)
            rx = bp(raw[:, :3], 100)
            lag = cal[loc + "_A1"]
            if q.set == "test":
                pack[q.trial + loc] = acc.astype("float32")
                pack[q.trial + loc + "v"] = valid
                pack[q.trial + loc + "g"] = data[:, 3:].astype("float32")
                if loc == "HE":
                    ax = acc.astype("float32").astype(float)
                    xx = bp(ax, 100)
                    bouts = offline(ax, data[:, 3:].astype("float32").astype(float), valid, xx)
                    vertical = sosfiltfilt(sos(100), np.einsum("ij,ij->i", acc, gravity(acc)))
            for seg, a, b in [("S1", t[0], a0), ("S2", b0, t[-1])]:
                use = (t >= a) & (t <= b)
                r = t[use]
                foot = side[use]
                iv = np.diff(r)
                rr, rs = estimates(iv)
                rec = []
                res, p, mask = calc(
                    x, valid, 100, t[0], t[-1], a, b, lag, q.set == "dev" and loc == "HE", rec
                )
                rawres = calc(rx, vr, 100, t[0], t[-1], a, b, lag)[0]
                flag = any(foot[1:] == foot[:-1]) or max(iv) >= 1.6 * np.median(iv)
                entry = dict(
                    trial=q.trial,
                    participant=q.participant,
                    cohort=q.cohort,
                    segment=seg,
                    loc=loc,
                    split=q.set,
                    R_step=rr,
                    R_stride=rs,
                    n_ref=len(r),
                    ref_suspect=flag,
                    start=a,
                    end=b,
                    first=t[0],
                    last=t[-1],
                    raw_step=rawres["C_peak"],
                    raw_ags=rawres["C_ags"],
                    **res,
                )
                if q.set == "test" and loc == "HE":
                    entry["A0g"] = calc(vertical, valid, 100, t[0], t[-1], a, b, cal["HE_A0g"])[0][
                        "C_peak"
                    ]
                    s = match(bouts, a, b)
                    if s:
                        entry["B1_C"] = s[2]
                        entry["B1_ags"] = calc(
                            xx, valid, 100, s[0], s[1], s[0], s[1], 0.07000000000000028
                        )[0]["C_ags"]
                if q.cohort == "CVA" and q.set == "test":
                    events.append(
                        dict(
                            trial=q.trial,
                            participant=q.participant,
                            loc=loc,
                            segment=seg,
                            p=p.tolist(),
                            mask=mask.tolist(),
                            t=r.tolist(),
                            foot=foot.tolist(),
                            flag=bool(flag),
                            affected=m["clinicalDeficitSide"],
                        )
                    )
                if q.set == "test":
                    trace.append(
                        [
                            q.trial,
                            seg,
                            loc,
                            r.tolist(),
                            foot.tolist(),
                            rec[0],
                            rec[1] if len(rec) > 1 else rec[0],
                            m["visualGaitAssessment"],
                        ]
                    )
                rows.append(entry)
    (cache / "trace.json").write_text(json.dumps(trace))
    pd.DataFrame(rows).to_csv(cache / "clinical.csv", index=False)
    (cache / "stroke.json").write_text(json.dumps(events))
    np.savez(cache / "signals.npz", **pack)
    print("clinical complete", len(rows))


if __name__ == "__main__":
    clinical()
