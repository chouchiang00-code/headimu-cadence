"""Check published table cells against the fresh aggregate exports.

Run after extraction, with Python 3 and python-docx.
    python check_tables.py --word "path/to/Word" --out "path/to/run"
The script reads files only. It cannot verify the validity of a clinical reference.
"""

import argparse
import csv
import json
import re
from pathlib import Path

import docx

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument(
    "--word",
    type=Path,
    required=True,
    help="Folder with 01_Manuscript.docx and 02_Supporting_Information.docx",
)
parser.add_argument("--out", type=Path, required=True, help="Run folder containing tables/")
args = parser.parse_args()
if not __debug__:
    raise RuntimeError("Run without -O so verification assertions are active.")


def out(k):
    return args.word / {1: "01_Manuscript.docx", 2: "02_Supporting_Information.docx"}[k]


def csvdata(stem):
    with (args.out / "tables" / "clinical" / (stem + ".csv")).open(
        encoding="utf-8-sig", newline=""
    ) as f:
        return list(csv.DictReader(f))


def js(f):
    return json.loads((args.out / "tables" / "clinical" / f).read_text(encoding="utf-8-sig"))


N = 0


def agree(a, b):
    global N
    assert a == b, (a, b)
    N += 1


def norm(s):
    return " ".join(s.replace("\xa0", " ").split())


def val(txt):
    return [
        float(x)
        for x in re.findall(r"[-+]?(?:\d+\.\d+|\d+)", txt.replace("−", "-").replace(",", ""))
    ]


def cell(s):
    return int(s.replace(",", ""))


def matchnums(s, nums, dps=1):
    got = val(s)
    assert len(got) == len(nums), (s, nums)
    for v, n in zip(got, nums):
        agree(v, round(float(n), dps))


def ss(d, i):
    return [[norm(c.text) for c in r.cells] for r in d.tables[i].rows[1:]]


def single(arr, **keys):
    found = [r for r in arr if all(r[k] == str(v) for k, v in keys.items())]
    assert len(found) == 1, (keys, found)
    return found[0]


# Check the Word cells independently against the exported aggregate tables.
m = docx.Document(out(1))
s = docx.Document(out(2))
a = csvdata("algorithm_comparison")
b = csvdata("screening_fixed_rule")
c = csvdata("reference_reclassification")
subsets = csvdata("label_subsets")
rev = csvdata("reversal_size")
tworef = csvdata("screening_two_references")
pair = js("paired.json")
sbase = N


def algname(x):
    return {
        "Step median": "step",
        "Stride median": "stride",
        "Step": "step",
        "Stride": "stride",
    }.get(x, x)


def refname(x):
    return x.split()[0].lower()


def group(x):
    return "All" if x == "All" else "CVA"


def trip(r, prefix=""):
    return [r[prefix + a] for a in ["pct", "lo", "hi"]]


def coverage(r):
    return [r["usable_pct"], r["usable_lo"], r["usable_hi"]]


t1 = ss(m, 0)
for col in (1, 2, 3, 6):
    agree(sum(cell(z[col]) for z in t1[:-1]), cell(t1[-1][col]))
agree([cell(t1[-1][c0]) for c0 in [1, 2, 3, 6]], [260, 77, 183, 1860])
for row in ss(m, 1):
    ref, site = row[:2]
    ref = refname(ref)
    for num0, algo in enumerate(["step", "stride"], 2):
        rr = single(a, site=site, reference=ref, tolerance=5)
        h = int(rr[algo + "_large"])
        vals = val(row[num0])
        agree(len(vals), 5)
        for x, y in zip(vals[:3], pair[site][ref]["typical_" + algo]):
            agree(x, round(y, 2))
        agree(vals[-2], h)
        agree(vals[-1], round(100 * h / 1860, 1))
for row in ss(m, 2):
    sample, loc, method, ori, res, new, final, ci1 = row
    den = 1860 if sample == "All" else 162
    agree(cell(ori) - cell(res) + cell(new), cell(final))
    agree(val(ci1)[0], round((cell(new) - cell(res)) * 100 / den, 2))
    if sample == "All" and method == "Stride":
        r = single(a, site=loc, reference="step", tolerance=5)
        agree(
            [cell(x) for x in row[3:7]],
            [int(r[y]) for y in ["step_large", "resolved", "new", "stride_large"]],
        )
        matchnums(ci1, [r["diff_pp"], r["lo"], r["hi"]], 2)
for row in ss(m, 3):
    sample, method, b1, b2, kept, cp = row
    ra, rb = [
        single(b, cohort=group(sample), SR=v, algorithm=algname(method)) for v in ("all", "0.7")
    ]
    agree([cell(b1), cell(b2)], [int(r["large_in_retained"]) for r in [ra, rb]])
    matchnums(kept, [rb["usable"], rb["retained"]], 0)
    matchnums(cp, coverage(rb))
for row in ss(s, 42):
    sample, site, method = row[:3]
    r = single(c, site=site, cohort=group(sample), algorithm=method.lower(), tolerance=5)
    agree(
        [cell(z) for z in row[3:8]],
        [
            int(r[k])
            for k in ["both_within", "within_to_large", "large_to_within", "both_large", "changed"]
        ],
    )
    agree(sum(cell(z) for z in row[3:7]), int(r["all_segments"]))
    matchnums(row[8], [r["segments_pct"], r["lo"], r["hi"]])
for row in ss(s, 43):
    sample, sub = row[:2]
    r = single(
        subsets,
        subgroup=group(sample),
        site="HE",
        subset={"Fully matched": "both_sites_fully_matched"}.get(sub, sub.lower()),
    )
    agree(cell(row[2]), int(r["people"]))
    matchnums(row[3], [r["any_switch"], r["n"]], 0)
    agree(list(map(cell, row[4:6])), [int(r[k]) for k in ["within_to_large", "large_to_within"]])
    matchnums(row[6], trip(r))
for row in ss(s, 44):
    site, algo = row[:2]
    for w, tol in zip(row[2:], [3, 5, 10]):
        r = single(c, site=site, algorithm=algo.lower(), cohort="All", tolerance=tol)
        matchnums(w, [r["changed"], r["segments_pct"]])
for row in ss(s, 45):
    r = pair[row[0]][refname(row[1])]
    for k0, x in enumerate(
        ["marginal_difference", "paired_participant", "paired_segment_first"], 2
    ):
        matchnums(row[k0], r[x], 3)
for row in ss(s, 46):
    r = pair[row[0]][refname(row[1])]
    for k0, x in enumerate(
        [
            "directions_raw_segments",
            "directions_segment_first_by_participant",
            "directions_marginal_by_participant",
        ],
        2,
    ):
        matchnums(row[k0], r[x], 0)
for row in ss(s, 47):
    for j, (site, unit) in enumerate(
        [("HE", "person"), ("LB", "person"), ("HE", "segment"), ("LB", "segment")], 1
    ):
        r = single(
            rev, site=site, unit=unit, both_absolute_gaps_strictly_over=f"{float(row[0]):.8f}"
        )
        matchnums(row[j], [r["switches"], r["pct"]])
for row in ss(s, 48):
    for j, threshold in [(2, "0.5"), (4, "0.7")]:
        r = single(b, cohort=group(row[0]), algorithm=algname(row[1]), SR=threshold)
        matchnums(row[j], [r["large_in_retained"], r["retained"]], 0)
        matchnums(row[j + 1], coverage(r))
for row in ss(s, 49):
    r = single(tworef, cohort=group(row[0]), estimator=algname(row[1]))
    agree(
        list(map(cell, row[2:6])),
        [int(r[k]) for k in ["retained", "within_step", "within_elapsed", "changed"]],
    )
    matchnums(row[6], [r["visits_any_within_step"], r["visits"]], 0)
    matchnums(row[7], [r["visits_any_within_elapsed"], r["visits"]], 0)
for row, th in zip(ss(s, 50), ["all", "0.5", "0.7"]):
    r = single(b, cohort="CVA", algorithm="AGS", SR=th)
    none = int(r["visits_none"])
    no_valid = int(r["visits_none_within"])
    visits = int(r["visits"])
    agree(
        list(map(cell, row[1:])),
        [int(r["retained"]), int(r["usable"]), visits - no_valid, no_valid - none, none],
    )


# Compare the formatted manuscript against the four independently exported tables.
def main_table(number):
    p = args.out / "tables" / "main" / f"table_{number}.csv"
    with p.open(encoding="utf-8-sig", newline="") as fp:
        return list(csv.DictReader(fp))


for txt, rec in zip(ss(m, 0), main_table(1), strict=True):
    if rec["cohort"] != "All":
        assert rec["cohort"] in txt[0]
    matchnums(
        " ".join(txt[1:]),
        [
            rec[k]
            for k in (
                "all_people",
                "development",
                "test",
                "min_age",
                "max_age",
                "F",
                "M",
                "segments",
            )
        ],
        0,
    )
second = main_table(2)
for line in ss(m, 1):
    for name, text in zip(["step", "stride", "elapsed", "AGS"], line[2:], strict=True):
        item = single(second, site=line[1], foot_reference=refname(line[0]), estimator=name)
        actual = val(text)
        assert len(actual) == 5
        for x, k, places in zip(
            actual,
            ["typical_spm", "lower_spm", "upper_spm", "above", "pct"],
            [2, 2, 2, 0, 1],
            strict=True,
        ):
            value = float(item[k])
            # This endpoint is exactly 9/8. Use the independently verified rational
            # endpoint so binary rounding noise cannot turn a half-even 1.12 into 1.13.
            if (line[1], refname(line[0]), name, k) == ("LB", "step", "stride", "upper_spm"):
                exact = json.loads(
                    (args.out / "tables/paired/paired_check.json").read_text(encoding="utf8")
                )["endpoint_check"]
                reference = exact["exact_numerator"] / exact["exact_denominator"]
                assert abs(value - reference) < 1e-10
                value = reference
            agree(x, round(value, places))
for line, rec in zip(ss(m, 2), main_table(3), strict=True):
    agree(group(line[0]), rec["cohort"])
    agree(line[1], rec["site"])
    agree(algname(line[2]), rec["method"])
    matchnums(
        " ".join(line[3:7]), [rec[k] for k in ("step_above", "resolved", "new", "method_above")], 0
    )
    matchnums(line[-1], [rec[k] for k in ("change_pp", "lower_pp", "upper_pp")], 2)
for line, rec in zip(ss(m, 3), main_table(4), strict=True):
    agree(group(line[0]), rec["cohort"])
    agree(algname(line[1]), rec["estimator"])
    matchnums(
        " ".join(line[2:5]),
        [rec[k] for k in ("above_before", "above_after", "within", "retained")],
        0,
    )
    matchnums(line[-1], [rec[k] for k in ("coverage_pct", "lower_pct", "upper_pct")], 1)
print(
    "Passed",
    N - sbase,
    "comparisons involving manuscript Tables 1–4 and supporting Tables S21–S23.",
)
