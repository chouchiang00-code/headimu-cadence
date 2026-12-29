"""Run the JBME analysis from three versioned public archives in a clean output folder."""

import argparse
import json
import os
import platform
import shutil
import subprocess
import sys
import time
from pathlib import Path

from sources import INPUTS, digest, resolve
from verify import verify

HERE = Path(__file__).resolve().parent
ENGINE = HERE / "engine"
ROOT = HERE.parent
PRIMARY = ("numpy", "pandas", "scipy", "matplotlib")
SECONDARY = ("numpy", "pandas", "scipy", "mobgap")
THREADS = (
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "OMP_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "BLIS_NUM_THREADS",
)


def environment(python, packages):
    snippet = """import importlib.metadata as m,json,sys,platform
print(json.dumps(dict(python=platform.python_version(),packages={k:m.version(k) for k in sys.argv[1:]})))"""
    return json.loads(
        subprocess.check_output([python, "-I", "-B", "-c", snippet, *packages], text=True)
    )


def preflight(mobgap, figures):
    deps = {
        "analysis": environment(sys.executable, PRIMARY),
        "detector": environment(mobgap, SECONDARY),
    }
    for name, profile in deps.items():
        if not profile["python"].startswith("3.12."):
            raise RuntimeError(f"Use CPython 3.12 for {name}")
        path = HERE / ("requirements.txt" if name == "analysis" else "requirements-mobgap.txt")
        pins = path.read_text(encoding="utf8").splitlines()
        for key, value in profile["packages"].items():
            if f"{key}=={value}" not in pins:
                raise RuntimeError(
                    f"Found {key}=={value} in {name}. Install {path.name} in this environment."
                )
    if figures == "all" and not shutil.which("xelatex"):
        raise RuntimeError(
            "Figure 1 needs XeLaTeX. Use --figures results for the other nine figures."
        )
    return deps


def sources_manifest():
    files = [
        ROOT / "config.json",
        ROOT / "run_pipeline.py",
        *(ROOT / "headimu").glob("*.py"),
        *HERE.glob("*.py"),
        *HERE.glob("requirements*.txt"),
        *(HERE / "benchmarks").glob("*.json"),
        *(p for p in ENGINE.iterdir() if p.is_file() and p.suffix in (".py", ".tex", ".json")),
    ]
    return {p.relative_to(ROOT).as_posix(): digest(p) for p in sorted(files)}


def steps(paths, private, output, mobgap, figures):
    def command(stem, *args, python=sys.executable):
        return [
            str(python),
            "-B",
            "-X",
            "utf8",
            "-u",
            str(ENGINE / (stem + ".py")),
            *map(str, args),
        ]

    yield "allocation", command("calibrate", paths["dataset.zip"], private)
    yield "clinical", command("waveforms")
    yield "cohort_and_screen", command("descriptives")
    yield "sensors", command("comparators", "sensors")
    yield "duo", command("comparators", "duo")
    yield "ionescu", command("comparators", "ionescu", python=mobgap)
    yield "historical_agreement", command("reference_audit", "--out", output / "tables/historical")
    yield "core", command("statistics_p4")
    yield "timing_and_training", command("audit")
    yield "extra_duo", command("extend_duo")
    yield "head_only", command("head_only")
    yield "sensitivity", command("review_stats")
    yield "integer_classification", command("integer_check")
    yield "grid_boundaries", command("boundary_check")
    yield "aggregation_order", command("paired_audit")
    yield "clinical_endpoints", command("check_review")
    yield "crosscheck", command("crosscheck")
    yield "tables", command("main_tables")
    if figures != "none":
        yield "plot_inputs", command("plot_inputs")
        yield "figures", command("figures", "--out", output / "figures")
    if figures == "all":
        yield (
            "workflow",
            [
                "xelatex",
                "-no-shell-escape",
                "-interaction=nonstopmode",
                "-halt-on-error",
                "Figure_1.tex",
            ],
        )


def run(data, output, mobgap, figures, fetch=False):
    output = output.expanduser().resolve()
    if output.exists() and (not output.is_dir() or any(output.iterdir())):
        raise FileExistsError(
            f"Choose a new or empty output directory. Existing results preserved at {output}"
        )
    if output == data.expanduser().resolve():
        raise ValueError("Keep the data folder separate from the output folder.")
    if not __debug__:
        raise RuntimeError("Assertions are required. Run without -O or PYTHONOPTIMIZE.")
    mobgap = Path(mobgap).expanduser().absolute()
    deps = preflight(mobgap, figures)
    paths = resolve(data, fetch)
    output.mkdir(exist_ok=True, parents=True)
    (output / ".gitignore").write_text("*\n", encoding="utf8")
    private = output / "private"
    private.mkdir(mode=0o700)
    logs = private / "logs"
    logs.mkdir()
    env = os.environ.copy()
    for key in ("PYTHONPATH", "PYTHONHOME", "PYTHONOPTIMIZE", "PYTHONSAFEPATH"):
        env.pop(key, None)
    env.update({k: "1" for k in THREADS})
    env.update(
        PYTHONUTF8="1",
        PYTHONHASHSEED="0",
        PYTHONDONTWRITEBYTECODE="1",
        PYTHONNOUSERSITE="1",
        MPLBACKEND="Agg",
        MPLCONFIGDIR=str(private / "mplconfig"),
        JBME_CLINICAL=str(paths["dataset.zip"]),
        JBME_DUO=str(paths["interim.zip"].parent),
        JBME_CORE=str(output / "tables/core"),
        JBME_REVIEW=str(output / "tables/review"),
        JBME_PAIRED=str(output / "tables/paired"),
        JBME_CLINICAL_TABLES=str(output / "tables/clinical"),
    )
    manifest = {
        "inputs": INPUTS,
        "software": deps,
        "system": platform.system(),
        "architecture": platform.machine(),
        "source_sha256": sources_manifest(),
        "figures": figures,
        "elapsed_seconds": {},
        "status": "started",
    }

    def save():
        (output / "run.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf8")

    save()
    stages = list(steps(paths, private, output, mobgap, figures))
    for position, (name, cmd) in enumerate(stages, 1):
        print(f"[{position:02d}/{len(stages)}] {name}", flush=True)
        if name == "workflow":
            shutil.copyfile(ENGINE / "Figure_1.tex", private / "Figure_1.tex")
        filename = logs / (name + ".log")
        start = time.monotonic()
        with filename.open("wb") as log:
            task = subprocess.run(cmd, cwd=private, env=env, stdout=log, stderr=subprocess.STDOUT)
        manifest["elapsed_seconds"][name] = round(time.monotonic() - start, 2)
        if task.returncode:
            manifest["status"] = "failed: " + name
            save()
            raise RuntimeError(f"Stage {name} failed. See local log {filename}")
        if name == "workflow":
            shutil.copyfile(private / "Figure_1.pdf", output / "figures/Figure_1.pdf")
        save()
    manifest["status"] = "checking"
    save()
    manifest["checks"] = verify(output, figures)
    manifest["status"] = "passed"
    save()
    print(json.dumps(manifest["checks"], indent=2))
    print("PASS. See run.json and tables/. Keep private/ and figure extracts local.")


def parse():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True, help="Input ZIP directory")
    parser.add_argument("--out", type=Path, required=True, help="New or empty output directory")
    parser.add_argument(
        "--mobgap-python",
        type=Path,
        required=True,
        help="Python executable of the separate detector environment",
    )
    parser.add_argument(
        "--figures",
        choices=["all", "results", "none"],
        default="results",
        help="all adds the XeLaTeX workflow, results makes nine plots, none computes tables only",
    )
    parser.add_argument(
        "--download", action="store_true", help="Fetch missing public archives, up to 5.22 GB"
    )
    return parser.parse_args()


if __name__ == "__main__":
    args = parse()
    run(args.data, args.out, args.mobgap_python, args.figures, args.download)
