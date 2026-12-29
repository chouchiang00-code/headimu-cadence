# Cadence validation in short clinical walks

This workflow accompanies *Effects of Reference Choice and Error Aggregation on Cadence Validation in Short Clinical Walks*. It compares two questions on the same walks.

* If the wearable reading stays fixed, how often does changing the foot reference move that reading across tolerance?
* If the reference stays fixed, how often does changing the estimator resolve a large error or introduce one?

A second comparison takes the difference between two participant median errors or compares errors within each segment before taking medians. The screening analysis counts both eligible segments and visits without a reading.

Start from the **repository root**. Keep the full checkout. The eligibility and calibration pass imports `../run_pipeline.py`, `../config.json` and `../headimu/`. The subsequent waveform implementation reads the published ZIPs directly. The older manuscript build and its saved results are unnecessary.

## 1. Obtain the inputs

Use the versions below. Keep the three ZIP files intact in a flat directory. The total input size is 5,216,762,013 bytes. Plan for the downloads, two Python environments and additional space for generated files.

| Public study | File | Bytes | Required contents |
|---|---|---:|---|
| [Voisard et al., figshare version 1](https://doi.org/10.6084/m9.figshare.28806086.v1) | [dataset.zip](https://ndownloader.figshare.com/files/53704514) | 2,188,374,385 | Metadata, foot events, packet and provider-processed streams |
| [DUO-GAIT, Zenodo record 8244887](https://doi.org/10.5281/zenodo.8244887) | [interim.zip](https://zenodo.org/records/8244887/files/interim.zip?download=1) | 3,025,750,473 | Head sensor signals |
| Same DUO-GAIT record | [processed.zip](https://zenodo.org/records/8244887/files/processed.zip?download=1) | 2,637,155 | Left and right foot events and interval flags |

The optional `--download` flag retrieves missing archives from the public providers. If a provider rate-limits requests, download through the records above. The program verifies byte counts and SHA-256 digests in [sources.py](sources.py) before analysis. A mismatch stops the run. Do not substitute a different release or extract the archives. For users of the previous directory layout, a parent containing `downloads/dataset.zip` and `external/duogait/{interim,processed}.zip` is also accepted.

The clinical archive is available under CC BY 4.0. DUO-GAIT uses CC BY 3.0 Germany. Follow the dataset terms and cite both datasets when using the data. This repository distributes code and aggregate verification digests. Please keep all run folders local. They contain individual observations, event times, calibration records and figure extracts.

## 2. Install two environments

Tested with 64-bit CPython 3.12.14 on Windows. The primary and mobgap environments have different NumPy and pandas versions. Use the separate requirements files in this directory. No GPU or external service is needed after downloading dependencies and data.

From PowerShell, run

```powershell
py -3.12 -m venv .venv-jbme
py -3.12 -m venv .venv-ionescu
$main = ".\.venv-jbme\Scripts\python.exe"
$detector = ".\.venv-ionescu\Scripts\python.exe"
& $main -m pip install -r jbme/requirements.txt
& $detector -m pip install -r jbme/requirements-mobgap.txt
& $main -m unittest discover -s jbme/tests
```

From a POSIX shell, the corresponding commands are

```sh
python3.12 -m venv .venv-jbme
python3.12 -m venv .venv-ionescu
main=.venv-jbme/bin/python
detector=.venv-ionescu/bin/python
"$main" -m pip install -r jbme/requirements.txt
"$detector" -m pip install -r jbme/requirements-mobgap.txt
"$main" -m unittest discover -s jbme/tests
```

The synthetic tests run offline. Use a standard interpreter with assertions enabled. The reproduction script checks the Python minor version and the key package pins before reading the data.

## 3. Run from the public archives

PowerShell example for all numerical results and all ten figures, including the XeLaTeX workflow diagram

```powershell
& $main jbme/reproduce.py --data ../cadence-data --download --out ../cadence-run --mobgap-python $detector --figures all
& $main jbme/verify.py --out ../cadence-run
```

POSIX equivalent

```sh
"$main" jbme/reproduce.py --data ../cadence-data --download --out ../cadence-run --mobgap-python "$detector" --figures all
"$main" jbme/verify.py --out ../cadence-run
```

* Omit `--download` for an offline run with existing archives.
* `--figures all` also builds Figure 1 from [TikZ source](engine/Figure_1.tex). It requires `xelatex` on PATH with the standalone, fontspec and TikZ packages. Use Arial for the original typography.
* `--figures results` is the default. It builds the nine numerical figures without TeX. The plotting code tries Arial, Liberation Sans and then DejaVu Sans. Font substitution and PDF metadata can change file bytes.
* `--figures none` runs all statistical stages and verifies the tables without rendering any figures.
* Use a new or empty output directory for each run. Individual steps log to `private/logs/`. The script stops on a failed stage. The example commands are separate commands, so inspect the exit status and `run.json` before using the results.

For an input-only check, run `python jbme/sources.py --data ../cadence-data`. This command needs only Python 3.12.

## 4. Read and verify the outputs

A completed run records `"status": "passed"` in `run.json`, along with source hashes, software versions, input metadata, elapsed time by stage and verification results. The [output index](OUTPUTS.md) maps the paper to individual files. Start with `tables/main/table_1.csv` through `table_4.csv`. For the reference switch, see `tables/clinical/reference_reclassification.csv`. For the screening and visit comparison, see `tables/clinical/screening_two_references.csv`.

[verify.py](verify.py) checks 39 aggregate files, including 1,530 estimate rows, against [aggregate signatures](benchmarks/aggregates.json). It normalizes line endings, numeric representations and rounding to six decimal places. File hashes of source inputs, platform metadata and optional direct comparisons are excluded from these numerical signatures. It separately checks the principal counts, aggregation contrasts, figure presence and plotted-label layout reports. A digest mismatch requires inspection, including possible effects of numerical libraries on different platforms. The checks do not assess the validity of the original foot events.

The main numerical checks include 147 of 1,860 forehead stride readings changing classification, with 105 moving above tolerance and 42 moving within tolerance. After stroke, 40 readings exceed tolerance under each reference, 27 under both. Under the fixed regularity screen, 59 of 60 retained AGS readings meet the median-based tolerance after stroke, and 19 of 39 visits have no reading.

### Historical comparisons and scope

The routine run checks sorted row keys, missingness and all 40 numerical fields in Table S11 against whole-column digests made from the historical exports. Several shifted grids with bin width 10⁻⁸ make the comparison robust to small rounding differences. The historical exports themselves contain record-level data and are excluded. To calculate the exact historical maximum deviation, owners of all seven original CSVs listed in [reference_audit.py](engine/reference_audit.py) can additionally run

```sh
python jbme/engine/reference_audit.py --work ../cadence-run/private/work --out ../cadence-run/tables/historical --historical /path/to/original-exports
```

Table S12 is a reconstruction. Original candidate predictions and fold assignments are unavailable. The code uses eight reconstructed candidates, a deterministic participant-level allocation and 200 additional fivefold allocations. Their common calibration and post hoc status matter for interpretation. The original historical selection tally is not an output of the reconstructed folds. The public workflow reproduces the analyses and numerical figure inputs. It does not generate the manuscript, reproduce patient recruitment or independently establish clinical accuracy.

### Optional Word check

Authors who have the formatted manuscript can install `python-docx==1.2.0` in a separate environment and run the following read-only check. The manuscript is not required for the numerical pipeline and is not included in this repository.

```sh
python jbme/check_tables.py --word /path/to/Word --out ../cadence-run
```

This compares the main table cells and selected supporting cells in Tables S21–S23 against regenerated values. It uses the exact rational endpoint for the lower-back interval that rounds to 1.12. The script expects `01_Manuscript.docx` and `02_Supporting_Information.docx` with the published table order.
