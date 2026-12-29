# Finding a reported result

All paths below are relative to the run directory. Aggregate results live in `tables/`. Each analytical step starts in a separate Python process with its working directory set to `private/`. Keep the full run local. There are no study records in the source tree.

## Main results

| Location | Question | Output under `tables/` |
|---|---|---|
| Table 1 and Sec. 3.1 | Participants, visits, age range and segments | `main/table_1.csv`, `core/segments.json` |
| Table 2 | Typical error and proportion above tolerance for each site, estimator and reference | `main/table_2.csv` |
| Table 3 and Sec. 3.2 | Step reference held fixed, estimator replaced | `main/table_3.csv` |
| Sec. 3.3, Fig. 3 | Reading held fixed, foot reference replaced | `clinical/reference_reclassification.csv`, `clinical/example.json`, `clinical/gap_crossings.csv` |
| Secs. 3.3 and 4.1, Fig. 4 | Aggregation order, reversals and size of differences | `clinical/paired.json`, `clinical/reversal_size.csv`, `paired/switch_checks.json` |
| Sec. 3.4 | Complete event matching and local triplets | `core/flow.csv`, `core/stroke_flow.csv`, `core/new_results.csv` |
| Table 4 and Fig. 5 | Common forehead screen and per-visit availability | `main/table_4.csv`, `clinical/screening_fixed_rule.csv`, `clinical/screening_two_references.csv` |
| Sec. 3.6 | Head-only matching, longer walks, sampling perturbations | `review/head_flow.json`, `review/review_estimates.csv`, `clinical/DUO_check.json`, `core/estimates.csv` |

In `reference_reclassification.csv`, filter to `HE`, `stride`, `All` and tolerance `5`. The number of reclassified readings is the sum of `within_to_large` and `large_to_within`. Their difference is the net change in the count above tolerance. The post-stroke subgroup is `CVA`. Exactly 5 steps/min is within tolerance. The clinical step and stride comparisons are checked using fractions of 100-Hz sample counts.

In `clinical/paired.json`, `paired_participant` takes a participant's median error for each method, subtracts step from stride and then takes the median across participants. `paired_segment_first` subtracts the two absolute errors within each segment and then takes medians within and across participants. `marginal_difference` subtracts two group medians. Contrast changes use unrounded values. In `screening_two_references.csv`, visits without a reading equal `visits - visits_retained`. Visits with a reading above tolerance only are a separate outcome.

## Supporting information and appendix

| Tables | Files and lookup hints under `tables/` |
|---|---|
| S1–S2 | `core/cohorts.csv`, `core/calibration.json`, `core/regularity_grid.csv`, cohort entries in `core/estimates.csv`, `clinical/site_bootstrap.csv` |
| S3–S6 | `core/estimates.csv` for alternative detectors, timing, strict matching and window shifts, `core/flow.csv`, `paired/paired_check.json`, `clinical/strict_matching.csv` |
| S7–S8 | Entries containing `.sr.` in `core/estimates.csv`, `clinical/VGA.json` |
| S9–S10 | Earlier B1 comparator and limits of agreement in `core/estimates.csv` |
| S11 | `historical/s11_check.csv`, `review/grid_boundaries.json`, `core/packets.csv`, `review/integer_check.json` |
| S12 | `core/development.csv`, `core/folds.csv`, `core/rank.csv`, `core/sensitivity.csv` |
| S13 | `core/stroke_flow.csv`, `.common.` and `.nonoverlap.` entries in `core/new_results.csv` |
| S14–S16 | `review/review_estimates.csv` for typical errors, paired contrasts, cutoffs, omissions, site agreement, quantiles and root mean square errors. Also `clinical/algorithm_comparison.csv` |
| S17 | `.screen.` entries in `review/review_estimates.csv` and `clinical/screening_fixed_rule.csv` |
| S18–S19 | `DUO.` and `.head_only.` entries in `review/review_estimates.csv`, `review/head_flow.json`, `clinical/DUO_check.json` |
| S20 | `paired/paired_check.json`, `paired/switch_checks.json`, `clinical/paired.json` |
| S21 | `clinical/reference_reclassification.csv`, `clinical/label_subsets.csv`, `clinical/reclassification_sensitivity.json`, `clinical/gap_crossings.csv`, `clinical/example.json` |
| S22 | `clinical/reversal_size.csv`, `clinical/paired.json` |
| S23 | `clinical/screening_fixed_rule.csv`, `clinical/screening_two_references.csv` |
| A1 | Literature comparison, see the cited studies in the paper |
| A2–A3 | Agreement and conditions beginning with `fs`, `range`, `noise`, `lsb` or `lowpower` in `core/estimates.csv` |

The three estimate files contain 741, 104 and 685 rows in `core/estimates.csv`, `core/new_results.csv` and `review/review_estimates.csv`, respectively. Several result rows describe the same people and segments. HE means forehead, LB lower back, AGS autocorrelation-guided stride, SR step regularity and VGA visual gait assessment. B0 uses the reference window. The original B1 comparison can reuse detected bouts. The new head-only comparison in S19 enforces an ordered one-to-one assignment.

## Reproduction logic

1. [calibrate.py](engine/calibrate.py) runs eligibility on the 1,356 source trials and stratifies participants using the original code. The normalized ordered split, eligible walks and non-overlapping participant sets must match. Calibration uses the development group only.
2. [waveforms.py](engine/waveforms.py) rebuilds peaks and cadence for both sites from the clinical archive. [descriptives.py](engine/descriptives.py) verifies the development screen. [comparators.py](engine/comparators.py) computes simulations, the external comparator and the separate mobgap baseline.
3. [statistics_p4.py](engine/statistics_p4.py), [audit.py](engine/audit.py) and [review_stats.py](engine/review_stats.py) use paired participant resampling. The generator is PCG64 with seed 20261221 and 10,000 replicates. Streams 0–8 cover the test sample and eight cohorts. Stream 9 covers DUO-GAIT. [draws.json](engine/draws.json) supplies the clinical ordering and draw checksums. Repeated walks stay together. Failed denominators are counted for each statistic.
4. [extend_duo.py](engine/extend_duo.py) adds the external cadence summaries. [head_only.py](engine/head_only.py) estimates bouts before using the reference for matching. [integer_check.py](engine/integer_check.py) and [boundary_check.py](engine/boundary_check.py) check exact cutoffs and sample alignment.
5. [paired_audit.py](engine/paired_audit.py) and [check_review.py](engine/check_review.py) compute the reference, aggregation and screening endpoints. [crosscheck.py](engine/crosscheck.py) recomputes checks from the exported columns. [main_tables.py](engine/main_tables.py) assembles the main CSVs.
6. [plot_inputs.py](engine/plot_inputs.py) derives plot data inside `private/plot_inputs/`. [figures.py](engine/figures.py) renders plots as PDF, SVG, editable-text SVG and 600 dpi PNG. The schematic geometry is stored in [schematic.json](engine/schematic.json). The workflow diagram uses [Figure_1.tex](engine/Figure_1.tex).

To redraw just Figures 3 and 5 after a run that generated the plotting inputs, use the main Python environment from the repository root.

```sh
python jbme/engine/figures.py --data ../cadence-run/private/plot_inputs --out ../cadence-redraw --ids 3 5
```
