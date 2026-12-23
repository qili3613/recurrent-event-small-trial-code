# Code for "Testing recurrent-event rate ratios in small randomised trials and the limits of robust score intervals"

This repository holds the code and stored results for the paper "Testing recurrent-event rate ratios in small randomised trials and the limits of robust score intervals: a prespecified simulation study" and its supplementary material.

The study compares 19 tests and intervals for the rate ratio of recurrent events across 190 simulation scenarios, applies a prespecified decision rule, and illustrates the methods on a subsample of the chronic granulomatous disease (CGD) trial. No participant data were collected for this work. The CGD data are the `cgd` data set that ships with the R package survival.

## Requirements

- R 4.3.3
- R packages, as used for the paper (see R_versions.txt): survival 3.5.8, MASS 7.3.60.0.1, brglm2 0.9.2, sandwich 3.1.0, here 1.0.1, digest 0.6.34, gmp 0.7.4 and ggplot2 3.4.4. The package parallel comes with R.
- A C++ compiler that `R CMD SHLIB` can use (Rtools on Windows, the Xcode command line tools on macOS, g++ on Linux). The compiled score routine in native/gapfast.cpp is built by scripts/00_build_native.R.
- Python 3 (standard library only) and the shell tools cmp and mktemp, used by the checks.
- The simulation scripts use forked processes (`parallel::mclapply`), so the full simulation runs on Linux or macOS.

## How to run

All scripts are run from the repository root. Paths are set with `here::here()`, so the repository can sit in any folder.

Quick check, under a minute:

```
bash run_checks.sh
```

This works in a temporary copy of the repository, so the stored files are never overwritten. It builds the compiled routine, runs the 12 unit tests in tests/test_fixtures.R and the 28 fixed test cases in tests/test_fixtures_v4.R, rebuilds the summary tables, the adjusted-analysis table and the extension record from the stored results, compares each with the stored file byte by byte, rebuilds the 2 published supplement CSV files (Tables S5 and S9) and compares them in the same way, redraws the 4 figures, and reruns the two-piece score set example with its endpoints checked. Any failure stops the script with a nonzero exit status. A successful run ends with "Matched 8 regenerated CSVs and both publication exports". Table S9 is rebuilt from the stored paired differences, because regenerating those needs the trial-level files, and the figures are checked for existence only.

Full reproduction from nothing:

```
bash run_all.sh
```

This reruns the whole simulation, the prespecified decision, the audits and every summary. The main grid took about 6.5 hours and the extension stage about 1 hour on 4 cores. Set the number of cores with the environment variable CORES (default 4). Every trial is generated from a fixed seed per scenario and replicate block, so a rerun gives the same decisions and tables.

## What each script produces

Scripts 01 to 04 and 08 to 10 and 21 read or write the trial-level result files in output/production_v7/chunks. Those files (about 500 MB) are not stored in the repository. They are recreated by scripts 01 and 03.

| Script | Output | Paper |
|---|---|---|
| 00_build_native.R | native/gapfast shared library | Compiled score routine used by all simulations |
| 01_run_main.sh | output/production_v7/chunks/main, chunk_log_main.csv, scenario_grid_main.csv | Main simulation stage, Sections 2.5 and 3.1 |
| 02_decide_stage1.sh | decide_stage1.out | Prespecified extension triggers, Sections 2.5 and 2.6 |
| 03_run_extension.sh | output/production_v7/chunks/extension, chunk_log_extension.csv, scenario_grid_extension.csv | Extension stage for the 8 triggered decision scenarios |
| 04_decide_final.sh | decide_final.out, decision_stream.rds | Final prespecified decision, Table 2 |
| 05_audit.R | audit_main.csv, audit_extension.csv and .out files | Independent recomputation audit, Supplement S3 and S7 |
| 06_final_summary.R | printed summary | Decision summary in Sections 3.2 and 3.3, with counts below the size band, above it and failing the size rule shown separately |
| 07_results_tables.R | pooled_all.csv, table_decision_cells.csv, table_broader_size.csv, broader_failures_recommended.csv, table_intervals.csv, table_power.csv | Tables 2 to 4, Supplement Tables S4 and S5 |
| 08_paired_power.R | paired_power_differences.csv | Supplement Tables S6 and S9 |
| 09_geometry_tally.R | score_geometry_by_cell.csv, geometry_tally.out | Score set shapes, Figure 3, Supplement S4 |
| 10_method9_tally.R | method9_status_by_cell.csv, method9_tally.out | Bias-reduced negative binomial fitting status, Supplement S3 |
| 11_extension_reasons.R | output/traceability/extension_reasons_by_cell.csv | Why each decision scenario was extended, Supplement Table S8 |
| 12_figures.R | figures/figure1 to figure4 (PDF, PNG, TIFF) | Figures 1 to 4 |
| 13_adjusted_block.sh | output/v2/adjusted/adj_01.rds to adj_06.rds | Covariate-adjusted block, Supplement S6 |
| 14_adjusted_summary.R | adjusted_block.csv | Supplement S6 and Table S7 |
| 15_adjusted_nb_target.R | output/traceability/adjusted_nb_target.out | Adjusted negative binomial target ratio 0.50294, Supplement S6 |
| 16_cgd_example.R | cgd_description.csv, cgd_example.csv | Worked example, Sections 2.7 and 3.6 and Figure 4 |
| 17_cgd_arm_counts.R | output/traceability/cgd_arm_counts.csv | Arm-level and overlapping event counts in the CGD example |
| 18_design_bound.R | output/traceability/design_bound.out | Design-stage bound of Proposition 4 (Supplement S4 and Table S2), availability limits in the sparse 3:1 scenario, and the targets in Supplement Table S3 |
| 19_two_finite_pieces.R | output/traceability/check_two_finite.out | Score set made of 2 finite intervals, Supplement S4 Example 6 |
| 20_scenario101_diagnostic.R | output/traceability/check_cell101.out | 20,000 independent trials for scenario 101, Supplement S7 |
| 21_scenario101_replay.R | output/traceability/replay_cell101.out | Replay of a stored block of scenario 101, Supplement S7 |
| 22_compare_runs.R | output/traceability/run1_vs_run2_chunks.csv | Comparison of the 421 blocks shared by the stopped first run and the final run, Supplement S3 |
| 23_supplements.py | supplementary_table_S5_all_results.csv and supplementary_table_S9_paired_power.csv in a chosen folder | Supplement Tables S5 and S9, rebuilt from pooled_all.csv, the scenario grid and paired_power_differences.csv |

Tables named in the Output column are written to output/production_v7/tables unless another folder is given. The files supplementary_table_S5_all_results.csv and supplementary_table_S9_paired_power.csv in that folder are the supplement tables as published, built from these tables.

Script 18 takes about 9 minutes, script 20 about 2 minutes and script 15 about 30 seconds. Script 22 compares the final run with the first run, which was stopped after 421 of 3,120 blocks because the time-based stopping rule for method 9 could not be replayed. The first run is not stored here, so the comparison is kept as a record in output/traceability/run1_vs_run2_chunks.csv.

## Code layout

- R/functions.R, R/functions2.R and R/functions3.R. Data generation, the 19 methods, score sets and their geometry.
- R/fast.R and native/gapfast.cpp. Compiled robust score computation, identical to the R version.
- R/nb_rule.R. Fixed-step stopping rule for the bias-reduced negative binomial fit (method 9).
- R/core.R. Loads the method library.
- R/grid.R. The 190 scenarios, their seeds and the reference values of each target.
- R/nb_targets.R, R/nb_targets_mech.R, R/true_effect.R and R/reference.R. Population targets (LWYY, working negative binomial and crude ratios).
- R/run_grid.R and R/stage_io.R. Block-wise simulation with checked manifests and resumable output.
- R/decision_rule.R, R/decide.R and R/decide_stream.R. The prespecified decision rule and extension triggers.
- R/audit_plan.R, R/audit_mask.R, R/audit_stream.R and R/audit_extra.R. Independent recomputation of a frozen random sample of stored results.
- R/summarise_v4.R and R/validate.R. Summaries and integrity checks.
- R/adjusted.R. Covariate-adjusted block.
- output/v4/audit_indices_frozen.csv and output/v4/extension_candidates.csv. Frozen audit sample and extension candidates, checked by checksum before use.

## Build record

The results were produced with the frozen build whose fingerprint is 57c9b4907bd8050a833dab962af93aa7. The files in this repository are that build with code comments removed. The parsed R code and the C++ tokens are unchanged, but file checksums differ, so a fresh run records a new code fingerprint in each block manifest. The numbers do not change.

## Licence

MIT. See LICENSE.

## Citation

See CITATION.cff. The paper reference will be added on publication.
