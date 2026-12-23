#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 GAP_FAST=1
T=output/traceability
mkdir -p "$T"
Rscript scripts/00_build_native.R
Rscript tests/test_fixtures.R | tee "$T/test_fixtures.out"
Rscript tests/test_fixtures_v4.R | tee "$T/test_fixtures_v4.out"
bash scripts/01_run_main.sh
bash scripts/02_decide_stage1.sh
bash scripts/03_run_extension.sh
bash scripts/04_decide_final.sh
OUT_DIR="$PWD/output/production_v7" STAGE=main Rscript scripts/05_audit.R | tee output/production_v7/audit_main.out
OUT_DIR="$PWD/output/production_v7" STAGE=extension Rscript scripts/05_audit.R | tee output/production_v7/audit_extension.out
Rscript scripts/06_final_summary.R
Rscript scripts/07_results_tables.R
Rscript scripts/08_paired_power.R
Rscript scripts/09_geometry_tally.R | tee output/production_v7/geometry_tally.out
Rscript scripts/10_method9_tally.R | tee output/production_v7/method9_tally.out
Rscript scripts/11_extension_reasons.R
Rscript scripts/16_cgd_example.R
Rscript scripts/17_cgd_arm_counts.R
bash scripts/13_adjusted_block.sh
Rscript scripts/14_adjusted_summary.R
Rscript scripts/12_figures.R
Rscript scripts/15_adjusted_nb_target.R | tee "$T/adjusted_nb_target.out"
Rscript scripts/18_design_bound.R | tee "$T/design_bound.out"
Rscript scripts/19_two_finite_pieces.R | tee "$T/check_two_finite.out"
Rscript scripts/20_scenario101_diagnostic.R | tee "$T/check_cell101.out"
Rscript scripts/21_scenario101_replay.R | tee "$T/replay_cell101.out"

newdir=$(mktemp -d "$T/rebuilt.XXXXXXXX")
python3 scripts/23_supplements.py "$newdir" --check
echo "Rebuilt supplementary files under $newdir"
