#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
base="$PWD"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 GAP_FAST=1
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
td=output/production_v7/tables
tr=output/traceability
mkdir -p "$work/$td" "$work/$tr" "$work/figures"
cp -R .here R native tests scripts "$work/"
cp -R output/v2 "$work/output/"
cp output/production_v7/{decision_stream.rds,scenario_grid_main.csv} "$work/output/production_v7/"
cp "$td"/{cgd_example,score_geometry_by_cell,paired_power_differences,supplementary_table_S5_all_results,supplementary_table_S9_paired_power}.csv "$work/$td/"
cd "$work"
Rscript scripts/00_build_native.R
Rscript tests/test_fixtures.R
Rscript tests/test_fixtures_v4.R
Rscript scripts/06_final_summary.R
Rscript scripts/07_results_tables.R
Rscript scripts/11_extension_reasons.R
Rscript scripts/14_adjusted_summary.R
for k in pooled_all table_decision_cells table_broader_size broader_failures_recommended table_intervals table_power adjusted_block; do
 cmp "$base/$td/$k.csv" "$td/$k.csv"
done
cmp "$base/$tr/extension_reasons_by_cell.csv" "$tr/extension_reasons_by_cell.csv"
python3 scripts/23_supplements.py regenerated --check
Rscript scripts/12_figures.R
for g in figure1_size figure2_onesided figure3_score_sets figure4_cgd; do
 for ext in pdf png tiff; do test -s "figures/$g.$ext"; done
done
Rscript scripts/19_two_finite_pieces.R
echo "Matched 8 regenerated CSVs and both publication exports. S9 uses stored paired differences. Figure files checked for existence and size only."
