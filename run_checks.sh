#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 GAP_FAST=1
REF=$(mktemp)
md5sum output/production_v7/tables/*.csv output/traceability/extension_reasons_by_cell.csv > "$REF"
Rscript scripts/00_build_native.R
Rscript tests/test_fixtures.R
Rscript scripts/06_final_summary.R
Rscript scripts/11_extension_reasons.R
Rscript scripts/14_adjusted_summary.R
Rscript scripts/12_figures.R
Rscript scripts/19_two_finite_pieces.R
md5sum -c --quiet "$REF" && echo "All regenerated tables match the stored tables"
rm -f "$REF"
