#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 GAP_FAST=1 CORES="${CORES:-4}" CHUNK_SIZE=250 STAGE=extension CELLS=1,2,3,4,5,6,7,8 BUDGET="${BUDGET:-100000}"
export OUT_DIR="$PWD/output/production_v7"
Rscript R/run_grid.R
