#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export OPENBLAS_NUM_THREADS=1 GAP_FAST=1 OUT_DIR="$PWD/output/production_v7"
Rscript R/decide_stream.R | tee output/production_v7/decide_stage1.out
