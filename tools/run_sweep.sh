#!/usr/bin/env bash
# Usage: tools/run_sweep.sh sweeps/stage1_mw.yaml [workers]
# Runs one sweep in the background with one BLAS thread per worker; resumable.
set -euo pipefail
spec="$1"; workers="${2:-$(( $(nproc) - 2 ))}"
name="$(basename "$spec" .yaml)"
mkdir -p results/"$name"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
nohup sidp-sweep "$spec" --out results/"$name" --workers "$workers" \
  > results/"$name"/nohup.out 2>&1 &
echo "started $name (pid $!, $workers workers); log: results/$name/sweep.log"
