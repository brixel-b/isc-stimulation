#!/usr/bin/env bash
# Step 2 (P2N) full run for one model, on the server: gate -> Phase 2a -> Phase 2b -> summary. Stops at the first failure.
# usage (from dfnhm/examples/field_analysis/windows):  bash run_p2n.sh mb 8   |   bash run_p2n.sh v15 8
set -euo pipefail
M=$1; NP=${2:-8}; LOG=p2n_${M}_$(date +%Y%m%d_%H%M).log
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
{
  echo "commit $(git rev-parse HEAD)  start $(date -Is)  model $M  np $NP"
  python p2n_run.py --part gate --model "$M" | tee /dev/stderr | tail -n1 | grep -qx PASS || { echo "GATE FAILED - stop"; exit 1; }
  python p2n_run.py --part 2a --model "$M" --np "$NP"
  python p2n_run.py --part 2b --model "$M" --np "$NP"
  python p2n_run.py --part summary --model "$M"
  echo "ALL DONE $(date -Is)"
} 2>&1 | tee "$LOG"
