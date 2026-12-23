#!/usr/bin/env bash
# Step 2 (P2N), registered rerun at a larger domain (section 2 of p2n_prereg.md: 160 m if the 80 m boundary check fails).
# Same as run_p2n.sh with --site_l passed to every part; outputs go to out/p2n/<model>_L<site_l>/.
# usage (from dfnhm/examples/field_analysis/windows):  bash run_p2n_L.sh mb 8 160   |   bash run_p2n_L.sh v15 8 160
set -euo pipefail
M=$1; NP=${2:-8}; L=${3:-160}; LOG=p2n_${M}_L${L}_$(date +%Y%m%d_%H%M).log
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
{
  echo "commit $(git rev-parse HEAD)  start $(date -Is)  model $M  np $NP  site_l $L"
  python p2n_run.py --part gate --model "$M" | tee /dev/stderr | tail -n1 | grep -qx PASS || { echo "GATE FAILED - stop"; exit 1; }
  python p2n_run.py --part 2a --model "$M" --np "$NP" --site_l "$L"
  python p2n_run.py --part 2b --model "$M" --np "$NP" --site_l "$L"
  python p2n_run.py --part summary --model "$M" --site_l "$L"
  echo "ALL DONE $(date -Is)"
} 2>&1 | tee "$LOG"
