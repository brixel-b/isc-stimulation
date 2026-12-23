#!/usr/bin/env bash
# Framework v2 step B (plan section 12.B; DESCRIPTIVE): edge check. For G1 (v16u8) then G0 (mb):
#   80 m: edge check at the existing first-stage choice (out/p2n/<model>/2a_choice.json)
#   160 m: first stage (registered grid, on the first 8 spare seeds 3-26 passing the topology screen; Bernard 17:10), then edge check at its choice
# usage (server, from dfnhm/examples/field_analysis/windows):  bash run_edge_check.sh 8
set -euo pipefail
NP=${1:-8}; LOG=edge_check_$(date +%Y%m%d_%H%M).log
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
{
  echo "commit $(git rev-parse HEAD)  start $(date -Is)  np $NP"
  python p2n_run.py --part gate --model mb | tee /dev/stderr | tail -n1 | grep -qx PASS || { echo "GATE FAILED - stop"; exit 1; }
  for M in v16u8 mb; do
    python edge_check_v1.py "$M" 80 --np "$NP"
    SS=$(python edge_check_v1.py "$M" 160 --np "$NP" --screen_scaling 8 | tail -n1); echo "scaling seeds $M 160: $SS"
    P2N_2A_SEEDS="$SS" python p2n_run.py --part 2a --model "$M" --np "$NP" --site_l 160
    python edge_check_v1.py "$M" 160 --np "$NP"
  done
  echo "ALL DONE $(date -Is)"
} 2>&1 | grep -av --line-buffered RuntimeWarning | grep -av --line-buffered "rp = float" | tee "$LOG"
