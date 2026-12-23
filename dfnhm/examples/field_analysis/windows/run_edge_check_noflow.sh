#!/usr/bin/env bash
# Framework v2 step B, closed edge (Bernard 23 Dec 22:37; DESCRIPTIVE): for G1 (v16u8) then G0 (mb) at 160 m with a no-flow edge
# (P2N_BC=noflow): scaling seeds (first 8 spare seeds passing the topology screen), first stage (registered grid), then the edge check
# (downward flag and upward excess, both bars <= 10 %). Outputs in out/p2n/<model>_L160_noflow and out/edge_check_v1/<model>_L160_noflow.
# usage (server, from dfnhm/examples/field_analysis/windows):  bash run_edge_check_noflow.sh 8
set -euo pipefail
NP=${1:-8}; LOG=edge_noflow_$(date +%Y%m%d_%H%M).log
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
{
  echo "commit $(git rev-parse HEAD)  start $(date -Is)  np $NP  bc noflow"
  python p2n_run.py --part gate --model mb | tail -n1 | grep -qx PASS && echo "gate PASS" || { echo "GATE FAILED - stop"; exit 1; }
  for M in v16u8 mb; do
    SS=$(P2N_BC=noflow python edge_check_v1.py "$M" 160 --np "$NP" --screen_scaling 8 | tail -n1); echo "scaling seeds $M 160 noflow: $SS"
    P2N_BC=noflow P2N_2A_SEEDS="$SS" python p2n_run.py --part 2a --model "$M" --np "$NP" --site_l 160
    P2N_BC=noflow python edge_check_v1.py "$M" 160 --np "$NP"
  done
  echo "ALL DONE $(date -Is)"
} 2>&1 | grep -av --line-buffered RuntimeWarning | grep -av --line-buffered "rp = float" | tee "$LOG"
