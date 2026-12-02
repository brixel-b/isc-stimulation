#!/bin/bash
# v5 protocol (pre-registered 2026-12-01): resumable driver. Usage: ./run_v5.sh   (runs all three ensembles, real and rotated interleaved in blocks of 8 seeds)
cd /home/claude/audited/dfnhm/examples
export SITE_L=80 SITE_DX=0.5 SUB=1 R_INT=0.5 SS_M=1e-7 RATE_FAC=2 FIT_WINDOWS=1 NP=2 BC=edge TAPER_R=0 DELTA=80e-6 EV_DIST=1.0 F_CLOSE=0.35 OMP_NUM_THREADS=1
run() { # TAG ALPHA BG LINE S0 N
  for b in $(seq $5 8 $(($5 + $6 - 1))); do
    n=$(( $5 + $6 - b < 8 ? $5 + $6 - b : 8 ))
    for MODE in events events_rot; do
      TAG=$1 ALPHA=$2 BG=$3 LINE=$4 OPEN_MODE=$MODE python3 sitesec.py $b $n 2>&1 | grep -E "QC WARNING|Traceback|Error|seed" | sed "s/^/$1 $MODE: /"
    done
  done
}
run _v5 1e5 1e3 1 3 48
run _v5_a4b4 1e4 1e4 1 3 16
run _v5_point 1e4 1e3 0 3 16
echo ALL DONE
