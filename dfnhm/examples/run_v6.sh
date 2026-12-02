#!/bin/bash
# v6 protocol (pre-registered 2026-12-01 12:55): resumable driver for all v6 ensembles.
cd /home/claude/audited/dfnhm/examples
export SITE_L=80 SITE_DX=0.5 SUB=1 R_INT=0.5 SS_M=1e-7 RATE_FAC=2 FIT_WINDOWS=1 NP=2 TAPER_R=0 DELTA=80e-6 EV_DIST=1.0 F_CLOSE=0.35 OMP_NUM_THREADS=1 ALPHA=1e5 BG=1e3 LINE=1 SEG_RULES=1
run() { # TAG S0 N BC MATCH MODES...
  TAG=$1; S0=$2; N=$3; BCv=$4; MA=$5; shift 5
  for b in $(seq $S0 8 $((S0 + N - 1))); do
    n=$(( S0 + N - b < 8 ? S0 + N - b : 8 ))
    for MODE in "$@"; do
      TAG=$TAG BC=$BCv MATCH_SRC_DP=$MA OPEN_MODE=$MODE python3 sitesec.py $b $n 2>&1 | grep -E "QC WARNING|Traceback|Error|seed" | sed "s/^/$TAG $MODE: /"
    done
  done
}
run _v6 3 48 edge 0 events events_rot
run _v6_noflow 3 16 noflow 0 events events_rot
run _v6_match 3 16 edge 1 events events_rot
run _v6_A 3 16 edge 0 events_host events_host_rot
run _v6_B 3 16 edge 0 pressure
echo ALL DONE
