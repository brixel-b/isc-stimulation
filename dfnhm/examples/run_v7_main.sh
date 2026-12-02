#!/bin/bash
# PROTOCOL v7, steps 1-2 (approved 2 Dec 2026). Resumable: finished seeds are skipped.
# Step 1: variant calibration. Step 2: main ensemble (real + rotated, seeds 3-18) for the 7 settings
# (bootstrap-tied v7 calibration settings + the v6 setting as bridge). Base environment = run_v6s.sh, plus FIT_PROTO=v13, SAVE_CURVES=1.
cd /home/claude/audited/dfnhm/examples
python3 calib_net_v7.py 2>&1 | grep -v Warn | tail -2
export SITE_L=80 SITE_DX=0.5 SUB=1 R_INT=0.5 SS_M=1e-7 FIT_WINDOWS=1 NP=2 TAPER_R=0 DELTA=80e-6 EV_DIST=1.0 F_CLOSE=0.35 OMP_NUM_THREADS=1 SEG_RULES=1 BC=edge MATCH_SRC_DP=0 FIT_PROTO=v13 SAVE_CURVES=1
# TAG ALPHA BG LINE H
while read TAG AL BGV LN H; do
  for MODE in events events_rot; do for b in 3 11; do
    env TAG=$TAG ALPHA=$AL BG=$BGV LINE=$LN RATE_FAC=$(python3 -c "print(20/$H)") OPEN_MODE=$MODE python3 sitesec.py $b 8 2>&1 | grep -E "QC WARNING|Traceback|Error|seed" | sed "s/^/$TAG $MODE: /"
  done; done
done << 'LIST'
_v7_main 1e5 1e4 1 5
_v7_s2 1e4 1e4 0 10
_v7_s3 1e5 1e3 0 5
_v7_s4 1e4 1e4 0 5
_v7_s5 1e5 1e5 1 5
_v7_s6 1e5 1e4 1 10
_v7_v6set 1e5 1e3 1 10
LIST
echo "STEP2 DONE"
