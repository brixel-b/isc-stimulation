#!/bin/bash
# audit rerun 2026-12-02: v6 no-flow ensemble with the backward-error QC added (physics unchanged)
cd "$(dirname "$0")"
export SITE_L=80 SITE_DX=0.5 SUB=1 R_INT=0.5 SS_M=1e-7 RATE_FAC=2 FIT_WINDOWS=1 NP=4 TAPER_R=0 DELTA=80e-6 EV_DIST=1.0 F_CLOSE=0.35 OMP_NUM_THREADS=1 ALPHA=1e5 BG=1e3 LINE=1 SEG_RULES=1
for b in 3 11; do for MODE in events events_rot; do
  TAG=_v6_noflow BC=noflow MATCH_SRC_DP=0 OPEN_MODE=$MODE python3 sitesec.py $b 8 2>&1 | grep -E "QC WARNING|Traceback|Error|seed" | sed "s/^/noflow $MODE: /"
done; done; echo ALL DONE
