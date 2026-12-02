#!/bin/bash
# Test 4 (concept figure): above-threshold network, not calibrated to the site (dense P21 1.2, background factor 1e4). 16 + 16.
cd /home/claude/audited/dfnhm/examples
export SITE_L=80 SITE_DX=0.5 SUB=1 R_INT=0.5 SS_M=1e-7 RATE_FAC=2 FIT_WINDOWS=1 NP=2 TAPER_R=0 DELTA=80e-6 EV_DIST=1.0 F_CLOSE=0.35 OMP_NUM_THREADS=1 LINE=1 SEG_RULES=1 BC=edge MATCH_SRC_DP=0 BG_P21=1.2 ALPHA=1e5 BG=1e4
for b in 3 11; do for MODE in events events_rot; do TAG=_v6_above OPEN_MODE=$MODE python3 sitesec.py $b 8 2>&1 | grep -E "QC WARNING|Traceback|Error|seed" | sed "s/^/above $MODE: /"; done; done
echo T4 DONE
