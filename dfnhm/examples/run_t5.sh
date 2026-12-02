#!/bin/bash
# Test 5: semicorrelated background transmissivity (Forsmark form), recalibrated on pre-stimulation data, then 16 + 16. Waits for test 4.
cd /home/claude/audited/dfnhm/examples
while pgrep -f run_t4.sh > /dev/null; do sleep 30; done
python3 calib_net.py 2>&1 | grep -v Warn | tail -1
C=out/concept_campaign/calib_net_choice.json
get() { python3 -c "import json;print(json.load(open('$C'))['semicorr']['$1'])"; }
export SITE_L=80 SITE_DX=0.5 SUB=1 R_INT=0.5 SS_M=1e-7 RATE_FAC=2 FIT_WINDOWS=1 NP=2 TAPER_R=0 DELTA=80e-6 EV_DIST=1.0 F_CLOSE=0.35 OMP_NUM_THREADS=1 LINE=1 SEG_RULES=1 BC=edge MATCH_SRC_DP=0 BG_SEMICORR=1 ALPHA=$(get ALPHA) BG=$(get BG)
echo "semicorr factors $ALPHA $BG"
for b in 3 11; do for MODE in events events_rot; do TAG=_v6_semicorr OPEN_MODE=$MODE python3 sitesec.py $b 8 2>&1 | grep -E "QC WARNING|Traceback|Error|seed" | sed "s/^/semicorr $MODE: /"; done; done
echo T5 DONE
