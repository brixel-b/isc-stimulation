#!/bin/bash
# usage: run_var.sh TAG MODE [ENV=VAL ...]   one chunk (<= 570 s), resumable; 16 seeds (3-18)
cd /home/claude/audited/dfnhm/examples
export SITE_L=80 SITE_DX=0.5 SUB=1 ALPHA=1e5 BG=1e4 R_INT=0.5 SS_M=1e-7 RATE_FAC=1 FIT_WINDOWS=1 NP=2 BC=edge TAPER_R=0 DELTA=80e-6 EV_DIST=1.0 F_CLOSE=0.35
TAG=$1; MODE=$2; shift 2; for kv in "$@"; do export "$kv"; done
export TAG OPEN_MODE=$MODE
timeout 570 python3 sitesec.py 3 16 2>&1 | grep -E "QC WARNING|Traceback|Error" | tail -3
echo "$TAG $MODE: $(ls out/concept_campaign/site${TAG}_parts/${MODE}_[0-9]*.pkl 2>/dev/null | wc -l)/16"
