#!/bin/bash
# v4 protocol (pre-registered 2026-11-30): one resumable chunk (<=570 s) of one ensemble.  Usage: ./run_v4.sh <TAG> <events|events_rot>
# Re-run the same command until it reports no remaining seeds; finished networks are skipped.
cd /home/claude/audited/dfnhm/examples
export SITE_L=80 SITE_DX=0.5 SUB=1 ALPHA=1e5 BG=1e4 R_INT=0.5 SS_M=1e-7 RATE_FAC=1 FIT_WINDOWS=1 NP=2 BC=edge TAPER_R=0 DELTA=80e-6 EV_DIST=1.0 F_CLOSE=0.35
TAG=$1; MODE=$2; S0=3; N=16
case $TAG in
  _v4) N=48 ;;
  _v4_ev05) EV_DIST=0.5 ;; _v4_ev2) EV_DIST=2.0 ;;
  _v4_d61) DELTA=61e-6 ;; _v4_d110) DELTA=110e-6 ;;
  _v4_fc0) F_CLOSE=0.0 ;; _v4_fc50) F_CLOSE=0.5 ;;
  _v4_noflow) BC=noflow ;; _v4_taper25) TAPER_R=25 ;;
  *) echo "unknown TAG $TAG"; exit 1 ;;
esac
export TAG OPEN_MODE=$MODE EV_DIST DELTA F_CLOSE BC TAPER_R
done_n=$(ls out/concept_campaign/site${TAG}_parts/${MODE}_[0-9]*.pkl 2>/dev/null | wc -l)
if [ "$done_n" -ge "$N" ]; then echo "$TAG $MODE complete ($done_n/$N)"; exit 0; fi
timeout 570 python3 sitesec.py $S0 $N 2>&1 | grep -v Warn | grep -E "QC WARNING|seed" | tail -3
echo "$TAG $MODE: $(ls out/concept_campaign/site${TAG}_parts/${MODE}_[0-9]*.pkl 2>/dev/null | wc -l)/$N"
