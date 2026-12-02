#!/bin/bash
# v6 sensitivity protocol (pre-registered 2026-12-01 16:50). Resumable.
cd /home/claude/audited/dfnhm/examples
python3 calib_net.py 2>&1 | grep -v Warn | tail -2
export SITE_L=80 SITE_DX=0.5 SUB=1 R_INT=0.5 SS_M=1e-7 RATE_FAC=2 FIT_WINDOWS=1 NP=2 TAPER_R=0 DELTA=80e-6 EV_DIST=1.0 F_CLOSE=0.35 OMP_NUM_THREADS=1 ALPHA=1e5 BG=1e3 LINE=1 SEG_RULES=1 BC=edge MATCH_SRC_DP=0
ens() { # TAG then env assignments
  TAG=$1; shift
  for b in 3 11; do for MODE in events events_rot; do
    env "$@" TAG=$TAG OPEN_MODE=$MODE python3 sitesec.py $b 8 2>&1 | grep -E "QC WARNING|Traceback|Error|seed" | sed "s/^/$TAG $MODE: /"
  done; done
}
C=out/concept_campaign/calib_net_choice.json
get() { python3 -c "import json;print(json.load(open('$C'))['$1']['$2'])"; }
ens _v6_L120 SITE_L=120
ens _v6_sparse BG_P21=0.4 ALPHA=$(get sparse ALPHA) BG=$(get sparse BG)
ens _v6_dense BG_P21=1.2 ALPHA=$(get dense ALPHA) BG=$(get dense BG)
ens _v6_long BG_ALPHA=2.0 ALPHA=$(get long ALPHA) BG=$(get long BG)
ens _v6_short BG_ALPHA=3.0 ALPHA=$(get short ALPHA) BG=$(get short BG)
ens _v6_d61 DELTA=61e-6
ens _v6_d110 DELTA=110e-6
ens _v6_ev2 EV_DIST=2.0
echo ALL DONE
