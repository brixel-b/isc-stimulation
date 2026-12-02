#!/bin/bash
# PROTOCOL v7, steps 3-4 (approved 2 Dec 2026). Resumable (finished seeds are skipped). NP = parallel processes (default: all cores).
# 3) extension of the top-ranked setting to seeds 19-50 (48 networks in total, as v6 main);
# 4) the 14 v6 sensitivity ensembles, re-run with protocol v1.3 fitting around the top-ranked v7 setting (line, ALPHA 1e5, BG 1e4, H 5 m).
#    Network variants use their v7 re-calibrated factors (calib_net_v7_choice.json, H = 10 m as in their calibration);
#    'above' keeps its fixed, uncalibrated v6 definition (P21 1.2, 1e5/1e4, H 10 m).
cd "$(dirname "$0")"
export NP=${NP:-$(nproc)} SITE_L=80 SITE_DX=0.5 SUB=1 R_INT=0.5 SS_M=1e-7 FIT_WINDOWS=1 TAPER_R=0 DELTA=80e-6 EV_DIST=1.0 F_CLOSE=0.35 OMP_NUM_THREADS=1 \
       SEG_RULES=1 BC=edge MATCH_SRC_DP=0 FIT_PROTO=v13 SAVE_CURVES=1 ALPHA=1e5 BG=1e4 LINE=1 RATE_FAC=4
ens() { # TAG S0 N MODES -- env assignments
  TAG=$1; S0=$2; N=$3; shift 3; MODES=(); while [ "$1" != "--" ]; do MODES+=("$1"); shift; done; shift
  for MODE in "${MODES[@]}"; do
    env "$@" TAG=$TAG OPEN_MODE=$MODE python3 sitesec.py $S0 $N 2>&1 | grep -E "QC WARNING|Traceback|Error|seed" | sed "s/^/$TAG $MODE: /"
  done
}
C=out/concept_campaign/calib_net_v7_choice.json
get() { python3 -c "import json;print(json.load(open('$C'))['$1']['$2'])"; }
ens _v7_main 19 32 events events_rot --
ens _v7_L120 3 16 events events_rot -- SITE_L=120
ens _v7_d61 3 16 events events_rot -- DELTA=61e-6
ens _v7_d110 3 16 events events_rot -- DELTA=110e-6
ens _v7_ev2 3 16 events events_rot -- EV_DIST=2.0
ens _v7_noflow 3 16 events events_rot -- BC=noflow
ens _v7_match 3 16 events events_rot -- MATCH_SRC_DP=1
ens _v7_A 3 16 events_host events_host_rot --
ens _v7_B 3 16 pressure --
ens _v7_sparse 3 16 events events_rot -- BG_P21=0.4 ALPHA=$(get sparse ALPHA) BG=$(get sparse BG) RATE_FAC=2
ens _v7_dense 3 16 events events_rot -- BG_P21=1.2 ALPHA=$(get dense ALPHA) BG=$(get dense BG) RATE_FAC=2
ens _v7_long 3 16 events events_rot -- BG_ALPHA=2.0 ALPHA=$(get long ALPHA) BG=$(get long BG) RATE_FAC=2
ens _v7_short 3 16 events events_rot -- BG_ALPHA=3.0 ALPHA=$(get short ALPHA) BG=$(get short BG) RATE_FAC=2
ens _v7_semicorr 3 16 events events_rot -- BG_SEMICORR=1 ALPHA=$(get semicorr ALPHA) BG=$(get semicorr BG) RATE_FAC=2
ens _v7_above 3 16 events events_rot -- BG_P21=1.2 ALPHA=1e5 BG=1e4 RATE_FAC=2
echo "ALL DONE"
