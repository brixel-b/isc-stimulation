#!/usr/bin/env bash
# Amendment A2: Phase 2a for M-B (corrected v13). Run from ~/p2a_package after unpacking mb_addon.tar.gz there.
set -euo pipefail
cd "$(dirname "$0")"; ROOT=$(pwd); PY=$ROOT/.venv/bin/python; NP=${NP:-$(( $(nproc --all) - 1 ))}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd dfnhm/examples
echo "== M-B gate $(date)"; $PY run_mb_calib.py --part gate 2>&1 | sed '/Warning/d' | tee "$ROOT/mb_gate.log"
tail -1 "$ROOT/mb_gate.log" | grep -q '^PASS' || { echo "GATE FAILED: send mb_gate.log"; exit 1; }
echo "== M-B calibration $(date), $NP processes" | tee "$ROOT/mb_run.log"
$PY run_mb_calib.py --part main --np "$NP" 2>&1 | sed '/Warning/d;/whmean/d;/QC WARNING/d' | tee -a "$ROOT/mb_run.log"
cd "$ROOT"; ( cd dfnhm/examples && find out/concept_campaign -name 'calib_mb*' -type f | sort | xargs sha256sum; find out/concept_campaign/calib_mb -type f | sort | xargs sha256sum ) > MANIFEST_mb.sha256
tar -czf mb_results.tar.gz -C dfnhm/examples out/concept_campaign/calib_mb $(cd dfnhm/examples && ls out/concept_campaign/calib_mb_* 2>/dev/null) -C "$ROOT" MANIFEST_mb.sha256 mb_gate.log mb_run.log
sha256sum mb_results.tar.gz; echo "DONE $(date) - copy mb_results.tar.gz back"
