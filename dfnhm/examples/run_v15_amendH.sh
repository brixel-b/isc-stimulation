#!/usr/bin/env bash
# Amendment A1 (v15_amendment_H.md): H = 60, 80, 120 m added to the frozen primary Phase 2a runs. Run from ~/p2a_package.
set -euo pipefail
cd "$(dirname "$0")"; ROOT=$(pwd); PY=$ROOT/.venv/bin/python; NP=${NP:-$(( $(nproc --all) - 1 ))}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd dfnhm/examples; D=out/concept_campaign/calib_v15_A1
mkdir -p $D && cp -n out/concept_campaign/calib_v15/*.pkl $D/
echo "== A1 start $(date), $(ls $D | wc -l) runs copied, $NP processes" | tee "$ROOT/a1_run.log"
for H in 60 80 120; do for L in 0 1; do
  $PY calib_v15.py $D --np "$NP" --fix $H $L BC=tunnel TUN_BUF=1.5 2>&1 | sed '/Warning/d;/whmean/d;/QC WARNING/d' | tee -a "$ROOT/a1_run.log"
done; done
echo "== final choice over all H" | tee -a "$ROOT/a1_run.log"
$PY -c "import calib_v15 as C; ch, g = C.summarise('$D'); print('A1 choice', ch); print(g.head(8).round(2).to_string(index=False))" 2>&1 | sed '/Warning/d' | tee -a "$ROOT/a1_run.log"
cd "$ROOT"; ( cd dfnhm/examples && find $D -type f | sort | xargs sha256sum ) > MANIFEST_a1.sha256
tar -czf a1_results.tar.gz -C dfnhm/examples $(cd dfnhm/examples && ls -d ${D}*) -C "$ROOT" MANIFEST_a1.sha256 a1_run.log
sha256sum a1_results.tar.gz; echo "DONE $(date) - copy a1_results.tar.gz back"
