#!/bin/bash
# v9-U (log rev 318). Calibration (option a), then held-out runs. Resumable; never overwrites (CONFIG.json check).
set -e; cd "$(dirname "$0")"
for L in 3 5 7 9; do LAMU=$L MODE=a TAG=_v9Ucal$L python3 sitesec_v9U.py 3 12; done
# after choosing lambda (closest median usable-pair mean dlogD to 0.427), e.g. LSEL=5:
LSEL=${LSEL:?set LSEL to the chosen lambda}
LAMU=$LSEL MODE=a TAG=_v9Ua python3 sitesec_v9U.py 27 24
LAMU=$LSEL MODE=b TAG=_v9Ub python3 sitesec_v9U.py 27 24
