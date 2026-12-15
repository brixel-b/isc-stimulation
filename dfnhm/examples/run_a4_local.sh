#!/bin/bash
# A4 runs (tag v15-A4-prereg-20261215), resumable: every part skips files that already exist. Two shards in parallel (2 cores).
# Usage: bash run_a4_local.sh   (repeat until it prints ALL DONE)
cd "$(dirname "$0")"
for m in mb v15; do
  for job in "p2m_model.py $m states" "p2m_model.py $m tunnel TA" "p2m_model.py $m tunnel TB" \
             "p3_model.py $m steps" "p3_model.py $m loo" "p3_model.py $m field" "p3_model.py $m secondary" \
             "p3_model.py $m tunnel TA" "p3_model.py $m tunnel TB"; do
    echo "== $job $(date +%T)"
    python3 $job --shard 0/2 > /dev/null 2>>a4_local_err.log & python3 $job --shard 1/2 > /dev/null 2>>a4_local_err.log & wait
  done
done
echo ALL DONE
