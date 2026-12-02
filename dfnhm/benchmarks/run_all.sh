#!/bin/bash
# runs every benchmark and the unit tests against the current solver; logs timings
cd "$(dirname "$0")/.."
for s in tests/test_dfnhm.py benchmarks/benchmark.py benchmarks/percolation_benchmark.py benchmarks/corr_length.py benchmarks/critical_scaling.py benchmarks/plot_critical.py; do
  t0=$(date +%s); echo "=== $s"; OMP_NUM_THREADS=1 python3 $s 2>&1 | tail -40; echo "--- $s done in $(( $(date +%s) - t0 )) s"
done; echo ALL DONE
