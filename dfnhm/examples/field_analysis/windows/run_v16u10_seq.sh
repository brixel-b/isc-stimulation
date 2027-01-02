#!/usr/bin/env bash
# run_v16u10_seq.sh (2 Jan 2027; REPRODUCE_v16u10.md step 3): stage 1a of v16u10_prereg.md, in the worktree ~/isc_v16u10.
# Log ~/seq_v16u10.log (refused if it exists); last line "EXIT <python exit code>".
set -u
LOG=$HOME/seq_v16u10.log
[ -e "$LOG" ] && { echo "$LOG exists: not overwritten"; exit 1; }
source "$HOME/venv_p2n/bin/activate"
cd "$HOME/isc_v16u10/dfnhm/examples/field_analysis/windows" || exit 1
export K9_BUDGET=5 LINK_FILE=$HOME/isc_v16u10/dfnhm/examples/out/link_inj2p4_v1.json OMP_NUM_THREADS=1
echo "commit $(git log -1 --format=%h) start $(date -Is) nproc $(nproc)" > "$LOG"
python3 -I -B scen_v30_seq.py v16u8 --cal-file ../../out/p2n_pp_v16u9_s2/2a_choice.json \
  --ref-states "$HOME/isc_pp/dfnhm/examples/out/robust_cal_v1/s+3.5_H20_L1" --np "$(nproc)" 2>&1 \
  | grep --line-buffered -v -e RuntimeWarning -e 'rp = float' >> "$LOG"
echo "EXIT ${PIPESTATUS[0]} end $(date -Is)" >> "$LOG"
