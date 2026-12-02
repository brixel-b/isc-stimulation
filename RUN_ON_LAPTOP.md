# ISC DFN model — protocol v7 runs on a local machine (steps 3–4)

Prepared 2 Dec 2026. The analysis, decision log and history stay in the claude.ai conversation and its Docs log; this folder only computes.

## What is frozen (do not change)
- Code: git branch `v7` (tag `v6-final` = state before v7). Do not edit any file under `dfnhm/` or `data/`.
- Protocol v7: simulated curves fitted with protocol v1.3 (`FIT_PROTO=v13`), link table `data/cri_paired_D_v12.csv`,
  top-ranked calibration setting (line source, ALPHA 1e5, BG 1e4, H 5 m), network variants with `calib_net_v7_choice.json`.
- No parameter, seed, rule or threshold changes. If anything fails, stop and report; do not "fix".

## Requirements
Python 3.10+ with numpy, scipy, pandas, matplotlib (e.g. `conda create -n isc python=3.11 numpy scipy pandas matplotlib`). Nothing else.

## Steps (from `dfnhm/examples/`)
1. Check (≈ 3 min): `python check_portable.py` → must end with `PASS`. If `FAIL`, stop and send the output.
2. Run (≈ 3–4 h on 8 cores): `python run_v7_sens.py --np 8`
   - Resumable: if interrupted, run the same command again; finished networks are skipped.
   - Progress: `run_v7_sens.log` (one line per finished network, 496 in total); ends with `ALL DONE`.
   - Keep the laptop plugged in, power mode "Best performance", sleep disabled.
3. Return results: zip `dfnhm/examples/out/concept_campaign/` folders named `site_v7_*_parts` plus `run_v7_sens.log`,
   and upload the zip to the claude.ai conversation (or OneDrive).

## For Claude Code (if used)
Your role is mechanical: set up the Python environment, run step 1, and only if it prints PASS run step 2, then step 3.
Do not modify code, data, parameters or protocol; report any error verbatim.
