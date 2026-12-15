# Reproducibility check, 15 Dec 2026 (before the pair-by-pair coupling test)

Commit checked: 6c9b7ac. Environment: Python 3.13.18, numpy 2.5.3, scipy 1.18.1, pandas 3.0.5, matplotlib 3.11.2. Machine: workspace container (2 cores).

## 1. Checksum manifests
All 66 committed *.sha256 manifests were re-verified against the files on disk.
- 64 OK (0 changed, 0 missing), including the Phase 2/3 server results (p2a, p2b, p3_mb, p3_v15, tunnel variants), field analyses and paper figures.
- MANIFEST_v11_v12_code.sha256: 3 library files changed since that snapshot (dfnhm/flow.py, model.py, backbone.py; commits of 12 Dec: shared conductance with L_MIN floor, TR-BDF2 option with BE default reproduced exactly). Expected: v11/v12 results are reproducible from their own tags (v12-package-2026-12-07), not from HEAD.
- dfn3d/gts_viewer_dfn_v15_r27.sha256: the two illustrative viewer HTML files are not in the repository (viewer copy kept outside). Not used by any result.

## 2. Library code since the paper runs
dfnhm/dfnhm (flow.py, model.py, backbone.py) last changed 12 Dec 13:47, before all v13/v15 calibration, Phase 3, A4 and post hoc runs (13-15 Dec). The paper runs therefore used the current library code.

## 3. Reruns from a clean worktree at 6c9b7ac (outputs deleted first, then regenerated)
Byte-identical to the committed files:
- out/best_dfn/{mb,v15}.npz, out/perc_best_v2/{mb,v15}.npz, out/sim_boundary/{mb,v15}.npz, out/sim_calib/{mb,v15}.npz
- out/field_window_check/{refit.csv,summary.json}, out/field_boundary/{pairs.csv,summary.json}
- Phase 3, M-B, field part, shard 0/9 (networks 27 and 41, variants A, B, A+C4, replay A, settings): 9 JSON files byte-identical to out/p3_mb.
Run time: 1.5 min for the post hoc and field reruns; 3.8 min for the Phase 3 shard.

## 4. Not rerun here
Full Phase 2 calibrations (server runs, hours): covered by their manifests and the 13 Dec check that v13 mode reproduces frozen calibration seeds 3-8 exactly.
