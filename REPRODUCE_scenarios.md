# Reproducing the scenario runs of 6 December 2026 (v9P, v10, v9-U)

All commands from `dfnhm/examples`, Python ≥ 3.10 with numpy, scipy, pandas, matplotlib. Runs are deterministic: re-running
realisation 27 of v9P and v10 reproduced the archived pair Δlog D/Δlog S_app and fitted openings exactly (6 Dec, 17:40).
Wrappers never modify `sitesec.py`; each writes only to its own `out/concept_campaign/site<TAG>_parts/` and skips realisations already present.
Protected outputs: `python check_outputs.py` (repository root) checks every `MANIFEST_*.sha256`.

| Scenario | Code tag / branch | Command | Log |
|---|---|---|---|
| v9 (main) | `v9-postproc-2026-12-06` | `python run_v9_best.py simulate --tag _v9_rerun` (or `verify`) | rev 197–210 |
| v9P calibration | v10 branch | `for d in 10 25 50; do DPATH_UM=$d CTRL=0 TAG=_v9Pcal$d python3 sitesec_path.py 3 12; done` | rev 305–306 |
| v9P held-out | v10 branch | `DPATH_UM=50 CTRL=0 TAG=_v9P50 python3 sitesec_path.py 27 24`; control `CTRL=1 TAG=_v9P50ctrl` | rev 307 |
| v10 held-out | v10 branch | `CTRL=0 TAG=_v10 python3 sitesec_v10.py 27 24`; control `CTRL=1 TAG=_v10ctrl` | rev 311–312 |
| v9-U | v10 branch | see `run_v9U.sh` | rev 318 onward |

Analyses: `analyse_v9p.py test _v9P50 _v9P50ctrl`, `analyse_v10.py`, `compare_versions.py`, `cpa_compare_v9_v10.py` (after `perc_v10.py`,
`bottleneck_location_v10.py`, `cpa_decomp_v10.py`, `bottleneck_vs_D_v10.py`), figures `fig_campaign_path_v9_v10.py`, `fig_bottleneck_v10.py`,
`fig_bottleneck_flow_v10.py`, `fig_v9_vs_v10.py`, `fig_versions.py`. NP=<cores> sets the number of parallel processes (default 2).
