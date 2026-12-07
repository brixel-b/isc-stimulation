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

## v11 and v12 (7 Dec 2026; tags v11-package-2026-12-06, v11-results-2026-12-07, v12-package-2026-12-07, v12-results-2026-12-07)

Run on the user's laptop (Windows, Python 3.13.18, numpy 2.5.3, scipy 1.18.1, pandas 3.0.5, matplotlib 3.11.2; platform tolerance log rev 338).
Self-contained packages (immutable copies): /home/claude/archive/ISC_v11_package_2026-12-06.zip, ISC_v12_package_2026-12-07.zip;
results: ISC_v11_results_2026-12-07.zip, ISC_v12_results_2026-12-07.zip (laptop copies in Documents\Grimsel\ISC_v7).

    # v11 (BC tunnel; stage 1 calibration, lambda grids, held-out; ~4.6 h on 6 processes)
    cd dfnhm/examples && python run_v11.py --check && python run_v11.py --np 6
    # v12 (needs out/concept_campaign/v11_calibration.json and data/xhole_during_stim.csv; ~3.4 h)
    cd dfnhm/examples && python run_v12.py --check && python run_v12.py --np 6
    # analysis (decision rules as pre-registered)
    python analyse_v11.py ; python analyse_v12.py ; python bootstrap_v12.py

Both runners are resumable and never overwrite: every tag contains 'v11'/'v12', finished realisations are skipped, and the v11-U/v12 wrappers
refuse to write into a folder whose CONFIG.json differs. To reproduce into a clean folder, unzip the package elsewhere and run there.
Check integrity at any time: python check_outputs.py (all MANIFEST_*.sha256, including MANIFEST_v11_v12_code.sha256 for the code).
