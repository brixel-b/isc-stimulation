# Reproducing the frozen v13 chain (frozen 13 Dec 2026, before route B / v15)

Git tag **v13-final-20261213** marks the complete state: code, input data, every output, manifests. Nothing under it will be changed by
v15 work. v15 gets new files (sitesec_v15.py, new drivers, new out/ folders) and new tags.

## Environment
Python 3.13.18, numpy 2.5.3, scipy 1.18.1, pandas 3.0.5, matplotlib 3.11.2 (same versions on Hetzner, setup.sh in the p2 package).
Single-thread BLAS (OMP_NUM_THREADS=1). Linux x86_64. Results agree across machines to ~1e-9 relative (Phase 2 portability gate: 1e-7).

## Chain, commands and evidence (run from dfnhm/examples unless noted)
| Step | Command | Pre-registration tag | Results tag | Manifest |
|---|---|---|---|---|
| Numerics (grid, time scheme, flux floor) | num1.py, num1b/c/d.py | num1*-prereg-2026-12-12 | num1*-results-2026-12-12 | out/num1*/ |
| Calibration (shift +3.5, H 5, point source) | `python3 run_v13_calib.py --np N` (calls calib_v13.py with BC=tunnel TUN_BUF=1.5) | v13calib-prereg-2026-12-12 | v13calib-results-2026-12-12 | out/concept_campaign/MANIFEST_calib_v13.sha256 |
| FLD3 field link analysis | fld3.py | fld3-prereg-2026-12-12 | fld3-results-2026-12-12 | figures_out/MANIFEST_fld3.sha256 |
| Phase 2 selection + portability reference | `python3 p2_baseline.py --part check` / `--part select` | p2-prereg-2026-12-12 | p2-ready-2026-12-12 | out/p2_baseline_reference.json, out/p2_baseline/select.json |
| Phase 2 fits, RML, twin, summary (Hetzner) | `bash run.sh` in /home/claude/pkg/p2_package (= C:\Users\berna\isc_runs\p2_package) | p2-prereg-2026-12-12 | p2-results-20261213 | out/p2_results_hetzner/ (tarball sha256 368de84b...) |
| Connectivity metrics (P2M) | `python3 p2m_metrics.py baseline`; p2m_rml_bands.py; p2m_selection_ppc.py | p2m-prereg-2026-12-12 | p2m-results-20261213 | out/p2m/, out/p2m_bands/, out/p2m_selection/ |
| Phase 3 reconstruction | `python3 p3_reconstruct.py steps|loo|field`; p3_summary.py | p3-prereg-20261213 | p3-results-20261213 | out/p3_MANIFEST.sha256 |
| Descriptive diagnostics (interval choke) | p3_diag_interval_choke.py, p3_diag_dechoke.py, p3_diag_shiftcond.py, p3_diag_fitcheck.py (SEED) | none (descriptive) | commits d569ff3, b34b25e, d65265f | out/p3_diag_*_MANIFEST.sha256 |
| Generator inputs from the logs (for v15) | field_analysis/gen_v15/gen_v15_inputs.py, fit_dz.py | none (descriptive) | commit acba7d2 | field_analysis/gen_v15/MANIFEST_gen_v15_out.sha256 |

## Verification done at the freeze (13 Dec 2026)
1. Every manifest in the repository checked: all v13-chain files match. The only differences are dfnhm/dfnhm/{backbone,flow,model}.py
   against MANIFEST_v11_v12_code.sha256: changed after v12 by the logged numerics commits 5ead352, 98deaf7, dd8acf2 (defaults reproduce
   the old behaviour). To reproduce v12 or earlier, check out that version's tag (e.g. `git checkout v12-results-2026-12-07`).
2. `python3 reproduce_v13_sample.py SCRATCH` re-ran one sample of each phase into a scratch folder and compared every number with the
   frozen files (tolerance 1e-7 relative): calibration point (+3.5, 5, point, seed 3), Phase 2 portability features and best-fit misfit
   (r27), P2M metrics (r27 best), Phase 3 steps (r27, A, base and HS2). Result: ALL REPRODUCED (reproduce_v13_result.json).
   Phase 2 differs from the Hetzner values by ~2e-9 relative (machine floating point).

## Full reproduction
`git clone` the bundle (isc_v13_final_20261213.bundle) or check out tag v13-final-20261213, install the environment above, then run the
commands in the table in order. Phase 2 took about 12 h on the Hetzner CCX33 (775 process-minutes logged in the fit files); everything else runs on a laptop or this workspace.
Known superseded result: the v13 interval conditioning leaves a ~2 m choke at every interval (see running log 13 Dec); v13 results stay
frozen and are reported as superseded by v15.
