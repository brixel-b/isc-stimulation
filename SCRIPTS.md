# Scripts behind the current results and figures (21 Dec 2026)

One line per current result or figure: the one script that makes it, its main inputs and outputs, and its tags. Paths are from the repository root; analysis scripts run from `dfnhm/examples` unless noted. Every other script in the repository is history (see HISTORY.md) and is kept only so that frozen outputs stay reproducible.

Nothing has been moved: outputs, manifests and tags refer to these paths.

## Field analyses

| Result | Script | Main inputs | Outputs | Tags |
|---|---|---|---|---|
| Response classes of all 204 source–monitoring pairs (FLD3) | [`dfnhm/examples/fld3.py`](dfnhm/examples/fld3.py) | raw pre/post cross-hole records, test inventories | `dfnhm/examples/out/fld3/pairs.csv` | fld3-prereg-2026-12-12, fld3-results-2026-12-12 |
| Cross-hole synthesis, 153 pairs (XS) | [`dfnhm/examples/field_analysis/xhole_synthesis/xs.py`](dfnhm/examples/field_analysis/xhole_synthesis/xs.py), plan [`xs_prereg.md`](dfnhm/examples/field_analysis/xhole_synthesis/xs_prereg.md) | `out/fld3/pairs.csv`, raw records | `dfnhm/examples/out/xs/` (result.json, pairs_xs.csv) | xs-prereg-20261216, xs-results-20261216 |
| Transmission ratio (XS-2) | [`dfnhm/examples/field_analysis/xhole_synthesis/xs2.py`](dfnhm/examples/field_analysis/xhole_synthesis/xs2.py), plan [`xs2_prereg.md`](dfnhm/examples/field_analysis/xhole_synthesis/xs2_prereg.md) | as XS | `dfnhm/examples/out/xs2/` | xs2-prereg-20261216, xs2-results-20261216 |
| Theis fits of the 36 paired records (before/after T, S, D, t_c) | producer script not in the repository (table added 2 Dec; to trace); fit code `dfnhm/dfnhm/analysis.py` | raw records | `data/cri_paired_D_v12.csv`, `data/rawcri_v12/` | none |
| Earlier common-window refit (validation flagged as failed) | [`dfnhm/examples/field_analysis/window_check/refit_common_windows.py`](dfnhm/examples/field_analysis/window_check/refit_common_windows.py) | `data/rawcri_v12/` | `dfnhm/examples/out/field_window_check/` | none |
| Mixed-model statistics, 23 pairs (XST) | [`dfnhm/examples/field_analysis/xhole_stats/xst_prep.py`](dfnhm/examples/field_analysis/xhole_stats/xst_prep.py) then [`xst.R`](dfnhm/examples/field_analysis/xhole_stats/xst.R), plan [`xst_prereg.md`](dfnhm/examples/field_analysis/xhole_stats/xst_prereg.md) | `data/cri_paired_D_v12.csv`, `data/cri_paired_D.csv` | `out/xst/` (repository root) | xst-prereg-20261216, xst-results-20261216 |
| Pulse-test refit, equal compliance (adopted) | [`dfnhm/examples/field_analysis/pulse_refit/pr.py`](dfnhm/examples/field_analysis/pulse_refit/pr.py), plan [`pr_prereg.md`](dfnhm/examples/field_analysis/pulse_refit/pr_prereg.md) | pre/post pulse records (uploaded archives) | `dfnhm/examples/out/pr/` (tests.csv, intervals.csv, result.json) | pr-prereg-20261216, pr-results-20261216 |
| Pulse-test refit, compliance per test (sensitivity) | [`dfnhm/examples/field_analysis/pulse_refit/pr2.py`](dfnhm/examples/field_analysis/pulse_refit/pr2.py), plan [`pr2_prereg.md`](dfnhm/examples/field_analysis/pulse_refit/pr2_prereg.md) | as PR | `dfnhm/examples/out/pr2/` | pr2-prereg-20261216, pr2-results-20261216 |
| Permeability change vs distance, pressure, coupling (refit data) | [`dfnhm/examples/field_analysis/dk_connectivity/dk_conn_refit.py`](dfnhm/examples/field_analysis/dk_connectivity/dk_conn_refit.py) (original data: `dk_conn.py`, plan `dk_prereg.md`) | `out/pr/intervals.csv`, injection points | `dfnhm/examples/out/dk_connectivity_refit/` | dkconn-prereg-20261215, dkconn-results-20261215 |
| Pair-by-pair coupling test on the models | [`dfnhm/examples/field_analysis/pairs_test/pairs_sim.py`](dfnhm/examples/field_analysis/pairs_test/pairs_sim.py), [`pairs_analyse.py`](dfnhm/examples/field_analysis/pairs_test/pairs_analyse.py), plan [`pairs_prereg.md`](dfnhm/examples/field_analysis/pairs_test/pairs_prereg.md) | M-B and v15 networks, `out/fld3/pairs.csv` | `dfnhm/examples/out/pairs_test/` | pairs-prereg-20261215, pairs-results-20261215 |
| Boundary-time check | [`dfnhm/examples/field_analysis/boundary_time/boundary_time.py`](dfnhm/examples/field_analysis/boundary_time/boundary_time.py), plan `boundary_prereg.md` | `data/rawcri_v12/` | `dfnhm/examples/out/field_boundary/` | boundary-prereg-20261215, boundary-results-20261215 |

## Final models (M-B main, v15 sensitivity)

| Step | Script | Outputs | Tags |
|---|---|---|---|
| Site-conditioned section model | [`dfnhm/examples/sitesec_v15.py`](dfnhm/examples/sitesec_v15.py) | — | v15-prereg-20261213 |
| Calibration | [`dfnhm/examples/run_mb_calib.py`](dfnhm/examples/run_mb_calib.py), [`dfnhm/examples/run_v15_calib.py`](dfnhm/examples/run_v15_calib.py) (`calib_v15.py`) | `dfnhm/examples/out/mb_results_hetzner/`, `dfnhm/examples/out/p2a_results_hetzner/` | v15-A1-results-20261213, v15-A2-MB-2a-results-20261214 |
| Phase 2b held-out fits | server package; diagnostics [`dfnhm/examples/p2b_mb_diag_heldout.py`](dfnhm/examples/p2b_mb_diag_heldout.py), [`p2b_v15_diag_heldout.py`](dfnhm/examples/p2b_v15_diag_heldout.py) | `dfnhm/examples/out/p2b_mb_hetzner/`, `dfnhm/examples/out/p2b_v15_hetzner/` | p2b-mb-results-20261214, p2b-v15-results-20261215 |
| Connectivity metrics (P2M) | [`dfnhm/examples/p2m_metrics.py`](dfnhm/examples/p2m_metrics.py) | `dfnhm/examples/out/p2m_mb/`, `dfnhm/examples/out/p2m_v15/` (+ `_tun`) | p2m-mb-results-20261215, p2m-v15-results-20261215 |
| Per-stimulation reconstruction (Phase 3) | [`dfnhm/examples/p3_reconstruct.py`](dfnhm/examples/p3_reconstruct.py), [`p3_summary.py`](dfnhm/examples/p3_summary.py) | `dfnhm/examples/out/p3_mb/`, `dfnhm/examples/out/p3_v15/` (+ `_tun`) | p3-mb-results-20261215, p3-v15-results-20261215 |
| Post hoc rescore after the audit (descriptive) | [`dfnhm/examples/post_hoc/rescore_audit.py`](dfnhm/examples/post_hoc/rescore_audit.py) | `dfnhm/examples/post_hoc/` outputs | posthoc-audit-rescore-20261215 |

Amendments and acceptance rules: `dfnhm/examples/v15_prereg.md`, `v15_amendment_A2.md`, `v15_amendment_A3_gate.md`, `v15_amendment_A4.md`, `v15_amendment_H.md`.

## Paper figures (current versions)

All use [`dfnhm/examples/field_analysis/isc_style.py`](dfnhm/examples/field_analysis/isc_style.py) where noted; each output has a `MANIFEST_<figure>_*.sha256` at the root.

| Figure | Script | Output | Main inputs |
|---|---|---|---|
| Fig. 1 campaign overview (style reference) | [`figures_out/fig1_overview/fig_campaign_overview_v24.py`](figures_out/fig1_overview/fig_campaign_overview_v24.py) | `campaign_overview_v24.png/pdf` | interval midpoints, seismic catalogue, `data/cri_paired_D.csv` |
| Fig. 2 set-up and model section | [`figures_out/fig2_setup/fig_setup_v16.py`](figures_out/fig2_setup/fig_setup_v16.py) | `setup_v16.png/pdf` | site geometry, GTS viewer |
| Seismicity, deformation and local permeability change | [`isc_in/src/scripts/fig_spacetime_dk_v13.py`](isc_in/src/scripts/fig_spacetime_dk_v13.py) (copy at `figures_out/paper/fig_spacetime_dk_v13.py`) | `figures_out/paper/fig_spacetime_dk_v13.png` | HS packages, `out/fld3/pairs.csv`, `out/pr/intervals.csv` |
| k vs k0, three panels | [`dfnhm/examples/field_analysis/pulse_refit/fig_kz_three_panel_pr_v1.py`](dfnhm/examples/field_analysis/pulse_refit/fig_kz_three_panel_pr_v1.py) | `figures_out/paper/fig_kz_three_panel_pr_v1.png` | `out/pr/intervals.csv`, `isc_in/src/data/pre_post_interval_k.csv` |
| Permeability change vs drivers | [`dfnhm/examples/field_analysis/dk_connectivity/fig_dk_drivers_v7.py`](dfnhm/examples/field_analysis/dk_connectivity/fig_dk_drivers_v7.py) | `figures_out/paper/fig_dk_drivers_v7` | `out/dk_connectivity_refit/`, `out/pr/` |
| Cross-hole synthesis summary | [`dfnhm/examples/field_analysis/xhole_synthesis/fig_xs_summary_v1.py`](dfnhm/examples/field_analysis/xhole_synthesis/fig_xs_summary_v1.py) | `figures_out/paper/fig_xs_summary_v1` | `out/xs/`, `out/xs2/` |
| Cross-hole before/after parameters (isc_style) | [`dfnhm/examples/field_analysis/xhole_synthesis/fig_xhole_slope_ecdf_v1.py`](dfnhm/examples/field_analysis/xhole_synthesis/fig_xhole_slope_ecdf_v1.py) | `figures_out/paper/fig_xhole_slope_ecdf_v1.png` | `data/cri_paired_D_v12.csv`, `out/xst/result.json` |
| All 36 paired records with Theis fits, SI (isc_style) | [`dfnhm/examples/field_analysis/xhole_synthesis/fig_xhole_fits36_v1.py`](dfnhm/examples/field_analysis/xhole_synthesis/fig_xhole_fits36_v1.py) | `figures_out/paper/fig_xhole_fits36_v1.png` | `data/rawcri_v12/` |
| Pair-by-pair coupling test | [`dfnhm/examples/field_analysis/pairs_test/fig_pairs_test_v2.py`](dfnhm/examples/field_analysis/pairs_test/fig_pairs_test_v2.py) | `figures_out/paper/fig_pairs_test_v2` | `out/pairs_test/` |
| Cross-hole responses during stimulation | [`figures_out/paper/fig_xhole_during_stim_v3.py`](figures_out/paper/fig_xhole_during_stim_v3.py) | same folder | HS packages, `data/xhole_during_stim.csv` |
| Figs. 3–7 drafts (15 Dec, before the pulse refit and the window problem) | [`figures_out/paper/fig3_repeat_tests_v2.py`](figures_out/paper/fig3_repeat_tests_v2.py), `fig4_connections_v2.py`, `fig5_per_stimulation_v3.py`, `fig6_models_v2.py`, `fig7_concept_v2.py` | same folder | to be rebuilt on isc_style with the revised numbers |

## Known gaps

- The script that produced `data/cri_paired_D_v12.csv` and `data/rawcri_v12/` (the Theis fits used for T, S, D, t_c) is not in the repository. It will be replaced by the planned refit with derivative-based common windows.
- Pulse-test and stimulation archives (pre/post pulse records, HS1–HS8 packages) are inputs kept outside git; the scripts name the archive they read.
