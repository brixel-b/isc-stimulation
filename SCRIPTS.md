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
| Theis refit with derivative-based common windows (XR) | [`dfnhm/examples/field_analysis/xhole_refit/xr.py`](dfnhm/examples/field_analysis/xhole_refit/xr.py), stats [`xr_stats.R`](dfnhm/examples/field_analysis/xhole_refit/xr_stats.R), plan [`xr_prereg.md`](dfnhm/examples/field_analysis/xhole_refit/xr_prereg.md), gate report [`xr_gate_report.md`](dfnhm/examples/field_analysis/xhole_refit/xr_gate_report.md) | raw pre/post records in `isc_in/src/data/` | `out/xr/` | xr-prereg-20261221, xr-amend1-20261221, xr-results-20261221 |
| Before/after changes in T, S, D by curve shifting (CS, adopted) | [`dfnhm/examples/field_analysis/xhole_shift/cs.py`](dfnhm/examples/field_analysis/xhole_shift/cs.py), stats [`cs_stats.R`](dfnhm/examples/field_analysis/xhole_shift/cs_stats.R), cross-checks [`cs_crosscheck.py`](dfnhm/examples/field_analysis/xhole_shift/cs_crosscheck.py), plan [`cs_prereg.md`](dfnhm/examples/field_analysis/xhole_shift/cs_prereg.md), check report [`cs_check_report.md`](dfnhm/examples/field_analysis/xhole_shift/cs_check_report.md) | raw pre/post records | `out/cs/` | cs-prereg-20261221, cs-amend1-20261221, cs-amend2-20261221, cs-results-20261221 |
| Absolute T, S, D before and after (descriptive) | [`dfnhm/examples/field_analysis/xhole_shift/cs_absolute.py`](dfnhm/examples/field_analysis/xhole_shift/cs_absolute.py) | `out/xr/pairs_S4.csv`, `out/cs/pairs_main.csv` | `out/cs_abs/` | none (descriptive) |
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
| Curve-shift changes per pair with mixed-model estimate | [`dfnhm/examples/field_analysis/xhole_shift/fig_cs_changes_v1.py`](dfnhm/examples/field_analysis/xhole_shift/fig_cs_changes_v1.py) | `figures_out/paper/fig_cs_changes_v1.png` | `out/cs/` |
| Curve-shift overlays, all 36 pairs (SI) | [`dfnhm/examples/field_analysis/xhole_shift/fig_cs_overlay36_v1.py`](dfnhm/examples/field_analysis/xhole_shift/fig_cs_overlay36_v1.py) | `figures_out/paper/fig_cs_overlay36_v1.png` | raw records, `out/cs/` |
| Absolute T, S, D before and after (SI, confirmed by Bernard 21 Dec) | `cs_absolute.py` (above) | `figures_out/paper/fig_cs_absolute_v1.png` | `out/cs_abs/` |
| Model-free t50 vs Theis t_c (SI) | [`dfnhm/examples/field_analysis/xhole_refit/fig_t50_vs_tc_v1.py`](dfnhm/examples/field_analysis/xhole_refit/fig_t50_vs_tc_v1.py) | `figures_out/paper/fig_t50_vs_tc_v1.png` | `out/xs/`, `out/xr/`, v12 tables |
| XR refit check figure (SI, superseded by CS) | [`dfnhm/examples/field_analysis/xhole_refit/fig_xr_fits36_v1.py`](dfnhm/examples/field_analysis/xhole_refit/fig_xr_fits36_v1.py) | `figures_out/paper/fig_xr_fits36_v1.png` | raw records, `out/xr/` |
| Cross-hole before/after parameters (isc_style) | [`dfnhm/examples/field_analysis/xhole_synthesis/fig_xhole_slope_ecdf_v1.py`](dfnhm/examples/field_analysis/xhole_synthesis/fig_xhole_slope_ecdf_v1.py) | `figures_out/paper/fig_xhole_slope_ecdf_v1.png` | `data/cri_paired_D_v12.csv`, `out/xst/result.json` |
| All 36 paired records with Theis fits, SI (isc_style) | [`dfnhm/examples/field_analysis/xhole_synthesis/fig_xhole_fits36_v1.py`](dfnhm/examples/field_analysis/xhole_synthesis/fig_xhole_fits36_v1.py) | `figures_out/paper/fig_xhole_fits36_v1.png` | `data/rawcri_v12/` |
| Pair-by-pair coupling test | [`dfnhm/examples/field_analysis/pairs_test/fig_pairs_test_v2.py`](dfnhm/examples/field_analysis/pairs_test/fig_pairs_test_v2.py) | `figures_out/paper/fig_pairs_test_v2` | `out/pairs_test/` |
| Cross-hole responses during stimulation | [`figures_out/paper/fig_xhole_during_stim_v3.py`](figures_out/paper/fig_xhole_during_stim_v3.py) | same folder | HS packages, `data/xhole_during_stim.csv` |
| Figs. 3–7 drafts (15 Dec, before the pulse refit and the window problem) | [`figures_out/paper/fig3_repeat_tests_v2.py`](figures_out/paper/fig3_repeat_tests_v2.py), `fig4_connections_v2.py`, `fig5_per_stimulation_v3.py`, `fig6_models_v2.py`, `fig7_concept_v2.py` | same folder | to be rebuilt on isc_style with the revised numbers |

## Known gaps

- The script that produced `data/cri_paired_D_v12.csv` and `data/rawcri_v12/` is not in the repository and its values cannot be reproduced (xr_gate_report.md). The v12 changes are superseded by CS; do not quote them.
- Pulse-test and stimulation archives (pre/post pulse records, HS1–HS8 packages) are inputs kept outside git; the scripts name the archive they read.

## Model checks, 31 Dec 2026 – 1 Jan 2027 (details and commits: REPRODUCE_20270101.md)

| What | Script | Output |
|---|---|---|
| Transient verification against the stimulation records | `dfnhm/examples/field_analysis/windows/verify_transient_v1.py` | `out/verify_transient_v1/` |
| Weakest-link locations (descriptive) | `dfnhm/examples/field_analysis/windows/bottleneck_locations_v1.py` | `out/bottleneck_locations_v1/` |
| Step D on v16u9 and v16u8 control | `dfnhm/examples/field_analysis/windows/baseline_v2.py` | `out/stepd_v16u9_v1/` |
| Step D on G1 (descriptive) | `dfnhm/examples/field_analysis/windows/baseline_v3.py` | `out/stepd_g1_v1/` |
| pre′ state for any shift, and its check | `preprime.py`, `check_preprime_v1.py` | `out/preprime_check_v1.json` |
| Recalibration on pre′ (stage 1 / stage 2) | `p2n_run_v3.py` / `p2n_run_v2.py` | `out/p2n_pp_v16u9_s1/` / `out/p2n_pp_v16u9/` |

| fig_model_lineage_v1.py | 2 Jan 2027 | Documentation figure: lineage of models, states and calibrations (figures_out/docs/model_lineage_v1.png). |
| fig_model_support_c0c1_v2.py | figures_out/paper/fig_model_support_c0c1_v2.png | model vs field changes (dT, dD, onset dDapp, dS) for local/bridges/both at C0 and C1, 9 networks, field-like filled (robust_cal_v1, fieldlike_v2); v1 same content, layout superseded |
| fig_bneck_checks_v1.py | figures_out/paper/fig_bneck_checks_v1.png | bottleneck (maximin) checks 1-3 at C0: flow share, conductance response vs controls, path share of step change (bneck_checks_v1_s123) |
| seis_seq_v2.py / check_seis_seq_v2.py | seismicity per step, inputs as arguments; C0 reproduces seis_seq_v16u9_v1 | out/seis_seq_v2_c0, out/seis_seq_v2_c1 (9 networks) |
| verify_seq_v3.py (amend1, after v2 stopped at C1) | step verification; isolated sources skipped and listed; C0 identical to v2 | out/verify_seq_v3_c0, out/verify_seq_v3_c1 |
| fig_seq_seis_v4.py (v2, v3 kept: legend touched a bar) | step reconstruction with seismicity, v16u10 C1, network 27 | figures_out/paper/fig_seq_seis_s27_v4_c1.png |
| verify_transient_v2.py / check_verify_transient_v2.py (amend1) | transient verification; C0 reproduces v1 | out/verify_transient_v2_c0, out/verify_transient_v2_c1 (9 networks) |
| seq_steps_summary_v2.py / check_seq_steps_summary_v2.py | step medians (a-c of the step figure); C0 reproduces seq_v16u9_dates_v1.json | out/seq_steps_summary_v2_c0.json, out/seq_steps_summary_v2_c1.json (9 networks) |
| fig_seq_verify_v12.py (v11 kept: panel d cut) | step verification figure at C1, 9 networks | figures_out/paper/fig_seq_verify_v12_c1.png |
| fig_key_results_c1_v2.py (v1 kept: label crowding, clipped zeros) | summary of stage-1b results at C1 (model vs field, bottleneck checks 3-4, transient verification, opening vs moment) | figures_out/paper/fig_key_results_c1_v2.png |
| fig_pathchange_c1_v2.py (v1 kept: labels hid markers) | widest paths activated/abandoned and bottleneck positions per stimulation, network 27 at C1 | figures_out/paper/fig_pathchange_s27_c1_v2.png |
| fig_xh_paths_c1_v1.py | widest paths of a cross-hole test source pre vs post, bottlenecks, added responses (INJ2-4, network 27, C1) | figures_out/paper/fig_xh_paths_inj2p4_s27_c1_v1.png |
| xh_prepost_c1_v1.py | model pre'/after-HS1 cross-hole curves (INJ1-1, INJ2-4), 9 networks, C1, QC gated | out/xh_prepost_c1_v1 |
| fig_xh_prepost_c1_v2.py (v1 kept: fifth column cut, y range) | field vs model pre/post cross-hole curves per responding interval; needs FLD3_RAW (preCri/postCri extracted) | figures_out/paper/fig_xh_prepost_<source>_c1_v2.png |
| fig_xh_prepost_c1_v3.py (v2 kept) | as v2, curves coloured only inside the registered fit windows, grey elsewhere | figures_out/paper/fig_xh_prepost_<source>_c1_v3.png |
