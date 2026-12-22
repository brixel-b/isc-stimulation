# Grimsel ISC: stimulation-induced permeability and connectivity changes in fault zones

Code, field data, model runs and figures for the paper on the six hydraulic stimulations of the In-situ Stimulation and Circulation (ISC) experiment at the Grimsel Test Site (8–15 Feb 2017), led by Bernard Brixel. Private: contains unpublished field data.

**Status, 21 Dec 2026.** Modelling stopped on 15 Dec. The paper is field-led (target Nature Communications, GRL as fallback); the 2D DFN models are supporting evidence. The full status, with numbers, is in the five project docs (running log, evidence synthesis, technical synthesis, modelling log, write-up plan), section "Status on 21 Dec 2026".

Headline: stimulation did not reroute the main backbone; it connected poorly connected fractures to it, largely without seismicity.

## Where things stand

| Result | Status | Code | Output |
|---|---|---|---|
| Cross-hole synthesis, 153 pairs, 9 same-rate sources (pre-registered) | Ready | `dfnhm/examples/field_analysis/xhole_synthesis/xs.py` | `dfnhm/examples/out/xs/` |
| Transmission ratio (XS-2) | Ready | `.../xhole_synthesis/xs2.py` | `out/xs2/` |
| Before/after cross-hole parameters, mixed model with source offsets (23 pairs) | D and t_c ready; T and S provisional (fit windows to be redone) | `dfnhm/examples/field_analysis/xhole_stats/xst.R` | `out/xst/` |
| Single-hole pulse-test refit, equal compliance (adopted) | Ready, about ±0.5 log | `dfnhm/examples/field_analysis/pulse_refit/pr.py` | `out/pr/` |
| Pulse-test refit, compliance per test (sensitivity) | Sensitivity only | `.../pulse_refit/pr2.py` | `out/pr2/` |
| Final site-conditioned DFN models: M-B (main) and v15 (sensitivity) | Supporting evidence; input audit pending | `dfnhm/examples/` (Phase 2b, P2M, Phase 3) | `out/p2b_mb_hetzner`, `out/p2b_v15_hetzner`, `out/p2m_mb`, `out/p2m_v15`, `out/p3_mb`, `out/p3_v15` |
| Last model run: pair-by-pair cross-hole pressure response test (15 Dec, pre-registered) | P1 supported in both models; P2 not robust | `.../field_analysis/pairs_test/` | `out/pairs_test/` |
| Frozen v13 chain (13 Dec) | Superseded by M-B / v15, kept for traceability | see `REPRODUCE_v13.md` | tag `v13-final-20261213` |

Still to do: cross-hole refit with derivative-based common windows; model input audit and rescoring against the revised field values; backbone checks (uniform conductance, key-bridge flow share); results register.

## Figures

| Figure | File |
|---|---|
| Fig. 1, campaign overview (style reference for all figures) | `figures_out/fig1_overview/campaign_overview_v24.png` |
| Fig. 2, set-up and model section | `figures_out/fig2_setup/setup_v16.png` |
| Seismicity, deformation and local permeability change per stimulation | `figures_out/paper/fig_spacetime_dk_v13.png` |
| k vs k0, three panels (equal-compliance refit) | `figures_out/paper/fig_kz_three_panel_pr_v1.png` |
| Cross-hole before/after parameters | `figures_out/paper/fig_xhole_slope_ecdf_v1.png` |
| All 36 paired cross-hole records with Theis fits (SI) | `figures_out/paper/fig_xhole_fits36_v1.png` |
| Absolute T, S, D before and after, 14 pairs (**SI, confirmed**) | `figures_out/paper/fig_cs_absolute_v1.png` |
| Curve-shift changes per pair | `figures_out/paper/fig_cs_changes_v1.png` |

Each figure has its script next to it (or under `dfnhm/examples/field_analysis/`) and a `MANIFEST_*.sha256` at the repository root. Paper figures use `dfnhm/examples/field_analysis/isc_style.py`, which refuses to save a figure with overlapping or clipped text.

## Layout

| Folder | Contents |
|---|---|
| `dfnhm/dfnhm/` | 2D DFN flow solver (finite-volume pipe network, backward-Euler transient, Barton–Bandis apertures) |
| `dfnhm/examples/` | Site-conditioned 2D section model, calibration, Phase 2/3 drivers, analyses; `field_analysis/` holds the field-data analyses |
| `dfnhm/examples/out/` | Run outputs, each with its manifest |
| `data/` | Field inputs: interval coordinates, cross-hole pairs (`cri_paired_D_v12.csv`), raw cross-hole curves, seismic catalogue, tunnel inflow |
| `isc_in/src/` | Field data and scripts from the original ISC folders: pre/post cross-hole raw data, field log, space–time figure scripts, input tables |
| `figures_out/` | Figures, by figure or under `paper/` |

## Rules used throughout

- Every analysis: plan committed and tagged `*-prereg-DATE` before running, results tagged `*-results-DATE` after. Post hoc work is labelled descriptive.
- Outputs are never overwritten: new file names, read-only files and a SHA-256 manifest per result.
- Geometry is fixed in the models and stimulation only widens existing apertures; apertures are stress-dependent at the start and frozen during the synthetic tests (no hydromechanical coupling). Rerouting conclusions are conditional on that.

## Reproducing

Python 3.13, numpy 2.5, scipy 1.18, pandas 3.0, matplotlib 3.11; R 4 with lme4 and lmerTest for `xst.R`. Single-thread BLAS (`OMP_NUM_THREADS=1`).

- Check a result: `sha256sum -c MANIFEST_<name>.sha256` from the repository root.
- v13 chain: `REPRODUCE_v13.md`. Reproducibility check of 15 Dec (byte-identical reruns): `REPRODUCIBILITY_CHECK_20261215.md`.
- Running a version on a laptop: `RUN_ON_LAPTOP.md`.

## Tags

165 tags mark every pre-registration, result and frozen version. They are not yet on GitHub (pushing tags was blocked from the working session); they will be added from a local clone.

## Indexes

- `SCRIPTS.md`: the one script behind each current result and figure, with inputs, outputs and tags.
- `RESULTS.md`: results register, each claim with its number, source and status.
- `HISTORY.md`: earlier versions and loose folders, kept for reproducibility.

## Older READMEs

`README_v4.md` (v4, 1 Dec), `README_v6.md` (v6, 2 Dec), `README_v9_best.md` (v9, 3 Dec) describe earlier model versions and are kept as history.
