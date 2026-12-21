# History: earlier versions and folders (21 Dec 2026)

Everything listed here is superseded by SCRIPTS.md and kept only so that frozen outputs stay reproducible. Check out the tag to return to that exact state. The reasons for each change are in the running log (Claude Docs, "ISC stimulation paper: running recommendations log") and the modelling log.

| Period | Version or analysis | Tag(s) | Notes |
|---|---|---|---|
| 1 Dec | v4 site-conditioned ensembles (352 networks) | — | README_v4.md; `dfnhm/examples/run_v4.sh`, `*_v4.py` |
| 2 Dec | v5–v6, audited | v6-final | README_v6.md, AUDIT_CHANGES.md, AUDIT_RESPONSE_v6.md |
| 2 Dec | v7 protocol runs | v7-final | RUN_ON_LAPTOP.md |
| 3 Dec | v8, v9 best model | v8-final, v9-best, v9-best-postproc | README_v9_best.md; `postproc_2026-12-06/` |
| 6–7 Dec | v10–v12 packages | v11-package/results, v12-package/protected/results | MANIFEST_v10/v11/v12 |
| 7–8 Dec | Time-lapse inversion (field and twin) | inv1-field-*, inv1-twin-* | branch inv1; `dfnhm/examples/inv1_scratch/` |
| 8–9 Dec | Percolation, transient and field-law tests | perc1–perc8, tt1, tq1, fl12, fs123, fs4–fs9, adj1, null-dlogD-D0 | `field_analysis/netlaw/`, `dfnhm/examples/out/perc*`, `fs*` |
| 11 Dec | Channelling and boundary tests | ch1, ch1b, ch1c, ch1e, b1–b6, lin1, sens1 | `dfnhm/examples/out/ch1*`, `b*` |
| 12 Dec | Numerics checks, v13 calibration, FLD3, RML | num1–num1d, bc1, tw1, s2b–s2d, rml1, v13calib, fld3 | |
| 12–13 Dec | v13 chain frozen | v13-final-20261213, p2-*, p2m-*, p3-* | REPRODUCE_v13.md, MANIFEST_v13_final_all.sha256 |
| 13–15 Dec | v15 and M-B (final models) | v15-*, p2b-*, p2m-mb/v15, p3-mb/v15, pairs-* | current; see SCRIPTS.md |
| 15 Dec | Reproducibility check | — | REPRODUCIBILITY_CHECK_20261215.md |

## Loose folders and scripts at the root

| Path | What it is |
|---|---|
| `p1.py`–`p7.py`, `fig_concept_v3*.py`, `fig_stages_v2*.py` | early-December one-off figure and analysis scripts |
| `figure_scripts/`, `figures_scripts/`, `figures_out/` (outside `paper/`, `fig1_overview/`, `fig2_setup/`) | earlier figure scripts and outputs |
| `postproc_2026-12-06/` | v9 post-processing |
| `v3d/`, `dfnhm/examples/flow3d/`, `dfnhm/examples/out/dfn3d` | 3D illustrations; not used by any result |
| `results/` | v4 results table |
| `field_analysis/netlaw/` | earlier network-law field analyses (8–9 Dec) |
| `isc_in/src/scripts/` | scripts from the original ISC folders; only `fig_spacetime_dk_v13.py` is current |
| `dfnhm/examples/sitesec_v5.py` … `sitesec_v14.py`, `calib_*`, `run_v*` | model versions before v15 |
