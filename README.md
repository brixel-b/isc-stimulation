# ISC site-anchored DFN and field-law analysis — final versions (v4, 2026-12-01)

These are the exact codes and inputs behind the v4 runs (352 networks, pre-registered protocol) and the field-data analyses.
Older versions (point-source intervals, the pre-fix solver `flow_v1.py`, the v1–v3 scripts) are deliberately left out.

## Setup
```
python setup_paths.py        # once: rewrites the original /home/claude/... paths to this folder
pip install numpy scipy pandas matplotlib
```
Python 3.12+ is needed (some figure scripts use nested quotes in f-strings).

## Layout
| Folder | Contents |
|---|---|
| `dfnhm/dfnhm/` | DFN solver package: geometry, flow (finite-volume pipe network, 1 cm minimum segment length), model (backward-Euler transient, direct LU), mechanics (Barton–Bandis), backbone |
| `dfnhm/examples/sitesec.py` | Site-anchored 2D section model: intervals as line sources, 5 cm sub-cells for mesh-independent rules, sequential stimulation, field test protocol, built-in QC |
| `dfnhm/examples/run_v4.sh` | Settings of all nine v4 ensembles; one resumable chunk per call |
| `dfnhm/examples/analyse_v4.py`, `site_ensemble_check.py` | Protocol analysis (one row per ensemble) and pre-analysis checks |
| `dfnhm/examples/*_v4.py` | Figure 4, null test, D/D₀ slope, path figures (`SITE_TAG` selects the ensemble) |
| `dfnhm/examples/conv_v4.py`, `numerics_check.py`, `bc_fault_test.py`, `site_calib_v4.py` | Verification: dt/dx convergence, mass balance, boundary variants, calibration |
| `dfnhm/examples/bb_stats.py`, `plot_bb_*.py`, `checks_bc_dq.py` | Backbone statistics and flow-channeling indicator (d_Q) |
| `dfnhm/field/` | Projected geometry (intervals, S1/S3 traces, events) and tunnel section |
| `dfnhm/mechanism/` | Interval law: single-fracture opening + Barton–Bandis fit (`final_fit.py`) |
| `field_analysis/netlaw/` | Link diffusivity law, collapse figure |
| `field_analysis/scale/` | Clauser-style scale-effect test |
| `figure_scripts/` | Methods flow chart, conceptual multiscale figure |
| `data/` | Inputs: cross-hole link table, interval apertures/T, interval midpoints and coordinates, seismic catalogue |
| `results/v4_results_table.csv` | v4 results for all nine ensembles |

## Reproducing the v4 runs
```
cd dfnhm/examples
./run_v4.sh _v4 events        # repeat until "complete"; then events_rot; then the other TAGs
python site_ensemble_check.py out/concept_campaign/site_v4_parts
python analyse_v4.py           # all ensembles -> out/concept_campaign/v4_results_table.csv
SITE_TAG=_v4 python site_analyse_v4.py && SITE_TAG=_v4 python fig4_dfn_v4.py   # etc.
```
Ensembles (TAG): `_v4` main (48 + 48), `_v4_ev05`, `_v4_ev2`, `_v4_d61`, `_v4_d110`, `_v4_fc0`, `_v4_fc50`, `_v4_noflow`, `_v4_taper25` (16 + 16 each).

## Main settings (run_v4.sh)
- Constant ambient pressure on the 80 m domain edge; no tunnels.
- 0.5 m mesh; 5 cm sub-cells.
- Fault-zone T factor 10⁵, background-fracture T factor 10⁴; pulse-test T imposed within 0.5 m of each interval.
- Matrix storage Ss 10⁻⁷ m⁻¹; field rates per 20 m height; field fit windows.
- Opening δ = 80 µm on fractures within 1 m of catalogue events; 35% closure in the seismic cloud.
- Null rule (`events_rot`): each event cloud rotated by a random angle about its injection interval.

## Known limitations
- 2D section, effective (calibrated) T factors.
- Stimulation-zone rules centred on monitoring-interval midpoints, not the exact HS injection intervals.
- Boundary-dependent magnitude and D/D₀ slope (see the no-flow and taper ensembles). The event-specificity result (Δρ, swap test) also disappears with either boundary variant, and reverses when source overpressures are matched to the field (AUDIT_CHANGES.md).
- Viscosity: the code uses μ = 10⁻³ Pa·s throughout (≈1.2×10⁻³ at 13 °C in situ); field comparisons use ratios, so it cancels.
- Model source overpressures differ from the field (INJ2.P4 ≈40× too high); see `MATCH_SRC_DP` in AUDIT_CHANGES.md.
