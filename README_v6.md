# ISC site-anchored DFN and field-law analysis (v6, audited 2026-12-02)

These are the codes, inputs and per-network outputs behind the v6 runs (pre-registered protocol) and the field-data analyses.
For the history, see `CHANGES_v5_v6.md` (v5 → v6) and `AUDIT_CHANGES.md` (v4 audit). `AUDIT_RESPONSE_v6.md` answers the 2026-12-01 audit of v6.

## Setup
```
pip install numpy scipy pandas matplotlib     # Python 3.12+
```
No path setup is needed: every script finds the project root from its own location, and the run drivers `cd` to their own folder.

## Layout
| Folder | Contents |
|---|---|
| `dfnhm/dfnhm/` | DFN solver package: geometry, flow (finite-volume pipe network), model (backward-Euler transient, cached LU + refinement; `simulate()` returns per-step convergence flags), mechanics (Barton–Bandis) |
| `dfnhm/examples/sitesec.py` | Site-anchored 2D section: line-source intervals, exact pulse-test conditioning, sequential stimulation, field test protocol, built-in QC (mass balance, relative residual, backward error, conditioning) |
| `dfnhm/examples/run_v6.sh`, `run_v6s.sh`, `run_t4.sh`, `run_t5.sh` | Drivers for all v6 ensembles (main, checks, sensitivities) |
| `dfnhm/examples/site_ensemble_check.py` | Pre-analysis checks: completeness (`--seeds`), real ≠ rotated, QC tolerances, conditioning, convergence |
| `dfnhm/examples/analyse_v4.py` | Protocol analysis, one row per ensemble (status from the checker) |
| `dfnhm/examples/patch_tests.py`, `perc_concept.py`, `fig_perc_data.py` | Percolation and fault-patch tests |
| `dfnhm/examples/grid_check.py` | Time-grid sensitivity (audit P3) |
| `field_analysis/` | Link diffusivity law, collapse figure, scale test, seismicity tests, slip budget |
| `figure_scripts/` | Methods flow chart, concept figure, other figure scripts |
| `data/` | Inputs: cross-hole link table, interval apertures/T, interval coordinates, seismic catalogue |
| `results/` | `v6_results_table_full.csv` (all 15 v6 ensembles), calibration and patch tables, `parts/` (per-network outputs) |

## Reproducing
```
cd dfnhm/examples
./run_v6.sh && ./run_v6s.sh            # resumable; about 5 min per network on one core
python site_ensemble_check.py out/concept_campaign/site_v6_parts --seeds 3-50
TABLE=out/concept_campaign/v6_results_table_full.csv python analyse_v4.py _v6 _v6_noflow _v6_match _v6_A _v6_B _v6_L120 _v6_sparse _v6_short _v6_long _v6_dense _v6_d61 _v6_d110 _v6_ev2 _v6_above _v6_semicorr
```
To recompute the table from the shipped outputs without rerunning, copy `results/parts/*` to `dfnhm/examples/out/concept_campaign/`.

## Main settings
- 80 m section, 10 m slab (RATE_FAC = 2), constant ambient pressure on the edge, no tunnels.
- Fault-zone T factor 10⁵, background 10³, calibrated on pre-stimulation data only.
- Matrix storage Ss 10⁻⁷ m⁻¹; field rates and durations; field fit windows.
- Opening δ = 80 µm on fault cores at the interval and on fractures within 1 m of each stimulation's events; 35% closures elsewhere in the cloud.
- Null rule (`events_rot`): each event cloud rotated about its interval.

## Known limitations
- 2D section with effective (calibrated) T factors.
- The magnitude contrast (real > rotated clouds) holds in every check except the no-flow edge, where it is marginal (13 of 16, p = 0.06). The link-pattern contrast (Δρ, swap test) does not: it passes only in the main and short-fracture ensembles. Matching source overpressures to the field removes it (p = 0.68).
- The gains and the D/D₀ slope depend on the boundary (smaller with a no-flow edge).
- Model source overpressures differ from the field (`MATCH_SRC_DP`).
- `decade_grid` has one step fewer in the first decade and is linear within decades. The effect on Δlog D is ≤ 0.025 (off-by-one) and +0.02 on average against a 4× finer grid (`grid_check.py`).
- Dense O(N²) stress-transfer and DDM storage in `mechanics.py` limits scaling to large networks. It is not used by the site model.
- μ = 10⁻³ Pa·s throughout; field comparisons use ratios, so it cancels.
