# Response to the code audit of `isc_dfn_v6.zip` (audit dated 2026-12-01; response 2026-12-02)

Each finding was checked against the code and the per-network outputs. The physics and the pre-registered protocol are unchanged.
The v6 results are unchanged except where noted below.

| # | Finding | Verdict | Action |
|---|---|---|---|
| P1 | `flow.components()` ignores its mask | **Not reproduced.** Line 53 builds the graph from `net.seg_i[m]`, `net.seg_j[m]`. On a 4-node chain, masking the middle segment gives two clusters (`[0 0 1 1]`). An integer 0/1 array instead of a boolean mask raises an error; it does not give silent wrong results. None of the v6 percolation or patch analyses call `components()` (`perc_concept.py` and `patch_tests.py` build their own conductive-only graph). | None needed. |
| P1 | v6 paths not covered by `setup_paths.py` | **Confirmed.** | All absolute paths are replaced by paths relative to each file (`_ROOT = Path(__file__).resolve().parents[k]`), and the drivers `cd "$(dirname "$0")"`. `setup_paths.py` is no longer needed. Verified from a fresh unzip (below). |
| P2 | No-flow sensitivity fails QC | **Confirmed as reported, but the cause is the metric, not the solution.** The failing quantity is the relative residual ‖Mx−b‖/‖b‖ for source INJ2.P4 (mass balance ≤ 3.3e-5 everywhere). With a no-flow edge, ‖b‖ (storage only) is about 10¹¹ times smaller than ‖M‖‖x‖, so round-off in the product (≈1e-11 absolute) appears as 1e-4. The normwise backward error ‖Mx−b‖/(‖M‖‖x‖+‖b‖), the standard measure of solve accuracy, is ≈1e-18. Diagonal scaling of the matrix did not change the residual, which confirms it is a round-off floor. | QC now stores both measures (`res`, `berr`). The checker uses mass balance and backward error against the pre-registered 1e-4 tolerance and still reports the old residual. The no-flow ensemble was rerun (16 + 16) so its stored QC includes the backward error; it now passes, with identical results. See "Rerun". |
| P2 | Event specificity depends on source-pressure matching | **Confirmed; this is a scientific limitation and is stated as such.** The pattern measures (Δρ, swap test) pass only in the main ensemble (p = 0.006) and the short-fracture network (p = 0.04). They fail with matched source pressure (p = 0.68), the no-flow edge, and 10 of 12 other checks. The magnitude contrast (real > rotated Δlog D) holds in every check except the no-flow edge, where it is marginal (13/16, p = 0.06): 46/48 main, and 14–16 of 16 in each sensitivity (Wilcoxon p ≤ 0.006). | The manuscript claims the magnitude contrast and explicitly does not claim the link pattern. The swap test is reported as not robust (Table 3 and text). |
| P2 | Picard non-convergence silently accepted | **Confirmed in `simulate()`, but not used by any v6 result.** The site cross-hole tests use `LinearTransient` (linear, no Picard loop). The coupled solver appears only in older concept scripts. | `simulate()` now returns `converged` (per step) and `n_unconverged`; the ensemble checker fails if any are recorded. |
| P2 | Dense N×N stress-transfer storage | **Confirmed.** Not used by the v6 site model (aperture changes are prescribed; no stress transfer). | Stated as a scaling limitation; no change. |
| P2/P3 | Checker does not enforce completeness or conditioning | **Confirmed** (the conditioning skip was a workaround for a crash on the `cond` key). | `site_ensemble_check.py` now fails on missing or duplicate seeds (`--seeds`), identical real/rotated rules, mass balance or solve accuracy > 1e-4, conditioning > 0.01 log, or unconverged steps. `--single` handles rule B, which has no rotated set by design. `analyse_v4.py` uses it for the status column. |
| P3 | `decade_grid` first decade one interval short; linear within decades | **Confirmed.** | Kept, because changing it changes the stored results. Effect quantified on one network (see "Time grid"). |
| P3 | Rule A/B rows missing from the results table | **Confirmed.** | `results/v6_results_table_full.csv` now has all 15 v6 ensembles, and the per-network outputs (`results/parts/site_v6*_parts`, 12 MB) are included so the table can be recomputed: `TABLE=... python analyse_v4.py _v6 ...`. |

## Full v6 table (Δlog D real / rotated, real > rotated, swap-test p)

| Ensemble | Δlog D real / rotated | Real > rotated | Wilcoxon p | Swap-test p | Slope |
|---|---|---|---|---|---|
| v6 main (segment rules) | 0.37 / 0.06 | 46/48 | 0.000 | 0.005 | -0.22 |
| v6 no-flow edge | 0.22 / 0.13 | 13/16 | 0.058 | 0.612 | -0.10 |
| v6 source dp matched | 0.59 / 0.29 | 16/16 | 0.000 | 0.679 | -0.16 |
| v6 rule A: whole host fracture | 0.62 / 0.48 | 14/16 | 0.006 | 0.085 | -0.33 |
| v6 rule B: pressure-placed opening (no rotated set) | 0.15 / – (main null 0.06) | – | – | – | 0.01 |
| v6 domain 120 m | 0.26 / -0.01 | 15/16 | 0.000 | 0.321 | -0.17 |
| v6 sparse network | 0.39 / 0.04 | 16/16 | 0.000 | 0.146 | -0.33 |
| v6 short fractures | 0.53 / 0.20 | 16/16 | 0.000 | 0.038 | -0.38 |
| v6 long fractures | 0.53 / 0.22 | 16/16 | 0.000 | 0.889 | -0.15 |
| v6 dense network | 0.51 / 0.17 | 16/16 | 0.000 | 0.774 | -0.11 |
| v6 delta 61 um | 0.42 / 0.17 | 15/16 | 0.005 | 0.443 | -0.20 |
| v6 delta 110 um | 0.59 / 0.32 | 15/16 | 0.005 | 0.177 | -0.27 |
| v6 event distance 2 m | 0.92 / 0.57 | 16/16 | 0.000 | 0.932 | -0.53 |
| v6 above-threshold network | 0.38 / 0.11 | 16/16 | 0.000 | 0.662 | -0.43 |
| v6 semicorrelated T-length | 0.39 / 0.14 | 14/16 | 0.005 | 0.320 | -0.39 |

Field: Δlog D +0.43, slope −0.38. All 15 ensembles pass the checker (complete, QC ≤ 1e-4, conditioning ≤ 0.01 log).

## Rerun of the no-flow ensemble

Same seeds, same settings (`run_noflow_rerun.sh`); the original outputs are kept as `site_v6_noflow_parts_orig`.
- Results identical to the original run: maximum |Δlog D| difference 0.0 over all links and stimulations, no response flips.
- QC: mass balance ≤ 3.3e-5; backward error at round-off; old relative residual 1.0–1.2e-4 (round-off floor, see P2). The ensemble passes.
- With all 16 networks: Δlog D 0.22 real / 0.13 rotated, real larger in 13 of 16 (Wilcoxon p = 0.06), slope −0.10. The earlier draft
  left out seed 10 (12 of 15, p = 0.08). The conclusion is unchanged: with a closed boundary the magnitude contrast is marginal.

## Time grid

One network (seed 10, main settings), cross-hole tests before and after all six stimulations, refitted with five grids:
current (12/decade, linear within decades, first decade one step short), the off-by-one fixed, log-spaced 12/decade, and linear and log-spaced at 48/decade.

| Grid | Mean Δlog D (links responding before and after) | Max per-link difference from current | ρ with current |
|---|---|---|---|
| current | +0.561 (33 links) | – | – |
| off-by-one fixed | +0.561 (33) | 0.025 | 1.000 |
| log-spaced 12/decade | +0.597 (28) | 0.100 | 0.997 |
| linear 48/decade | +0.576 (34) | 0.064 | 0.999 |
| log-spaced 48/decade | +0.580 (32) | 0.100 | 0.997 |

The off-by-one has no effect. Against the refined grids, the current grid underestimates the mean gain by about 0.02 log units
and preserves the link ranking. The two refined grids also differ from each other by up to 0.1 log on single links: this scatter
comes from the Theis fit's sensitivity to time sampling near detection, not from time-step accuracy. It is small against the
effects reported (real 0.37 vs rotated 0.06). The stored results are kept on the current grid; `grid_check.py` reproduces this table.

## Fresh-unzip check

The package was zipped, unzipped into an empty folder, and one network (main settings, seed 3, event rule) was run with the
documented driver settings and no path setup. Result: identical to the stored output (maximum |Δlog D| 0.0 before and after every
stimulation, no response flips), with the new QC fields stored.
