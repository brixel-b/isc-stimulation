# Framework v2, step D: baseline check — registration (24 Dec 2026; approved by Bernard 08:18; tag baseline-prereg-20261224)

Purpose (plan section 12.D): show whether the conditioned model reproduces the pre-stimulation cross-hole behaviour well enough for
the scenario comparison (step E) to mean something. Nothing is fitted in this step. All bars below are fixed before any of these
measures is computed.

## 1. What is fixed (inputs, all frozen)
| Item | G1 (base: v16 upper bound, 8 m) | G0 (comparison: M-B) |
|---|---|---|
| Domain, edge | 160 m, closed (no-flow) edge (P2N_BC=noflow) | same |
| Global scaling (step A) | out/p2n/v16u8_L160_noflow/2a_choice.json: +3.0, H 20 m, line source | out/p2n/mb_L160_noflow/2a_choice.json: +3.0, H 40 m, line source |
| Scaling seeds (screened) | 4, 7, 9, 12, 13, 17, 19, 20 | 3, 6, 7, 9, 10, 11, 16, 17 |
| Element multipliers | all 0 | all 0 |
| Interval T | pre-stimulation pulse tests × 10^shift, shared by the open fractures crossing the interval within 2 m (INJ2-4 at its 5e-6 lower bound) | same |
| Ensemble (topology screen, step C) | seeds of 27–50 with ≤ 2 field-responding pairs lacking any flow path: 27, 28, 29, 30, 31, 33, 34, 36, 37, 45, 46, 47, 50 (13) | 27, 31, 32, 42, 43, 44, 45, 49, 50 (9) |
| Field targets | TW analysis, tag windows-prereg/results-20261222: out/windows/targets.csv, pairs.csv | same |

## 2. Already known before this registration (disclosed)
- Topology screen: G1 13/24 (54 %), G0 9/24 (37.5 %). The 40 % geometry test of 12.C is therefore already known: G1 passes, G0 fails.
  G0 is still run, as the comparison case; its baseline verdict is reported with this failure stated.
- Edge checks (step B, descriptive, out/edge_check_v1): downward flag median 0 % for both; upward excess median 6.5 % (G1), 3.2 % (G0);
  per network, 2/13 (G1) and 3/9 (G0) networks exceed 10 % on the upward check.
- Seen for G1 seed 29 only: simulated pressures and derivatives, model only (fig_pressure_stepA_v1–v6), and model arrival times at fixed
  thresholds (anomalous_v1, fig_msd_v1–v3). No model–field comparison of onsets, silent pairs or flow dimension has been computed.
- The field pre-stimulation onsets of the fitted pairs entered the scaling (step A, seeds 3–26); the held-out pairs did not.

## 3. Measures (per network, then ensemble median over the screened networks of each geometry)
Model records: simulated rate-normalised pressure for every field pair in the 2D section (62 responding, 110 silent pairs), processed exactly as in step 2
(p2n_core.Model.features: windows_lib.process with each pair's field noise sigma, rate and test duration t*).

**D1, onset agreement.** RMS over the field-responding pairs (62, minus pairs outside the section) of
log10(t_on, model) − log10(t_on, field). A pair silent in the model enters with a residual of 1.0 log (the step-2 penalty).
Computed for all responding pairs and separately for the held-out ones (12 with onsets).

**D2, silent-pair agreement.** Share of the field-silent pairs (pre class NO RESPONSE, in the section) that are also silent in the model
(no onset within t* at the field noise threshold). All silent pairs, and separately the held-out ones (60).

**D3, flow dimension.** Barker (GRF) fit with free n in [1, 3] (dfnhm.derivfit, as the TW analysis) to the model record inside the
field window of each responding pair with a usable field window (same start and end as the field fit), same fit-quality cut-offs
(0.1 log on pressure, 0.2 on derivative). Per source: median n over that source's fitted pairs; reported for INJ1-1, INJ1-4, INJ2-4.

**D4, edge.** Downward flag share and upward excess share as in step B (known, section 2), restated per network.

## 4. Bars (fixed now)
| | Bar | Applied to |
|---|---|---|
| D1 | ensemble median RMS ≤ 0.5 log (onsets within about a factor of 3) | all responding pairs (primary); held-out reported with the same bar |
| D2 | ensemble median share ≥ 0.6 | all silent pairs (primary); held-out reported with the same bar |
| D3 | ensemble median of the per-source median n < 2 for each of INJ1-1, INJ1-4, INJ2-4 | pairs with a successful model fit |
| D4 | ensemble median ≤ 10 % for both flags | as in step B (already met) |

Verdict per geometry: BASELINE ADEQUATE if D1–D4 are all met; otherwise BASELINE NOT ADEQUATE, listing the failed bars. If the
primary and held-out readings of D1 or D2 disagree, both are reported and the held-out reading is stated as the cleaner test.

## 5. What follows
- G1 adequate: the scenario registration (step E) uses the G1 ensemble as is.
- G1 not adequate: step E is still run, reported as conditional on a mismatched baseline (12.D), with the failed bars named.
- G0: reported alongside as the comparison; it does not decide anything for step E.
- No bar, measure or ensemble changes after the run. Anything added later is labelled descriptive.

## 6. Choices decided (Bernard, 24 Dec 08:18: "I agree with your propositions")
1. Edge bar D4 applies to the ensemble median (as in step B); per-network values are reported.
2. Held-out readings are secondary, with the same bars; if they disagree with the primary reading, both are reported.
3. Model-silent responding pairs enter D1 with a 1.0 log residual (step-2 penalty); their number is reported.

## 7. Run
Script baseline_v1.py (committed with this registration; smoke-tested on seed 3, outside both ensembles, printing no measure values), resumable per network; outputs out/baseline_v1/<geometry>/,
frozen with chattr +i and a SHA-256 manifest. Expected run time: about 1–2 min per network at 160 m (22 networks), in the cloud
workspace or on Hetzner. Tags: baseline-prereg-<date> before, baseline-results-<date> after.
