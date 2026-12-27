# Pre-registration: is the gain–initial-transmissivity trend a measurement-error artefact? (rtm)

Written 27 Dec 2026, before any computation of the quantities below. Approved by Bernard ("yes", 27 Dec 2026 23:41).
Analysis script, outputs and figure are written only after the tag `rtm-prereg-<date>` exists.

## Question
At the six stimulated Grimsel intervals the gain G = log10(T1/T0) falls with log10 T0 (OLS slope β_obs = −0.505 ± 0.054,
from `dfnhm/examples/out/additive_model_v1.json`, original pulse-test fits). G and the x-axis share log T0, so random
error in log T0 alone produces a negative slope (regression to the mean). How much of β_obs can that explain, and how
large would the error in log T0 have to be to explain all of it?

## Data (fixed)
- Intervals: inj1p1, inj1p2, inj1p3, inj1p4, inj1p5, inj2p1 (the six stimulated monitoring intervals; selected because
  they were stimulated, not on T0).
- x_i = log T0 and G_i = G_original from `out/additive_model_v1.json` (field `grimsel`).
- Standard errors se0_i, se1_i of log T0 and log T1 from `isc_in/src/data/pre_post_interval_k.csv` (columns se0, se1;
  log k and log T differ by a constant per interval, so their errors are the same). inj1p1 has n1 = 1 and se1 = 0.01 is a
  placeholder; it is covered by the error floor f below.
- Grimsel only. Bedretto and Yucca Mountain have no per-point errors and are excluded.

## Null model (no physical dependence of gain on T0)
True gain is the same for all intervals, G_true = mean(G_i). Per Monte Carlo replicate r:
- true x: x_true,i = x̄ + (x_i − x̄)·sqrt(max(0, 1 − σ̄0² / s_x²)), with σ̄0² the mean error variance of x and s_x² the sample
  variance of x (the observed spread minus the error spread);
- errors: e0_i ~ N(0, σ0_i²), e1_i ~ N(0, σ1_i²), independent, with σ0_i² = (k·se0_i)² + f², σ1_i² = (k·se1_i)² + f²;
- simulated data: x_sim,i = x_true,i + e0_i, G_sim,i = G_true + e1_i − e0_i;
- statistic: OLS slope β_r of G_sim on x_sim.
100 000 replicates per (k, f), numpy default_rng seed 20261227.
p(k, f) = fraction of replicates with β_r ≤ β_obs (one-sided).

## Error settings (fixed)
- Primary: k = 1, f = 0 (reported errors).
- Error multiplier k ∈ {1, 2, 3, 5} with f = 0 (reported se from 2–4 repeats may be too small).
- Method-error floor f ∈ {0, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0} log units with k = 1 (errors common to a fitting method that
  repeats do not capture: model choice, compliance, skin).
- Break-even floor f*: the smallest f (bisection on 0–2 log units, tolerance 0.01) at which p(1, f) ≥ 0.05.
- Also reported: the median null slope at each setting, and an attenuation-corrected slope
  β_c = (cov(x, G) + σ̄0²) / (var(x) − σ̄0²) at k = 1, f = 0 and at f = 0.3.

## Plausible size of method error (fixed before computing)
Upper plausible floor f_plaus = 0.3 log units. Basis: two independent analyses of the same interval differ by 0.16
(INJ1.P2, Bernard vs pre_post table, length convention), and pulse-test transmissivities from different analytical models
typically differ by a few tenths of a log unit.

## Decision rules
- Artefact excluded (strong): p(1, 0) < 0.01 and f* > 0.5.
- Artefact unlikely (moderate): p(1, 0) < 0.01 and 0.3 < f* ≤ 0.5.
- Artefact cannot be excluded: f* ≤ 0.3, or p(1, 0) ≥ 0.01.
The wording in the paper follows the category reached; no other reading of the outcome is used as confirmatory.

## Not tested (stated limits)
- Systematic errors that vary with T itself (for example a compliance or skin bias that grows at low T and differs between
  the pre and post analyses): these are not random and the null above does not cover them.
- Errors correlated between the pre and post fits (same analyst, same model) would reduce the artefact; ignoring them is
  conservative.
- n = 6: p values below about 0.001 are not distinguishable in practice; f* is the main result.

## Outputs (new names, frozen after the run)
- Script `dfnhm/examples/field_analysis/rtm/rtm_v1.py`; results `dfnhm/examples/out/rtm_v1.json`;
  figure `figures_out/paper/fig_rtm_v1.png` (null slope distributions at k = 1 for f = 0, 0.3 and f*, with β_obs; and p vs f).
- Manifest `MANIFEST_rtm_v1_<date>.sha256`; tag `rtm-results-<date>` made by Bernard.
