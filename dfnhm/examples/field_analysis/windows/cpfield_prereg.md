# cpfield — pre-registration (29 Dec 2026, 17:05)

Two field tests of critical-path predictions, on existing repeat (pre/post) cross-hole data. Written and committed before any of the
relationships below was computed (only column names and pair counts were looked at). Bernard tags `cpfield-prereg-20261229` later.
Anything decided after seeing results is descriptive; amendments logged before use.

## Data
- Onset table out/onset/pairs.csv (onset-prereg/results-20261222): pairs with fld3 == "both" and finite dlog_ton (the onset test set);
  ton_pre, A_pre, A_post, Qpre, Qpost; dlog_ton > 0 = earlier after stimulation.
- CS table audit/inputs_amend1/cs_a1_quick.csv (amendment 1, main set): determinable pairs; dlogT, dlogD (post minus pre).
- Local (near-well) permeability change: out/pr/intervals.csv dlogT_refit (PR, pulse-test refit) of each interval.
- Distances r: isc_in/src/data/interval_distances.csv.
Derived: rate-normalised amplitude a = log10(A/Q); Δa = a_post − a_pre; normalised pre onset W_t = log10(ton_pre / r²) (larger = slower,
i.e. weaker connection before stimulation).

## Test F1 — weakly connected pairs gain most
Critical-path prediction: the pairs whose best path had the tightest bottleneck before stimulation gain most when bottlenecks open.
To avoid regression to the mean, predictor and response are different measurements.
- **F1 primary:** onset set; Spearman ρ(W_t, Δa). Prediction ρ > 0 (slower before → larger amplitude gain).
- **F1 secondary:** onset set; Spearman ρ(a_pre, dlog_ton). Prediction ρ < 0 (smaller amplitude before → larger speed-up).
- Null: 5000 permutations of the response within source (seed 20261229); one-sided p in the predicted direction.
- SUPPORTED if |ρ| ≥ 0.3 in the predicted direction and p < 0.05; NOT SUPPORTED otherwise. Fewer than 15 pairs: UNDERPOWERED.
- Descriptive: CS determinable pairs, ρ(W_t, dlogT) and ρ(W_t, dlogD).

## Test F2 — local and inter-well gains come apart
Critical-path prediction: the inter-well gain is set by bottlenecks between the wells, not by the near-well permeability change.
- Local pair gain L = mean of dlogT_refit at source and observer (pairs where both have a value); also observer alone (reported).
- **F2 primary:** CS determinable pairs; Spearman ρ(L, dlogT_CS). **F2 secondary:** onset set; ρ(L, dlog_ton).
- Readings (each): DECOUPLED (consistent with critical-path control) if |ρ| < 0.3; COUPLED if ρ ≥ 0.5 and within-source permutation
  p < 0.05 (one-sided); otherwise INCONCLUSIVE. Fewer than 15 pairs: UNDERPOWERED (reported, reading descriptive).

## Caveats stated before running
Few sources (pairs share a source; within-source permutation handles part of it); INJ1-1 rate changed ×4 (linearity assumed);
amplitude is the end-of-test Δp, sensitive to boundary effects; W_t uses the straight-line distance; a DECOUPLED reading is also what
noise alone would give, so it supports critical-path control only together with the model results.

## Outputs
windows/cpfield.py -> out/cpfield/ (f1_units.csv, f2_units.csv, summary.json); frozen with a manifest; results tag by Bernard.
