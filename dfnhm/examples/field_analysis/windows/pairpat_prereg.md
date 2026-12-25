# Pre-registration: pair-by-pair pattern, field vs current model (9 field-like GK9o networks)
25 Dec 2026, written and committed before running. Bernard: "ok" (14:48). Replaces the 7 Dec comparison with the old v9/v12 models (fig_pair_pattern_v9_v12).

## Question
Does the current model reproduce WHICH pairs changed most in the field (pair-by-pair pattern), beyond the pooled values?

## Data (fixed, already frozen)
- Field Theis per pair: out/windows/pairs.csv, pairs with theis_pre_ok and theis_post_ok True and finite logT/logS (25 pairs;
  these give the pooled field values dlogT +0.18, dlogS -0.18, dlogD +0.35). Field dlogD = dlogT - dlogS.
- Field onset per pair: out/onset/pairs.csv, dlog_ton (54 pairs).
- Model: out/scen_gk9_v25/v16u8/r<seed>.json, states pre and GK9o, seeds 27, 59, 87, 194, 199, 202, 218, 231, 247.
  Model Theis dlogD per pair and network where both states have logT/logS; model onset dlog D_app = log10(t_on pre / t_on post)
  where both are finite and > 0, excluding both <= 20 s.

## Primary test (Theis dlogD)
- Per pair: model value = median over the networks that have it (pair kept if >= 3 networks).
- Spearman rho(field, model median) over the kept pairs; one-sided p (rho > 0) from 10,000 permutations of the field values
  (seed 20261225). Pattern reproduced if p < 0.05.

## Secondary (reported, no decision rule)
1. Same for onset (field dlog_ton vs model median onset).
2. Per-network rho (Theis and onset): median over networks and number with rho > 0; network 27 alone with its permutation p.
3. Bias: median over pairs of (model median - field), Theis and onset.

## Outputs
pairpat_v1.py -> out/pairpat_v1.json; figure fig_pairpat_v1 (field vs model median per pair with the network 16-84 % range;
map panels as in the 7 Dec figure). Frozen (chattr +i, manifest); tags pairpat-prereg-20261225 / pairpat-results-20261225.
Anything beyond this file is descriptive.
