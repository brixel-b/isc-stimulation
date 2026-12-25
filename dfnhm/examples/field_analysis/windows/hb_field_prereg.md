# Pre-registration: field test of the bottleneck-control hypothesis (H-B)
25 Dec 2026, written and committed before running. Bernard: "lets do the test" (14:38).

## Question
Do field pairs whose model bottleneck is opened by a reactivated link (bridge) show larger field changes than the other field pairs?

## Data (fixed, already frozen)
- Networks: the 9 field-like GK9o networks, out/scen_gk9_v25/v16u8 (seeds 27, 59, 87, 194, 199, 202, 218, 231, 247).
- Field: out/onset/pairs.csv. Primary variable: field onset dlog_ton (54 finite pairs). Secondary variable: field category fld3 ("gained" = added response, 20 pairs; "both" = responding before and after, 56 pairs).
- Bridge placement (scen_v24/v25 K9o) used the model widest-path gain only, not field pair data. The 9 networks passed a screen on pooled field signatures, which constrains pooled values but not which pairs change.

## Classification (per network and pair)
- Bottleneck log T* = smallest segment log T on the widest path (maximum spanning forest, boreholes as conduits; helpers from routes_v1), pre' and GK9o.
- Bridge segment: log10(b_K9o) - log10(b_pre) > 0.3, boreholes excluded.
- Pair UNLOCKED (U) if its GK9o widest path contains at least one bridge segment AND (bottleneck rises by >= 0.5 log, or the pair is disconnected before and connected after). Otherwise not unlocked (N).

## Primary test (field onset)
- Per network: D = median(field onset | U) - median(field onset | N); network eligible if both groups have >= 3 pairs.
- Ensemble statistic: mean D over eligible networks.
- One-sided p (D > 0) by permutation: 10,000 shuffles of the field onset values across pairs, with the SAME shuffle applied to all networks (keeps the dependence between networks); seed 20261225.
- H-B is supported by the field onsets if p < 0.05 AND D > 0 in at least two thirds of the eligible networks.

## Secondary tests (reported, no decision rule)
1. Per pair, unlock fraction f = fraction of the 9 networks in which the pair is U. Spearman rho(f, field onset), one-sided permutation p.
2. Added responses: mean over networks of [fraction U among "gained" pairs - fraction U among "both" pairs], one-sided permutation p (shuffling the fld3 labels).
3. Network 27 alone: D and the permutation p of its D.

## Outputs
hb_field_v1.py -> out/hb_field_v1.json; figure fig_hb_field_v1. Frozen (chattr +i, SHA-256 manifest), tags hb-field-prereg-20261225 / hb-field-results-20261225.
Everything beyond this file is descriptive.
