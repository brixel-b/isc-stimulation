# XS-2 — transmission ratio (observer / source pressure change): pre-registration (16 Dec 2026)

Requested by Bernard 16 Dec 14:11 ("Normalising by the source's own pressure change ... do this"). Follows XS (tag xs-results-20261216),
whose strength metric A/Q fell slightly (median Δlog −0.05) while speed rose (×1.46). Nothing below computed before tag xs2-prereg-20261216.

## Metric
R = A_obs / A_src on the identical window [0, t*], A as in FLD3 (median of last 5 % − median of first 30 s), A_src from the source
interval's own channel in the same test. Bootstrap: A_obs draws as XS (seed 20261216), A_src draws by the same slice block bootstrap
(seed [20261216, 7]); Δlog R interval = 2.5–97.5 % of paired draws. Primary set as XS (9 same-rate sources, BOTH pairs).

## Known interpretation limit (stated before running)
A_src includes near-well losses at the source (skin); stimulation reduced them at stimulated sources. A drop in A_src raises R
without any change in the source–observer connection. A/Q is free of source skin in classical theory but sensitive to where else
the injected flow goes (other paths, the tunnel boundary). The two metrics are biased in opposite directions; both are reported.

## Hypotheses (primary set, BOTH pairs)
- H5 — transmission change. Two-sided Wilcoxon signed-rank on Δlog R AND source-cluster sign-flip (two-sided). Reading: INCREASED /
  DECREASED if both p < 0.05 with that sign of the median; else NO SHIFT. Effect: median ratio with bootstrap 95 % CI.
- H6 — weak transmission gains most. Spearman ρ(Δlog R, pre log R) below the 2.5th percentile of a noise-only null (1000 sims,
  per-pair bootstrap SEs, as XS H3). SUPPORTED / NOT SUPPORTED.
- Holm across H5, H6.

## Descriptive
- Source change: Δlog(A_src/Q) per primary source (expected negative where the source became more permeable).
- Quadrants FASTER/SLOWER × R up/down (95 % intervals).
- Boundary reading of 'faster but weaker': Spearman ρ(Δlog D_a, Δlog s) among BOTH pairs (negative = speed-up goes with lower
  late-time amplitude, as expected if the constant-pressure boundary is reached sooner); same with Δlog R.
- Rate-changed sources: Δlog R for their BOTH pairs (R is rate-independent if linear).
