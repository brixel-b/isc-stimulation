# XS — synthesis of all pre/post cross-hole constant-rate tests: pre-registration DRAFT v1 (16 Dec 2026)

Status: DRAFT, awaiting Bernard's approval. Nothing below has been computed. Once approved: commit + tag `xs-prereg-YYYYMMDD`,
then run, then tag `xs-results-YYYYMMDD`. Outputs frozen (chattr +i) with SHA-256 manifest.

## 0. What is already known (not testable blind)
FLD3 (pre-registered 11–12 Dec) already classified the 204 pairs (12 sources × 17 observers) at 3σ:
both 57, gained 19, lost 2, neither 80, not determinable 46. The gained-vs-lost asymmetry (19 vs 2) has therefore been seen;
it is reported here with an exact McNemar test but labelled **descriptive (already observed)**, not as a pre-registered result.
Identical-window diffusivity: ×2.1 on 23 usable pairs (seen). Boundary time INJ2-4 earlier in 9/9 (seen).
What has NOT been looked at: arrival times, rate-normalised amplitudes, rank stability, and where the changes sit.

## 1. Data and scope
- Raw records preCri / postCri ('01_raw files', 1 Hz, dp in kPa), same pairs, sources, post-test choice and t* = min(pre, post)
  duration as FLD3 (out/fld3/pairs.csv, tag fld3 results). Everything evaluated on the identical window [0, t*].
- **Rate condition (primary set).** Normalising by Q assumes a linear response. 9 sources were re-tested at the same rate
  (Qpost/Qpre 0.98–1.00): inj1p3, inj1p4, inj1p5, inj2p3, inj2p4, inj2p5, prp1p1, prp1p2, prp1p3 → 153 pairs.
  3 sources were re-tested at 4–17× the rate (inj1p1 ×4, prp2p2 ×5, inj1p2 ×16.7): 51 pairs, **descriptive only**
  (higher pressure can open fractures during the test itself, which would mimic a stimulation effect).

## 2. Per-pair metrics (pre and post, identical window, same rule for both campaigns)
- **Class**: FLD3 class_3 (RESPONDS / NO RESPONSE / not determinable), unchanged.
- **Strength** s = A / Q, with A = FLD3 amplitude (median of last 5 % of [0, t*] − median of first 30 s), Q in mL/min.
- **Arrival time** t_a = first time the 60 s running median exceeds (median of first 30 s) + 3σ + q and stays above it for
  ≥ 120 s; σ, q as FLD3. Only for RESPONDS records. If t_a falls in the first 30 s → flagged "immediate", t_a = 30 s.
- **Apparent diffusivity** D_a = r² / (4 t_a), r = 3D distance between interval midpoints (distance-corrected speed).
- **Uncertainty**: residual block bootstrap as FLD3 step 2 (300-sample blocks, 1000 draws, seed 20261216) on each record,
  giving a 95 % interval for A, t_a and hence Δlog s and Δlog D_a per pair.

## 3. Transition classes (per pair)
- From class_3: NEW (gained), LOST, STAYS ABSENT (neither), BOTH, not determinable.
- For BOTH pairs: FASTER / SLOWER if the 95 % interval of Δlog D_a excludes 0, else UNCHANGED SPEED;
  STRONGER / WEAKER likewise on Δlog s. Combined into the four quadrants + unchanged.
- **Noise interval (choice to approve):** per-pair bootstrap (above). An empirical null from "distant" pairs is NOT used:
  every pair lies within ~20 m of at least one stimulated patch, so no pair is a clean control.

## 4. Pre-registered hypotheses (primary set, 153 pairs)
- **H1 — main backbone order preserved.** Among BOTH pairs, Kendall τ between pre and post D_a ranks
  (distance-corrected, so τ is not inflated by geometry). SUPPORTED if τ > 0 with one-sided permutation p < 0.05
  (10 000 permutations, seed 20261216) AND τ ≥ 0.5. PARTIAL if p < 0.05 but τ < 0.5. NOT SUPPORTED otherwise.
  Reading: SUPPORTED = consistent with "stimulation did not reroute the main backbone".
- **H2 — speed-up of existing connections.** Wilcoxon signed-rank on Δlog D_a among BOTH pairs, one-sided (> 0).
  SUPPORTED if p < 0.05. Effect size: median ratio with bootstrap 95 % CI.
- **H3 — weak connections gain most (convergence).** Spearman ρ(Δlog s, pre log s) among BOTH pairs, compared with a
  noise-only null (1000 simulations: no true dependence, observed mean change, each pair's bootstrap errors on pre and post).
  SUPPORTED if observed ρ < 2.5th percentile of the null.
- **H4 — new connections sit near the seismicity.** Among pairs not responding before (NEW + STAYS ABSENT), logistic
  mixed model NEW ~ seis_share (FLD3 S2) + log(segment distance to nearest stimulated injection point) + (1|source) + (1|observer).
  SUPPORTED if the seis_share coefficient > 0 with p < 0.05. (Overlaps FLD3 S2, which was descriptive; flagged.)
- Multiple testing: 4 primary tests, Holm correction reported alongside raw p.

## 5. Power (to be run on simulated data BEFORE the real analysis and reported first)
- H1: τ detectable at n_BOTH(primary) with true τ = 0.5 and 0.7, using each pair's bootstrap noise.
- H2: power for true median ratio ×1.5 and ×2.
- H4: with ~19 NEW pairs the model is small; if the simulated power at odds ratio 3 per SD of seis_share is < 0.5, H4 is
  downgraded to descriptive before running.

## 6. Descriptive (no decision rule)
- McNemar exact test NEW vs LOST (already observed).
- Transition (alluvial) counts pre class → post class; quadrant counts.
- Same analyses on the 51 rate-changed pairs, shown separately.
- Source × observer matrix ordered by borehole/fault zone; map of NEW / FASTER / SLOWER paths with the seismicity.

## 7. Figures (planned)
a. alluvial diagram of transitions; b. Δlog D_a vs Δlog s quadrant plot (colour = source, size = distance);
c. pre vs post D_a rank plot (H1); d. map of changed paths over the seismicity. Style: Fig. 1 v24 / spacetime.

## 8. Known limitations (to state in the paper)
- 46 not-determinable pairs are excluded from all tests (reported).
- Pairs share sources and observers → mixed models / permutation within source where relevant.
- t_a depends on the 3σ threshold; sensitivity at 2σ and 5σ reported descriptively.
- Post windows end earlier (boundary reached earlier); the identical window [0, t*] handles this for A and t_a.
