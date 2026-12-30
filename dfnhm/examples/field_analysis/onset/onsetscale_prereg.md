# Onset scaling and critical-bond types: pre-registration (30 Dec 2026)

Approved by Bernard 30 Dec 2026 02:02 ("go ahead"), after the literature review (review doc sections 8, 8b, 8c). Written and committed before any of
the analyses below is run. Context, known before this registration: the pooled descriptive fit of field onset time on distance,
t_on ∝ r^b, gave b = 1.38 [0.46, 2.31] before stimulation (57 pairs, 9 sources; out/onset_distance_v1.json, OLS, bootstrap over pairs);
per-source fits with 4–13 pairs are uninformative. Nothing else listed here has been computed.

Decision recorded with this registration (Bernard 30 Dec 02:02): onset stays a field result; future model conditioning relies mainly on
intermediate-arrival measures (boundary-free windows: windowed T, S, D, flow dimension n; t50). Early-arrival measures (onset, response
class) are reported, not used as the main conditioning bar.

## Part O: onset–distance exponent (early-arrival measure)

Data (fixed): out/onset_distance_v1.csv (field onsets t_field from the ON test; model onsets t_med = 9-network median of ton_on,
out/scen_gk9_v28, states pre' and GK9o2m, pairs with ≥ 5 networks giving an arrival; r = 3D distance between interval midpoints,
isc_in/src/data/interval_distances.csv). Rows with finite t > 0 only.

Estimator: log10 t = a_s + b log10 r, ordinary least squares with one intercept per source (source fixed effects), so b is the
within-source exponent and source-to-source offsets (source transmissivity, rate) do not enter it. Sources with fewer than 2 pairs
contribute nothing to b and are dropped. 95 % interval: cluster bootstrap over sources (resample sources with replacement, all
their pairs; 4000 draws, seed 20261230; a draw with zero within-source variance of log r is skipped). Also reported: the pooled OLS
slope (as v1) and the per-source slopes (descriptive).

- O1 field, before and after. Reading on the before fit (primary), the after fit reported with the same rule:
  NOT PERCOLATION-LIKE if the upper 95 % limit of b < 2.6 (2D backbone dw 2.63, Grassberger 1999 via de Dreuzy & Davy 2007);
  PERCOLATION-LIKE if the lower limit > 2.6; otherwise INCONCLUSIVE. Separately: CONSISTENT WITH NORMAL DIFFUSION if the interval
  contains 2; FASTER THAN NORMAL if the upper limit < 2; SLOWER THAN NORMAL if the lower limit > 2.
- O2 model, before (pre') and after (GK9o2m): the same estimator and readings on t_med. Plus the difference b_field − b_model with a
  paired cluster bootstrap over sources (pairs present in both); SAME SCALING if its interval contains 0.
- O3 distance restriction (literature: tortuosity stabilises beyond about 10 l_min, Reeves et al. 2023; l_min 1 m background):
  O1 and O2 repeated on pairs with r > 10 m only. Power warning: r spans 10–27 m (0.43 log), so the interval is expected to be wide;
  if it is wider than 4 (in b), the reading is UNDERPOWERED instead of the three readings above.

Not claimed whatever the result: a dw in the strict sense (onset is a first-exceedance time with a per-pair threshold, not a fitted
characteristic time; pairs are on a 2D model or a 3D field, not one cluster).

## Part C: critical-bond and bridge types; percolation parameter per set

Networks: the 9 field-like networks (27, 59, 87, 194, 199, 202, 218, 231, 247), v16u8, 160 m, same environment as critbond_v2.py
(P2N_BC noflow, OVR_SITESEC sitesec_v16, IV_T0 refit_v2), segment apertures from out/scen_gk9_v28/v16u8/seg_<seed>.npz.
No flow is solved; networks are rebuilt to read the fracture of each segment (net.seg_fid), its population (concept_model_v15
build info 'pop': background, damage, core, borehole) and its length.

- C1 critical bonds. Pairs: (a) the 38 stimulated-interval -> bridge-target pairs of critbond_v2 (before and after); (b) all field
  pairs with an onset before stimulation (part O pairs) that are connected in the model, critical bond before (pre').
  Critical bond = bottleneck segment of the widest path, tie-robust (rounded log T, then segment id), as critbond_v2.
  Per critical bond: population and fracture length. Classes: background-long (background, length ≥ 8 m, the damage-zone l_max),
  background-short (< 8 m), damage, core, borehole.
- C2 bridges: K9o2 bridge segments (log b_K9o2 − log b_pre > 0.3, not borehole) on the after widest path of the (a) pairs: same classes.
- Readings (descriptive shares with the count of networks): LONG-FRACTURE CONTROL if background-long is the most common class of
  critical bonds in (b) before stimulation; SMALL-FRACTURE CONTROL if damage plus background-short together exceed 50 %; otherwise MIXED.
  The same rule for the bridges (C2) and for the (a) critical bonds after stimulation.
- C3 percolation parameter per population (Bour & Davy 1997 form for 2D: p = Σ l² / A over the fractures generated in the domain,
  before pruning, lengths clipped to the domain). Background over the whole 160 m domain. Damage fractures per family (S1, S3): over
  a strip of half-width 3β about the cores (β = 0.64 m S1, 1.02 m S3), A = total core trace length × 6β, counting fractures whose
  centre lies in the strip. Reported against p_c ≈ 5.6 for isotropic 2D sticks (Robinson 1983; Balberg et al. 1984); the sets are
  oriented, so this threshold is indicative only. No verdict.

## QC and rules
Store a QC record in each output (key qc: dfnhm.qc.settings(), environment, seeds, input file hashes). Outputs: out/onsetscale/
(o_results.json, o_by_source.csv, c_critbond.csv, c_summary.json, c_perc.json); new names, never overwritten; frozen with chattr +i and a
SHA-256 manifest. Tags (Bernard, laptop): onsetscale-prereg-20261230 on this commit; onsetscale-results-20261230 on the results commit.
Anything decided after seeing results is labelled descriptive.

## Implementation fix 1 (30 Dec 2026 02:20, logged before any part-C output existed)
Part C first stopped at its own check (segment count differed from out/scen_gk9_v28): the build wrapper was installed before
p2n_core.setup_env, which built a different network. Fix: install it after setup_env (as prune_check_v1), and check that seg_i and
seg_j equal those stored in seg_<seed>.npz. No procedure, pair set or reading changes. Part O had already run (unaffected).
