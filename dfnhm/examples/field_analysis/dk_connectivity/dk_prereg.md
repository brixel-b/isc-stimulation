# Permeability change at unstimulated intervals: distance vs connectivity (PRE-REGISTRATION DRAFT v2, 15 Dec 2026)

v2 (Bernard: no randomisation): every random step replaced by a deterministic one; the result does not depend on a seed.

Status: DRAFT for Bernard's approval; nothing below has been computed. On approval: commit + annotated tag `dkconn-prereg-20261215`;
results: commit + tag `dkconn-results-<date>`, outputs `chattr +i` with a SHA-256 manifest.

## What has already been seen (disclosed; this is not a blind pre-registration)
- The single-hole permeability changes of all 16 intervals (data/aperture_all_intervals.csv) and their distances to the six injection
  points; Spearman rho of signed dlog k vs minimum distance for the 10 unstimulated intervals = 0.02 (p 0.96), and vs the number of
  stimulations whose variable-strain zone contains the interval = -0.18 (15 Dec 21:45, running log).
- Counts of FLD3 pairs between each unstimulated interval and the six stimulated intervals that responded before stimulation
  (printed 15 Dec 21:55, not correlated with anything).
- Stimulation pressure responses (data/xhole_during_stim.csv) at PRP1-2, PRP2-1 and PRP2-2 (15 Dec 21:50).
The test below was designed after these looks. Its result is therefore reported as a pre-specified but not blind test.

## Question
For the intervals that were not stimulated, is the size of the permeability change better explained by hydraulic connectivity to the
stimulated intervals than by distance to them? A homogeneous-medium picture predicts that changes decay with distance; a
fracture-network picture predicts that they follow connectivity, independent of distance.

## Data (all frozen)
- Response: data/aperture_all_intervals.csv, the 10 intervals with stimulated = False (INJ2-2, INJ2-3, INJ2-5, PRP1-1, PRP1-2, PRP1-3,
  PRP2-1, PRP2-2, PRP3-1, PRP3-2). Primary response: |dlog k| (size of change, either sign). Secondary: signed dlog k.
- Distance D: 3D distance from the interval midpoint (data/interval_midpoints.csv) to the nearest of the six injection points
  (data/hs_injection_points.csv). Secondary: mean distance to the six.
- Connectivity C (primary): fraction of the interval's FLD3 pairs with the six stimulated intervals (INJ1-1..1-5, INJ2-1; either as source
  or receiver) classified RESPONDS before stimulation (pre_3), among those that are determinable (RESPONDS or NO RESPONSE).
  Tag fld3-results-2026-12-12. Available for all 10.
- Connectivity C2 (secondary): maximum over the six stimulations of the normalised pressure response during stimulation,
  dpmax / dp_inj (data/xhole_during_stim.csv). Available only for the 7 PRP intervals (INJ2 was monitored as one passive interval).

## Primary readings (all deterministic; no random numbers, no seed)
P1 Connectivity. Spearman rho(|dlog k|, C), one-sided rho > 0. Exact permutation p: rho recomputed for all 10! = 3 628 800 orderings of C
   (average ranks for ties); p = share of orderings with rho >= observed. SUPPORTED if p < 0.05.
P2 Connectivity vs distance. Difference delta = rho(|dlog k|, C) - rho(|dlog k|, -D). Deterministic jackknife: the 10 leave-one-out values
   of delta give a standard error; 95 % interval delta +- t(0.975, 9) x SE. SUPPORTED if the interval excludes 0 (connectivity the
   better predictor). Reported alongside, also deterministic: Williams' test for two dependent correlations sharing |dlog k|
   (on Fisher-z values, n = 10).
Power (computed before the test, analytic, no simulation): power of a one-sided Spearman test at alpha 0.05 with n = 10 for true rho =
   0.5, 0.7, 0.9, from the Fisher-z approximation (z = atanh(rho), SE = sqrt(1.06/(n - 3))). If power at rho = 0.7 is below 0.5, a
   non-significant P1 is reported as UNDERPOWERED, not as evidence against.

## Secondary (descriptive, no verdict)
S1 Signed dlog k with C and D. S2 C2 on the 7 PRP intervals. S3 Mean distance instead of minimum distance. S4 Leave-one-out: P1 rho with
each interval removed (sensitivity to PRP1-2 and PRP2-2, the two largest changes). S5 The same analysis including the 6 stimulated
intervals (16 intervals), clearly labelled as mixing direct stimulation with indirect effects.

## What a result would and would not show
- SUPPORTED P1 and P2: changes at unstimulated intervals follow pre-existing hydraulic connectivity rather than distance, supporting a
  network description. Not a proof of mechanism (n = 10).
- NOT SUPPORTED with adequate power: connectivity before stimulation does not explain the changes either; the network argument then rests
  on the other evidence (coupling changes, stimulation pressure responses, DFN reproduction of couplings).
- Known issues: dlog k is the campaign total (Jan -> Mar 2017), not per stimulation; standard errors 0.03-0.28 log; the reductions
  (PRP1-2, INJ2-5) may have a different cause than the increases, which the primary |dlog k| response does not distinguish.
