# Framework v2, step E: kinematic scenarios — registration (24 Dec 2026; approved by Bernard 09:42; tag scenarios-prereg-20261224)

## Status and framing
The baseline check (step D, tag baseline-results-20261224) found BASELINE NOT ADEQUATE for G1 and G0 (onset RMS 0.59 and 0.53 against
0.5 log). Per plan 12.D and the step-D registration, step E is reported as **conditional on a mismatched baseline (onsets off by a
typical factor of about 4 rather than 3)**. Scenarios are compared with each other and with a null control on the same networks, which
cancels a common onset bias but not the network-to-network scatter. No inversion (Bernard, 24 Dec 08:48).

## Inputs (frozen)
G1 ensemble (13 networks: 27, 28, 29, 30, 31, 33, 34, 36, 37, 45, 46, 47, 50) and G0 (M-B, 9: 27, 31, 32, 42, 43, 44, 45, 49, 50);
160 m, closed edge; step-A scaling; element multipliers 0. Six stimulations in the field order HS2, HS4, HS5, HS3, HS8, HS1
(sitesec.ORDER), openings combined over stimulations by their maximum; boreholes never opened. Opening size 46 um field-equivalent
for all scenarios (the Phase 3 size), i.e. 46e-6 x 10^(shift/3) in model apertures. Openings are applied through the Barton-Bandis
state (new aperture -> zero-stress aperture by bb_invert -> aperture and compliance by barton_bandis -> storage = compliance + b c_w),
so storage is coupled to opening. Post-stimulation tests at the field post rates and post noise, same record length as pre.

## States (nothing fitted)
- **K0 null control**: post-stimulation tests with no opening (rates and noise change only).
- **K1 local reactivation**: patch within 1.5 m of each stimulated interval on its host structure (Phase 3 variant A).
- **K2 seismic reactivation**: sub-cells within 1 m of each stimulation's located events (E1 rule). Control **K2rot**: each event cloud
  rotated about its injection point by an angle drawn from rng([seed, 99, stimulation index]) (location vs extent).
- **K3x cross-family linking**: K1 plus the sub-cells of the segments on the widest (maximum-bottleneck log T) path from each stimulated
  interval to the nearest fault-core trace of the other family (S1 <-> S3); core and borehole segments not opened.
  (Replaces K3, linking to the nearest trace of any family, which the discrimination check could not tell apart from K1.)
- K4 dropped (Bernard 08:51); the storage question is signature 6.

## Signatures (same definitions on model and field)
Onset = the ON-test onset (field_analysis/onset/onset.py, copied unchanged): 60 s running median, baseline = median of the first 10 s,
one threshold per pair for both epochs theta = 3 x max(sigma_pre/Q_pre, sigma_post/Q_post), first time above theta for >= 60 s within
the pair's common duration t*; pairs with both onsets <= 20 s dropped.

| # | Signature | Field value | Role |
|---|---|---|---|
| 1 | median log10(t_on,pre / t_on,post) over the field pairs responding before and after (ON set, 53), model onsets in both | +0.19 (x1.55 earlier) | decides |
| 2 | share of FLD3-silent-before pairs (in the section) with no onset before and an onset after | 15/110 = 0.136 (out/field_gained_on_v1.json) | decides |
| 3 | signature 1 for S1-involved pairs minus the other pairs | 0.30 - 0.18 = +0.12 | reported |
| 4 | signature 1 terms: median at INJ1-1 minus median at INJ2-4 | 0.48 - 0.05 = +0.43 | decides |
| 5 | share of pairs with a Barker fit before and after whose n rises, relative to K0 of the same network (s5 - s5[K0]) | no field counterpart | descriptive |
| 6 | median Δlog S (Theis fits in the field windows, pairs fitted before and after) | -0.18 (20 of 25 negative) | reported |

## Readings
- Per state (K1, K2, K2rot, K3x, and K0 for reference), per signature 1-4 and 6: CONSISTENT if the field value lies inside the 10-90 %
  range of the network values; otherwise NOT CONSISTENT, stating whether the model change is too small or too large.
- A state "reproduces the field change" only if CONSISTENT on signatures 1, 2 and 4.
- Scenario comparison: for each signature, paired differences between states over the same networks (sign test), including each
  scenario against K0 (does the scenario change anything measurable).
- Independent check (not a signature): post-stimulation model interval T against the measured post-stimulation pulse-test gain per
  stimulated interval, reported per state.
- Primary: G1. G0 reported alongside with the same readings.

## Already known before this registration (disclosed)
Discrimination checks on G1 networks 27, 29, 45 (descriptive, model only; out/scen_discrim_v1, _v2, _v2_k0, _v3):
- with the final definitions (v3): K0 gives 0 on signatures 1-4; K1 is close to K0 (s1 0 to -0.04); K3x small (s3 +0.01 to +0.16);
  K2 s1 -0.04 to -0.20, s3 +0.14 to +0.89, s4 -0.04 to +0.85; K2rot similar to K2 in two networks, weaker in one.
- **No state gave earlier onsets on these three networks (signature 1 between -0.20 and 0.00).** The direction of signature 1 is
  therefore known for 3 of the 13 G1 networks; the registered run covers all 13 (and G0).
- Uncoupled storage (aperture only) changed signature 1 little (K2u -0.14 to +0.05); not part of the registered states.
- v1/v2 used epoch-specific onset thresholds, unlike the field; corrected in v3 before this registration.

## Run and outputs
scen_v3.py (states K0, K1, K2, K2rot, K3x) and scen_sig_v3.py (signatures), committed with this registration; outputs
out/scen_v3/<model>/r<seed>.json and the signature files, frozen with chattr +i and a SHA-256 manifest; readings script written after the
run applies exactly the rules above. Tags: scenarios-prereg-20261224 before, scenarios-results-<date> after. Cloud workspace.

## Choices decided (Bernard)
08:51: K3 linking rule; K4 dropped (signature 6); onset-based signature 3; run in the cloud workspace.
09:42: null control K0 added; K3x replaces K3; signature 2 with the common threshold; signature 5 relative to K0 (descriptive); the
signature-1 direction seen on three networks disclosed.
