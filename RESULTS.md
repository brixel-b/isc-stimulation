# Results register (21 Dec 2026, updated after XR)

Each claim the paper may make, with its number, where it comes from and its status. Scripts and outputs: SCRIPTS.md. Status: **ready** (can be written), **provisional** (needs the listed step), **dropped** (not to be claimed).

| # | Claim | Number | Source (tag) | Status |
|---|---|---|---|---|
| F1 | Main backbone order preserved (ranks of distance-corrected speed before vs after) | H1: Kendall τ 0.87, n 41, permutation p < 0.0001 (post hoc without log r: τ 0.82) | XS (xs-results-20261216) | ready |
| F2 | Existing connections became faster: model-free response time t50 shorter | H2: apparent diffusivity D_a = r²/(4 t50) ×1.46 [1.18, 1.68] (t50 about 32 % shorter), n 41 pairs, 7 sources; Wilcoxon p 6×10⁻⁸; source sign-flip p 0.0078 | XS (xs-results-20261216) | ready; no fit window involved |
| F3 | Pairs with weak cross-hole pressure responses gained most strength (convergence) | H3: Spearman ρ(Δlog s, pre log s) −0.47 vs noise-only null 2.5 % −0.34, p 0.005, n 42 | XS | ready |
| F4 | New cross-hole pressure responses do not sit preferentially near the seismicity | H4: OR 1.10 per SD of seismic share, p 0.97, not supported | XS | ready (negative); supports "largely without seismicity" |
| F5 | New cross-hole pressure responses far outnumber lost ones | 13 new vs 2 lost after rate rescaling (primary 12 vs 2, p 0.013) | XS, descriptive | ready |
| F6 | No overall shift in transmission ratio | H5: ×1.15, source-level p 0.17; H6 marginal (ρ −0.34 vs −0.33) | XS-2 (xs2-results-20261216) | ready |
| F7 | Cross-hole diffusivity rose | CS curve shift: log D +0.52 (×3.3), KR p 0.028, 18/19 up, 4 sources; agrees with derivative peak times (ρ 0.82) and model-free t50 (ρ 0.65). Not established without INJ1-1 (p 0.17) | CS (cs-results-20261221) | ready as supporting; state the INJ1-1 sensitivity |
| F8 | Stimulated intervals gained; tighter ones gained more (consistent descriptive trend) | slope of log(k/k0) on log k0 −0.46, R² 0.75, OLS p 0.026, permutation p 0.01 (n 6); α = 1e-5: −0.37, p 0.10 (perm. 0.06); leave-one-out −0.35 to −0.56, p 0.03–0.11 (perm. 0.008–0.07); fig_k_k0_robustness_v2 | PR (pr-results-20261216); audit M2 | ready as descriptive trend, n 6, both p values (Bernard 22 Dec) |
| F9 | Cross-hole transmissivity rose; storativity change not established | CS: log T +0.32 (×2.1), KR p 0.009, Holm 0.018, 19/19 pairs up, 4 sources; S −0.13 (p 0.39). Sensitivities: same-shape pairs only supported (Holm 0.035); without INJ1-1 p 0.078; pressure only Holm 0.068. Cross-checks: derivative plateau ratio agrees (median difference −0.01). Theis fits (v12 not reproducible; XR common windows biased low) are not used | CS (cs-results-20261221) | ready with caveats: 4 sources; INJ1-1 rate changed ×4 (linearity assumed) |
| F10 | Size of single-hole changes | per-interval Δlog k in out/pr/intervals.csv, about ±0.5 log | PR | provisional: compliance between Jan and Mar and post C_eff for PRP1-2 to confirm |
| F11 | Ceiling permeability k* | log k* −13.4 [−14.8, −10.6] | PR, descriptive | provisional: tentative extrapolation only |
| F12 | Most seismic stimulations (HS4, HS5) gave the smallest local gains | INJ1-4 +0.25, INJ1-3 +0.29 (α = 1e-5: +0.10, +0.54; still the two smallest of six) | PR | descriptive; caveats: n 6, INJ1-4 post fit POOR, partly confounded with F8 (Bernard 22 Dec) |
| F13 | Changes at unstimulated intervals not controlled by distance or stimulation pressure | P1 and P2 not supported on refit data | dk_conn (dkconn-results-20261215, rerun on PR) | ready (negative) |
| F14 | Flow geometry changed at one pair | one clear change of flow path (INJ2-4 → INJ1-5), plus two pairs flagged by the rule that noise or late-time scatter may explain (INJ2-4 → INJ2-2, INJ2-1); fig_cs_changed_v3 | CS shape classes | descriptive (Bernard 22 Dec) |
| M1 | Models predict pre-stimulation cross-hole pressure responses out of sample | kappa 0.53 (M-B), 0.55 (v15), p < 10⁻⁴ | pairs test P1 (pairs-results-20261215) | ready |
| M2 | Opening at event locations reproduces the network diffusivity gain and S drop; rotated clouds give about a third | 46/48 networks; weakens with a no-flow edge (p 0.08) | v6 ensembles (v6-final) and later checks | provisional: rescore against revised field targets |
| M3 | Stimulation merges intervals into the connected cluster rather than rerouting the backbone | conductive fraction +0.4 to 2.7 %; most opening off the backbone | perc/P2M analyses | provisional: backbone checks (uniform conductance, key-bridge flow share) |
| M4 | Which pairs gain cross-hole pressure responses | M-B p 0.030, v15 p 0.067 | pairs test P2 | dropped (not robust) |
| M5 | Which individual links changed most | swap tests p 0.6–0.7 | v6 checks | dropped |
| M6 | Which stimulation enhanced connectivity most | Phase 3 attribution | p3-mb / p3-v15 results | forward hypothesis only, not a result |
| D1 | Network-scale log(D/D0) vs log D0 trend | — | — | dropped (Bernard, Dec 2026) |

Campaign facts used throughout: stimulations 8–15 Feb 2017; post pulse and single-hole tests 6–10 and 13–15 Mar; post cross-hole tests 7 Mar (one) and 15–16 Mar; changes measured are residual, 19–26 days and more after stimulation.

Decision 22 Dec 2026 (Bernard): F7 and F9 stay on the pre-registered 19 usable pairs (4 sources; always worded "19 pairs from 4 sources"). Sensitivity with all 22 determinable pairs, including the 3 shape-changed ones: T +0.32 (KR p 0.015, 22/22 up), D +0.51 (p 0.071, 20/22 up), S −0.19 (p 0.18); audit/cs_all22_sensitivity_20261222. F14 reworded (Bernard 22 Dec).

Input amendment 1 (22 Dec 2026, approved by Bernard; audit/AMEND_pre_records_20261222.md, tag inputs-amend1-20261222): pre records of PRP2-2 (wrong test; now SW_CRI_PRP22_2, 50 mL/min, same rate as post), INJ1-1 (start 61 s late) and PRP1-1 (not in the logs) recut from the continuous logs. Results side by side (frozen -> amended; tag amend1-xs-results-20261222): H1 tau 0.87 (n 41) -> 0.86 (n 46); H2 x1.46 [7 sources, sign-flip 0.008] -> x1.39 [8 sources, 0.004]; H3 rho -0.47 (p 0.005) -> -0.56 (p 0.001); H4 OR 1.10 not supported -> same; new vs lost (primary) 12 vs 2 -> 13 vs 1; H5 x1.15 -> x1.39, no shift (source p 0.10); H6 rho -0.34 -> -0.51, supported. CS preview without bootstrap (audit/inputs_amend1/cs_a1_quick.csv): only the 5 INJ1-1 pairs move (T within 0.02, D within 0.07); T +0.32 (p 0.009), D +0.52 (p 0.028), S -0.13 (p 0.38) on 19 pairs; 22-pair sensitivity T +0.32 (p 0.020), D +0.51 (p 0.071). Full CS run with bootstrap still to be completed. Which set becomes the main result: Bernard's decision.

Amendment 1 extension (approved 22 Dec 11:49; tags inputs-amend1-ext-s2-20261222, amend1-s2-results-20261222): S2b, S2c, S2d rerun on the amended FLD3 classes (3 sigma: 20 gained, 1 lost; was 19 and 2). S2c (responding paths carry more stimulation seismicity, source and distance controlled): SUPPORTED, p 3e-5 (unchanged). S2d (gained responses lie closer to the S1 stimulation intervals than to the S3 ones, within source): SUPPORTED, p 2e-5 (was 1.5e-4); median distance difference -2.35 m vs 0.0 m. S2b (gained responses prefer the most seismic paths, within source): UNDERPOWERED (power 0.49 < 0.5, p 0.40; was NOT SUPPORTED at power 0.52), so 'no detectable preference' can only be stated as an underpowered absence. Decision (Bernard 11:49): FLD3b not pursued; the claim reads 'added cross-hole pressure responses where the S1 zones were poorly connected'.

Local gain measure (Bernard 22 Dec 11:53): the equal-compliance pulse refit adopted 16 Dec (PR; S1 about +0.8 to +2.1 log, S3 +0.25, +0.29). Krietsch (2020) values (+1.9 to +3.3) are literature only.

Input amendment 2, revision 2 (22 Dec 2026, Bernard 13:34; tags inputs-amend2r2-20261222, amend2r2-results-20261222). Existing sources keep their pairs; new primary PRP2-1, SBH4-1; new secondary INJ2-1, INJ2-2, PRP3-2. Amendment 1 -> rev 2: FLD3 gate 23/23, classes of the 12 existing sources unchanged, gained 20 -> 22, lost 1 -> 2 (3 sigma). H1 tau 0.86 -> 0.87 (n 46 -> 49); H2 x1.39 -> x1.38 (sign-flip 0.004 -> 0.002, 9 sources); H3 rho -0.56 -> -0.59; H4 OR 1.10 -> 1.08, not supported; H5 x1.39 -> x1.45, no shift; H6 rho -0.51 -> -0.52, supported. S2b UNDERPOWERED (0.49) -> NOT SUPPORTED (power 0.51 just over 0.50, p 0.36); S2c supported (p 3e-5 -> 0.004); S2d supported (median distance difference -2.35 -> -2.28 m). CS preview (no bootstrap): the three new PRP2-1 pairs are not determinable under the CS rules; the other 36 rows are identical to amendment 1, so CS results are unchanged.

Decision 22 Dec 2026 16:31 (Bernard): input amendment 1 is the main input set for all field results (FLD3, XS, XS-2, S2b-S2d, CS). The frozen (pre-amendment) results and amendment 2 revision 2 are reported as sensitivities. Values to quote: see the amendment 1 paragraphs above (H1 tau 0.86, H2 x1.39, H3 rho -0.56, H4 OR 1.10 not supported, new vs lost 13 vs 1 (XS primary), FLD3 3 sigma 20 gained vs 1 lost, H5 x1.39 no shift, H6 rho -0.51 supported, S2b underpowered, S2c p 3e-5, S2d p 2e-5, CS T +0.32 p 0.009, D +0.52 p 0.028, S -0.13 p 0.38).

## Flow-path test (FP), 22 Dec 2026 (flowpath_prereg.md, tags flowpath-prereg-20261222 / flowpath-results-20261222)
Best networks (held-out whitened RMS <= 1.2: M-B 34, 36, 41; v15 35, 36), 7 sources, transient field-rate tests, time-integrated flow.
Pre-registered verdict: METRICS NOT DIAGNOSTIC. The positive control that closes the main flowing fracture by 2 log (PC2) keeps
O = 0.64-0.78 (median 0.67), above the 0.60 "moved" cut-off, so no reading on the states is made (same outcome as CH1e on INV1).
Descriptive: overlap O orders as G 0.99 ~ A 0.99 > B 0.92 ~ GE 0.91 > E1, E2 0.84 > PC1 0.85 > PC2 0.67.
Cross-hole (pre-registered rescoring, 18 networks): gain-matched local openings (G) reproduce the measured interval gains exactly but
give no cross-hole change (dlogT ~ +0.01 vs field +0.32; dlogD ~ 0 vs +0.52; t50 ratio ~ 1.0 vs 1.39), NOT CONSISTENT, robust in both
models. GE (gain-matched, extended along the zone) gives dlogT +0.11 / +0.15, dlogD +0.07 / +0.12 (M-B / v15), still NOT CONSISTENT,
with 6.5-7.5 shape-changed pairs (field 3 of 22).

## Bottleneck test (BN), 22 Dec 2026 (bottleneck_prereg.md, tags bottleneck-prereg-20261222 / bottleneck-results-20261222)
Best 5 networks; pair bottleneck = widest-path minimum log T through rock (boreholes excluded); states A, B, E1, E2, G, GE.
H1 (pairs whose bottleneck opens speed up more): NOT SUPPORTED. Median rho 0.06 (range -0.08 to 0.21; > 0 in 3 of 5). The model
speed-ups are near zero whether the bottleneck opens (dB > 0.1: median log t50 ratio -0.014) or not (-0.012). All 18: INCONCLUSIVE (median 0.14).
H2 (field-gained pairs had tighter pre-stimulation bottlenecks than both-responding pairs, within source, distance-adjusted):
INCONCLUSIVE. Median -0.33 log, but <= -0.3 in only 3 of 5 networks (-0.24, -0.34, -0.33, -0.33, -0.01); permutation p median 0.20.
Without the distance adjustment -0.49. All 18: NOT SUPPORTED (median -0.09).
Descriptive: bottlenecks of gained pairs lie closer to the S1 stimulation intervals (median 2.7 m vs 6.9 m for both-pairs, best 5) and
are opened more often by the local rules (A, G: 35 % vs 9 %), yet without a t50 speed-up in the models.

## Cross-hole response onset (ON), 22 Dec 2026 (onset_prereg.md, tags onset-prereg-20261222 / onset-results-20261222). Field data only.
Onset = first time the rate-normalised pressure exceeds 3 sigma (noisier epoch) for >= 60 s; amendment-1 records; FLD3 'both' pairs.
Verdict: EARLIER ONSET SUPPORTED. 53 pairs, 9 sources: median dlog t_on +0.19 (x1.55), Wilcoxon p 6e-6, source sign-flip p 0.002;
all 9 source means positive (INJ2-4 smallest, +0.05). Individually: 27 earlier, 21 unchanged, 5 later. 28 of the earlier-onset pairs
had an equal or smaller normalised amplitude (unambiguously faster diffusion), 15 a larger one. 1 pair immediate in both epochs dropped;
2 INJ1-1 pairs (to PRP1-2, PRP1-3) have no onset after (post-rate threshold not reached), excluded by the rule; counting them as
reaching it at t* (sensitivity): median +0.18, p 5e-5, sign-flip p 0.002.
t50 alongside: truncating at the boundary arrival (17 pairs) lowers the t50 change from +0.16 to +0.14 (median, both pairs); at INJ1-1
from +0.57 to +0.15 and at INJ2-4 from +0.29 to +0.14, so part of the t50 speed-up at those two sources comes from the late,
boundary-affected records. Gained pairs: post onset found in 14 of 20 (median 702 s).

## Boundary-free windows and calibration targets (TW), 22 Dec 2026 (windows_prereg.md, option A; tags windows-prereg-20261222 /
windows-results-20261222). Field data only.
Reading: GO for step 2. Of 62 responding pre-stimulation pairs, 42 have a usable window (onset to boundary arrival or record end,
>= 0.5 log) and 33 a Theis fit within the cut-offs (RMS 0.1 log on p, 0.2 on the derivative), from 8 sources, 11 involving an S1
interval, 7 held out (PRP observers). The boundary ends 12 of 13 INJ2-4 windows, none at INJ1-1 or INJ1-4. n-free fits within cut-offs: 37.
Descriptive: on the 25 pairs fitted within cut-offs in both epochs, Theis in the boundary-free windows gives dlogT +0.18 and dlogD +0.35
(median), same direction as curve shifting (+0.32 / +0.52), smaller.
Targets for step 2: out/windows/targets.csv (class for all pairs; onset; logT, logS where the fit counts).

## Framework v2, step D: baseline check (registered: baseline-prereg-20261224; results: baseline-results-20261224)
Conditioned models (160 m, closed edge, step-A scaling, no element multipliers), screened ensembles G1 (v16 upper bound, 13 networks)
and G0 (M-B, 9 networks). Ensemble medians against the bars fixed in baseline_prereg.md:

| Measure | Bar | G1 | G0 (M-B) |
|---|---|---|---|
| D1 onset RMS, all responding pairs (held-out) | ≤ 0.5 log | 0.59 (0.72) | 0.53 (0.55) |
| D2 field-silent pairs silent in the model, all (held-out) | ≥ 0.6 | 0.78 (0.90) | 0.82 (0.92) |
| D3 median Barker n, INJ1-1 / INJ1-4 / INJ2-4 | < 2 | 1.0 / 1.0 / 1.0 | 1.0 / 1.0 / 1.0 |
| D4 downward / upward-excess edge flags | ≤ 10 % | 0 % / 6.5 % | 0 % / 3.2 % |

Verdict (registered rule): G1 BASELINE NOT ADEQUATE (D1); G0 BASELINE NOT ADEQUATE (D1). G0 also fails the 40 % geometry test (9/24).
Descriptive (after the fact): about 2 responding pairs per network are silent in the model (1.0 log each); without them the onset RMS
is 0.57 (G1) and 0.52 (G0); G1 onsets are early (median residual -0.20 log, 69 % of pairs early), G0 unbiased; worst sources INJ1-1 and
PRP1-1. D3 is met only formally: 83 % (G1) and 80 % (G0) of accepted model fits sit at the lower bound n = 1, against 7/37 in the field
(median 1.29), so the model is more channelled than the field in the windows.

## Framework v2, step E: kinematic scenarios (registered: scenarios-prereg-20261224; results: scenarios-results-20261224)
Conditional on the mismatched baseline (step D). Six stimulations in field order, 46 um field-equivalent openings through the
Barton-Bandis state; ON-test onsets (common threshold). Medians [10-90 % range] over networks; field values in the header.

G1 (13 networks). Field: s1 +0.19, s2 0.136, s4 +0.43 (deciding); s3 +0.12, s6 -0.18 (reported).
| State | opened | s1 onset speed-up | s2 gained share | s4 INJ1-1 minus INJ2-4 | s3 | s6 | reproduces |
|---|---|---|---|---|---|---|---|
| K0 null | 0 m | 0.00 | 0.00 | 0.00 | 0.00 | -0.02 | no |
| K1 local | 29 m | -0.01 [-0.02, 0.00] | 0.00 | +0.02 [0.01, 0.06] | +0.03 | -0.01 | no |
| K2 seismic | 466 m | -0.04 [-0.14, 0.00] | 0.01 | +0.13 [-0.06, 0.62] CONSISTENT | +0.30 | +0.06 | no |
| K2rot | 362 m | -0.04 [-0.10, 0.00] | 0.00 | 0.00 [-0.07, 0.21] | +0.11 CONSISTENT | +0.07 | no |
| K3x linking | 44 m | -0.01 [-0.03, 0.00] | 0.00 | +0.06 [0.03, 0.34] | +0.07 CONSISTENT | 0.00 | no |
G0 (M-B, 9 networks): same pattern; s1 K2 -0.10 [-0.19, -0.02], K2rot -0.09; K2rot s4 CONSISTENT; no state reproduces.
Readings: every state is NOT CONSISTENT (model too small) on s1 and s2 in both geometries; no state reproduces the field change.
Paired against K0, the openings make onsets later (G1: K1 11/12 networks, K2 11/13, K2rot 12/13, sign-test p 0.003-0.02; K3x 10/13,
p 0.09). Storage change s6 positive in the model (+0.06 to +0.10 for K2-type), negative in the field (-0.18).
Independent check (pulse tests, interval log T gain): model gains 0.3-3.1 log per stimulated interval, field 0-3.3; median absolute
difference 0.76-0.94 log; the openings raise interval T by the right order of magnitude while the cross-hole onsets do not speed up.

## Slowdowns are rare (28 Dec 2026, DESCRIPTIVE; onset_robust_v1, fig_slowdown_prp1p2_v1)
Key field observation: after stimulation almost all cross-hole responses got faster or appeared; slower responses are rare.
- Only one slower response is solid: INJ2-4 -> PRP1-2 (onset 333 -> 993 s, dlog -0.47), later at all 12 threshold/hold settings
  (-0.42 to -0.49), identical in the repeat post tests of 13 and 16 Mar (992 vs 993 s), not explained by the 16 Mar leak (-0.40).
  The reverse PRP1-2 -> INJ2-4 (8 Mar) got faster (+0.18): reciprocity broken, so the state differed between 8 and 13-16 Mar.
- 4 of 53 later onsets are robust to all threshold settings (INJ2-4 -> PRP1-2, INJ2-1, PRP3-2; INJ2-5 -> INJ1-3); INJ2-4 -> INJ2-1
  does not repeat (501 vs 956 s), INJ2-4 -> PRP3-2 cannot be repeated (test too short).
- Only 1 of 77 responses was lost (INJ1-4 -> PRP3-1); 20 were gained.
- Model: opening alone can slow a response slightly by diverting flow and storage (INJ2-4 -> PRP1-2: -0.04 median, 4/9 networks); a
  drain at INJ2-2 or 3 m closure near PRP1-2/INJ2-1 gives at most -0.07 (xh_drain_closure_v2). Strong-connection test pre-registered
  (strongconn_prereg.md).
