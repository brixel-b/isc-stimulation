# Flow-path test (FP): pre-registration — 22 Dec 2026, APPROVED by Bernard 19:40-19:42 (best = held-out RMS <= 1.2; cut-offs on O 0.80 / 0.60 / 0.70; control cases, no random-placement null)

## Why
Today's flow-channel figures and metrics (fig_flow_channels_v3, fig_flow_channels_inj1p*_v1, out/flow_metrics_v1) cover one
network (M-B 36), three sources and steady flow. They illustrate; they are not evidence. This test asks the same question on the
best calibrated networks, with the field tests' own rates and durations, with controls showing the metrics can detect rerouting,
and with openings sized to the measured local gains.

## Question
In the best calibrated networks, when the openings reproduce the measured local gains (equal-compliance pulse refit, PR), do the
flowing paths stay in place (the field reading "same paths, faster") or move? And do those openings reproduce the cross-hole change?

## Variables (defined once)
- Source: interval where water is injected in a test. Here the 7 sources of CH1e that exist in both models:
  INJ1-1, INJ1-4, INJ2-4, INJ2-5, PRP1-1, PRP1-2, PRP1-3. Each at its field rate and duration (fw.src).
- Region: segments where the pre-stimulation test from that source reached >= 1 % of the source pressure change (as CH1e).
- V_f: time-integrated flow through fracture f during the test, inside the region: integral over time of the sum over its segments
  of |q| x segment length (= T |dp| per segment; as CH1e).
- w_f: V_f divided by the sum of V_f (share of the test's flow carried by fracture f).
- O (overlap): sum over f of min(w_f before, w_f after). O = 1: the flow uses the same fractures in the same proportions;
  O = 0: no fracture in common. Main path statistic.
- J90: overlap (shared / union) of the fractures carrying 90 % of the flow before and after.
- d_Q: channelling indicator (Maillot et al. 2016) on V_f: fraction of the region's fracture length that effectively carries flow.
- Gain: change of the model interval transmissivity, dlogT = 3 log10(b_after / b_before), with b the model interval aperture
  (iv_b, Phase 3 definition).
- Measured gains (PR, out/pr/intervals.csv, dlogT_refit): INJ1-1 +0.83 (HS2), INJ1-2 +1.06 (HS3), INJ1-3 +0.29 (HS5),
  INJ1-4 +0.25 (HS4), INJ1-5 +2.10 (HS8), INJ2-1 +1.48 (HS1).

## Networks ("best networks")
Admissibility in Phase 2 was a geometric rule (first 10 / 8 seeds with <= 2 fitted pairs lacking a response), not fit quality.
Fit quality is the held-out fit of each network's calibrated best set: whitened RMS on the 21 held-out pairs (1 = within noise).
- Primary ("best"): held-out whitened RMS <= 1.2: M-B 36 (0.91), 41 (0.99), 34 (1.17); v15 36 (0.81), 35 (1.05). 5 networks.
- Secondary: all 18 admissible networks (M-B 10, v15 8), to show the best subset is not special.
The threshold is fixed here, before any result.

## States (full sequence HS2 -> HS1, Phase 3 code paths, field-equivalent units; geometry and calibration unchanged)
- PRE: calibrated best set.
- A, B, E1 (46 um near located events), E2 (A + along-zone reach, lambda 5 m): as in the rescoring and extended-opening test.
- G (new, gain-matched local): rule A patch (1.5 m) per stimulation, increment set so that the stimulated interval's model gain
  equals the measured gain: db_h = iv_b_pre[h] (10^(dlogT_PR/3) - 1), stimulations in order, max of increments where patches
  overlap. Achieved gains are reported; G is usable if every stimulated interval is within 0.1 log of its target.
- GE (new, gain-matched extended): the E2 opening shape per stimulation (1 within 1.5 m, decaying as exp(-(d - 1.5)/5 m) along
  the zone), each stimulation's amplitude set, as in G, so that its interval reaches the measured gain (changed from the draft's
  single common factor before approval was tagged and before any run: one factor cannot match both the S1 and S3 gains).
- G and GE amplitudes: solved by bisection on the model interval aperture iv_b (harmonic cubic mean over the interval's sub-cells,
  Phase 3 definition), repeated in stimulation order for up to 6 sweeps because overlapping patches combine by their maximum.
- Positive controls (per source, from CH1e, applied to PRE and simulated at the pre rate): PC1 = +2 log T on high-pressure, low-flow fractures of the region (10 % of
  its length); PC2 = -2 log T on the fracture with the largest flow share. Both must change the paths.

## Flow
Main: transient test at field rate and duration, drained tunnel, time-integrated flow (as CH1e). Secondary (descriptive): steady
injection to the drained tunnel with today's metrics (Q ratio, d_Q, J90, invasion-percolation bottleneck T*, its position).

## Readings (fixed now)
Per network and state: O_net = median of O over the 7 sources. Over the 5 best networks:
- PATHS KEPT: median O_net >= 0.80 and O_net >= 0.70 in >= 4 of 5 networks.
- PATHS MOVED: median O_net < 0.60 and O_net < 0.70 in >= 4 of 5 networks.
- otherwise PARTLY MOVED.
- POWER OK if PC1 or PC2 reads PATHS MOVED. If not: METRICS NOT DIAGNOSTIC, no reading on the states (CH1e ended there on INV1).
The 0.80 / 0.60 / 0.70 cut-offs are a judgment (80 % of the flow on the same fractures = "same paths"), fixed before running.
Same readings reported for all 18 networks (counts scaled: >= 80 % of networks).

## Link to field observables
For G and GE, the cross-hole rescoring is run unchanged (rescore_prereg.md, all 18 networks): CS dlogT, dlogD, t50 ratio, number of
shape-changed pairs. Reading as before: CONSISTENT if the field value lies inside the 10-90 % network range; the 5 best
networks' values are reported beside it.
Interpretation grid (stated now):
- G kept + cross-hole CONSISTENT: local openings that match the measured gains explain "same paths, faster" in these networks.
- G kept + NOT CONSISTENT: local gains alone do not explain the cross-hole speed-up; something beyond the intervals changed.
- G moved: in these networks the measured local gains cannot be had without moving the paths; the field's "same paths" then
  constrains where and how the rock opened.

## Not blind, and limits
Field values are known; E2's reach came from v9. Results describe the model families, not the rock. No parameter, rule or
network is changed after this registration. Post hoc analyses are labelled descriptive.

## Cost, outputs, procedure
About 1 s per transient test; ~70 tests per network and model; ~30-40 min in total on 2 cores, plus ~10 min of rescoring.
New scripts only (flowpath_sim.py, flowpath_analyse.py). Outputs out/flowpath/, frozen (chattr +i, SHA-256 manifest).
Tags flowpath-prereg-DATE after approval and before running; flowpath-results-DATE after.
