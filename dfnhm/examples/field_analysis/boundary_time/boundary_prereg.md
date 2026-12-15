# Pre-registration: tunnel-boundary arrival time before and after stimulation (field data only)

Draft 15 Dec 2026, 13:10. Written before any boundary time was computed (only record lengths were inspected).
Status: APPROVED by Bernard 15 Dec 2026 13:45 ("ok"). Tag `boundary-prereg-20261215` on approval; results tag `boundary-results-20261215`.

## 1. Question
Does the drained-tunnel boundary appear earlier in the cross-hole responses after stimulation? If it does, that is
evidence of higher diffusivity or better connection to the tunnel, independent of the windowed Theis fit
(boundary time scales as t_b ~ L^2 / D).

## 2. Data
- Binned pressure and Bourdet derivative per pair and campaign as stored in `data/rawcri_v12/v12_diag.pkl` (`tb`, `pb`, `td`, `d`).
  The stored derivative smoothing is used unchanged. Pre and post records have the same length.
- Primary set: INJ2-4 pairs (62 h records, same rate pre and post), usable pairs as flagged in `cri_paired_D_v12.csv`.
- Reported separately, not in the primary set:
  - INJ1-1 pairs (28 h records; retested at 4x the rate, 50 -> 200 mL/min, so pressure-dependent apertures could bias post);
  - INJ1-4 pairs (3.2 h records), included only where the rule below finds a boundary in both campaigns.
- Pairs from the 0.2-0.3 h tests are excluded (too short for a tunnel boundary).

## 3. Rule for t_b (identical for pre and post)
- **Primary, model-free:** t_b = time of the maximum of the derivative after the start of the Theis window ts.
  A boundary is only accepted if the derivative falls by at least 30 % (0.155 log) below that maximum later in the record.
  Otherwise the pair-campaign is censored (t_b > record end).
- **Secondary, fit-based:** t_b = first time after the common Theis window at which the derivative stays more than 20 %
  (0.1 log) below the derivative of the Theis curve fitted over the common window (refit of 15 Dec, `out/field_window_check`)
  for 3 consecutive bins.
- Per pair: dlog t_b = log10(t_b,pre / t_b,post). A positive value means the boundary arrived earlier after stimulation.
  Pairs censored in both campaigns are dropped. Pairs censored in one campaign only are listed and counted by sign:
  censored post and found pre means later after stimulation.

## 4. Reading (primary rule, primary set)
- **Earlier boundary SUPPORTED** if the median dlog t_b >= 0.15 (x1.4) and >= 70 % of pairs have dlog t_b > 0.
- **NOT SUPPORTED** if the median is <= 0 or fewer than 50 % of pairs are positive.
- Otherwise **WEAK**.
- Consistency with the Theis result (+0.32 with common windows): reported as the difference of medians, no verdict.
  Agreement is not expected to be exact, because t_b mixes D with the distance to the tunnel along the connected path.
- At least 6 pairs with a boundary in both campaigns are needed for a verdict. Otherwise the result is descriptive only.

## 5. Caveats (stated in advance)
- The derivative maximum can also come from boundaries other than the tunnel, or from leakage or storage effects.
  The tunnel is the only drained boundary in the domain, but this is an interpretation.
- Analyst-picked window ends (INJ2-4 9.3 -> 5.2 h; INJ1-1 29.1 -> 5.9 h) motivated this check. They are not used by the rule.

## 6. Outputs
`field_analysis/boundary_time/boundary_time.py` -> `out/field_boundary/{pairs.csv, summary.json}`, plus one figure of the derivatives
with t_b marked. Never overwritten, chattr +i, SHA-256 manifest.
