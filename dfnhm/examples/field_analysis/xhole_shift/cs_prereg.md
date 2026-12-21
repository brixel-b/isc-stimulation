# CS: before/after changes in T, S, D by curve shifting (APPROVED, 21 Dec 2026)

Status: APPROVED by Bernard 21 Dec 2026 13:59 ("yes"), unchanged from the draft; nothing computed before the tag `cs-prereg-20261221`; results tag
`cs-results-<date>`. The 36 pairs, the v12 fits, XR and the t50 comparison have been seen, so the analysis is post hoc in that sense;
this plan fixes every choice before any shift is estimated.

## Why
Neither Theis fit set gives a defensible change: the v12 values cannot be reproduced and the XR common windows bias toward no change
and drop INJ1-1 (xr_gate_report.md, fig_t50_vs_tc_v1). For any response of the form dp/Q = (1/T) f(t D / r^2) - Theis, leaky,
bounded or any flow dimension - a change in T shifts the log-log curve vertically and a change in D shifts it in time, while the shape f
is kept if the flow geometry is unchanged. CS estimates the two shifts directly, uses the whole record including boundary or leakage
effects, and needs no common time window.

## Assumptions (to state in the paper)
- Flow geometry around each pair unchanged (same as the models: geometry fixed, apertures widened). Where it is not, the curves do not
  superimpose; the misfit is reported as a result (shape change), not hidden.
- Linear response in rate (records divided by Q). INJ1-1 rate 50 -> 200 mL/min is tested as a sensitivity.
- Distance r is the same before and after, so shifts translate directly into changes of T and D.

## Data and processing (as XR)
36 pairs of data/cri_paired_D_v12.csv; raw 1 Hz records (isc_in/src/data/{pre,post}_cri/.../01_raw files), used as recorded; divided by
Qpre, Qpost; noise sigma and step q as FLD3; log bins 10 per decade, median per bin, >= 3 samples; Bourdet derivative L = 0.2.
Usable part of a record: bins with t >= 10 s and dp > 5 sigma + q from the first of three consecutive such bins to the record end.
Derivative points used where the derivative is > 0 and above 5 sigma + q.

## Estimator
For a trial time shift a = dlog10 D and vertical shift c = dlog10 T, the post curve is compared with the pre curve read at shifted time:
  log10 (dp/Q)_post(t) = log10 (dp/Q)_pre(t * 10^a) - c, and the same for the derivative,
with the pre curve interpolated linearly in log-log. Residuals are taken over post bins whose shifted time falls inside the pre usable
part. For each a on a grid from -2 to +2 in steps of 0.005, c is the mean of all residuals (closed form); the misfit is their RMS. The
estimate is the a with the smallest misfit and its c. dlog10 S = c - a.
- Determinable: overlap after shifting >= 0.5 log cycle and >= 6 bins of dp. Otherwise NOT DETERMINABLE (listed with the reason).
- Ambiguous: another a more than 0.5 log cycle away gives a misfit within 10 % of the minimum -> AMBIGUOUS (not used in tests).
- Shape: misfit <= 0.05 log10 SAME SHAPE; 0.05-0.10 SIMILAR; > 0.10 SHAPE CHANGED. Usable for the tests: SAME or SIMILAR.
- Uncertainty: residual block bootstrap of each 1 Hz record (300-sample blocks, 500 draws, seed 20261221), whole estimator repeated,
  percentile 95 % intervals of a, c and c - a.

## Implementation check (before any field record is shifted)
Synthetic Theis curves (r 5 and 10 m, tc 300 and 3000 s, 1 Hz, record 3e4 s) and the same with a constant-head boundary (image well at
2r), with Gaussian noise at the median field sigma: shifted by known dlog T in {-0.3, 0, +0.5} and dlog D in {-0.5, 0, +0.7}. Pass if
every recovered dlog T and dlog D is within 0.05 log10 of the truth and every synthetic pair is SAME SHAPE. If not, stop and report.

## Statistics (as XST and XR)
On usable pairs: d = dlog10 T, dlog10 S, dlog10 D; mixed model d ~ 1 + (1 | source), REML, Kenward-Roger; Wilcoxon signed-rank with
Hodges-Lehmann; source-level sign-flip (exact); Holm across T and S.
Readings: T (or S) CHANGE SUPPORTED if the Holm-adjusted mixed-model p < 0.05, otherwise NOT ESTABLISHED. D reported with its
mixed-model p and as supporting. SHAPE: number and list of SHAPE CHANGED pairs, by source (descriptive; read with the rerouting question).

## Sensitivities (reported beside the main result; no reading attached)
- S1: without INJ1-1 (rate changed between campaigns).
- S2: dp only (no derivative in the misfit).
- S3: SAME SHAPE pairs only.

## Cross-checks (descriptive)
- Plateau ratio: where both records show a derivative plateau (>= 0.5 log cycle with the derivative within +-10 %), dlog T from the
  plateau levels.
- Peak-time ratio: where both records show a derivative peak followed by a decline below 0.8 of it, dlog D = -dlog (peak time).
- Model-free XS: Spearman between CS dlog D and XS dlog D_a (t50), and between CS dlog T and minus the XS amplitude change dlog s.
- XR and v12: CS changes beside the XR and v12 changes on the shared pairs.

## Outputs
out/cs/{pairs.csv, boot/, result.json, table.csv, run.log}; check figure fig_cs_overlay36_v1 (each pair: pre curve, post curve, and post
shifted back onto pre, with derivative; shifts and shape class written); summary figure fig_cs_changes_v1 (dlog T, dlog S, dlog D per pair
by source, with model estimates). Frozen (chattr +i, SHA-256 manifest).

## Not done here
No manual choices of windows or shifts; no model fitting; no change to the DFN models (rescoring is a separate step).

## Amendment 1 (21 Dec 2026, approved by Bernard 14:02, before any field record is shifted)
The implementation check failed (32/36) only where the overlap at the true shift was 0.29-0.59 log cycle (cs_check_report.md).
Determinable now requires an overlap after shifting of >= 1.0 log cycle (was 0.5) and >= 6 bins. The check is rerun on the same 36
synthetic cases and passes if every determinable case is within 0.05 log10 in T and D with SAME SHAPE and every case declared not
determinable has a true overlap < 1.0 log cycle. Everything else is unchanged.

## Amendment 2 (21 Dec 2026, approved by Bernard 14:05, before any field record is shifted)
The rerun check failed (26/28) because the overlap restriction on the search grid pushed two estimates to the nearest admissible shift
(cs_check_report.md). New rule, found after seeing the check results (stated as such): the misfit is computed for every shift with
>= 6 overlapping bins; the estimate is the shift with the smallest misfit; the pair is NOT DETERMINABLE if the overlap at that shift is
< 1.0 log cycle. The check is redefined as: every synthetic case declared determinable is within 0.05 log10 in T and D with SAME SHAPE
(no wrong estimate); cases may be not determinable. Everything else is unchanged.
