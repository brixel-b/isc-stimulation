# Code audit, second pass: inputs and comparison scripts before the G/GK9o re-run (29 Dec 2026)

Auditor: Claude (independent subagent), working only in `/home/claude/audit_clone_20261228` (HEAD `99484164`).
- Everything new is under `audit/code_audit2_20261229/` (`scripts/`, `out/`, `logs/`).
- All runs used `python3 -I -B`; `git status` shows no change outside the audit folders.
- Nothing was fetched, committed or pushed.

Severity scale (same as pass 1):
- **Critical**: the result is wrong relative to its stated definition.
- **Major**: results could be materially affected.
- **Minor**: robustness or clarity.

The pass prioritised breadth. For each item, the depth of the check is stated.

## Summary (ranked)

| # | Severity | Finding | Item |
|---|---|---|---|
| CR1 | **Critical** | The strongconn channel levels b_c (60–400 µm) were applied in **model (shifted) aperture units**, i.e. 6–40 µm field-equivalent. The pre-registration compares them with the field-equivalent 46 µm bridge opening, which is 460 µm in the model. The strongest level (400 µm) is weaker than one bridge opening and below the channels' own median GK9o aperture (353–510 µm). The registered verdict "NOT SUPPORTED, under-calibrated in 8 of 9 networks" follows from this. | 5 |
| MA1 | Major | In four intervals, 45–93 % of the gain of record is a change in measured compliance × volume (Vs·Ceff), not in pulse decay time. Ceff rose ×3–13 between January and March, while post pulses were 5–40× smaller. On the time constant alone, the S3 gains would be 0.08 and 0.32 instead of 1.06 and 0.85. There are also two Vs inconsistencies, 4 post tests not in the audited test table, and poorly constrained tests inside the "all" selection. | 1 |
| MA2 | Major | The pre′ baseline is not conditioned to the measured pre-stimulation interval T. Closing sealed fractures removes their share of the conditioned T0: 48 of 153 interval cases are > 0.1 log low, by up to −0.70 log. G1 is exact. | 3 |
| MA3 | Major | The G targets mix two pre baselines. The model interval is conditioned on the JGR pre T, but the target gain is taken from the refit, whose pre value differs. For inj1p2 the implied post-stimulation model T is **+1.04 log** above the refit post T (≤ 0.17 log elsewhere). | 1, 3 |
| MA4 | Major | Barton-Bandis is applied to *shifted* apertures (×10^(shift/3) = ×10). Compliance, and therefore storage, is ×2.4–16 relative to field-unit apertures. The storage gain from a 46 µm opening is roughly halved (for example 0.50 → 0.28 log). Storage levels and ΔS signatures depend on the calibrated shift. | 3, 4 |
| MA5 | Major | xh_mean_v2 steady heads are solver failures, not cluster artefacts. `flow.solve` returns out-of-range heads (|Δh| up to 5.2 × the source head) at 8,090–9,814 of 75,636 live nodes. v2 masks them as NaN, which hides the failure, and L_h1 is under-estimated by 11–12 %. This makes pass-1 M2 worse. | 5 |
| mi1–mi7 | Minor | R_INT is 0.5 m, not 2 m; the onset 20 s clamp is not applied model-side; a log ratio is taken against a 1e-40 baseline (231); T_SEALED is not shifted; T-range widths are not comparable pre vs post; and others. | 1–5 |
| – | none | Regression-to-the-mean test: the code implements the registration and the amendment exactly. | 6 |

The following were checked and found **correct**:
- the CBP/Neuzil pulse solution (verified independently to ≤ 3e-5);
- T = rc²/t0 and the units of rc²;
- the rate conversion (Q = q·MLMIN/H, with FAC = 1, H = 20 m, MLMIN = 1.667e-8);
- dp conversion from Pa to kPa;
- model `process`/`fit`, which are identical copies of the field ones;
- the Theis T and S conversion;
- field windows and t* (constant per source);
- pair naming, the sign conventions of all changes, the drain implementation and the 3 m closure radius.

---

## 1. Pulse-test refits and the gains of record

**What I checked**
- `fit_pre_pt_v1.py` (all lines), `fit_post_pt_all_v4.py` (diff against the pre script), `gains_prepost_v1.py`, `pre_volume_check_v1.py`, `post_volume_check_v1.py`.
- Outputs: `out/pre_pt_v1.csv`, `out/post_pt_all_v4.csv`, `out/gains_prepost_v1.csv/.json`, the volume-check CSVs.
- Inputs: `isc_in/src/data/post_pt_mar2017/prehs_permanent_setup_pt_overview_check.xlsx` and `posths_pt_summary.txt`.
- I did not run `fit_unstim_pt_v1` (read only).

**What I ran**
- `python3 -I -B scripts/cbp_check.py`: independent Stehfest inversion of the Laplace-domain slug/pulse solution, h̄ = K0(x)/(pK0(x) + 2√(pα)K1(x)) with x = √(pα).
- `python3 -I -B scripts/gain_decomposition.py out/gain_decomposition.json`.

**Results that are correct**
- The `cbp()` used by both fits matches the independent solution to ≤ 3.1e-5 for α from 1e-10 to 10. For example H(t0) = 0.8401, 0.5729 and 0.0712 at α = 1e-10, 1e-3 and 10.
- The time variable is t/t0 with t0 = rc²/T. rc² = Vs·Ceff·ρg/π has units m³ · Pa⁻¹ · Pa m⁻¹ = m². T = rc²/t0 is in m²/s.
- Ceff is V/(Vw·dp) in 1/Pa in both campaigns. Checks: pre c_obs2 = v_in_2/(v_w·dp) (2.94e-9 recomputed for PT_INJ11_1), and post Ceff = `c_obs` in the summary. The post `c_obs2` is V/dp in m³/Pa; it equals c_obs·v_w for all three inj1p1, inj1p3 and inj1p4 tests, and it is correctly *not* used.
- The T-range rule (profile SSE ≤ 2 × minimum over ±2 log t0, ends interpolated) is implemented as documented.

**MA1 (major): the gains of record are largely compliance changes.** log T = log(Vs·Ceff·ρg/π) − log t0, so G = Δlog(Vs·Ceff) − Δlog t0. From `out/gain_decomposition.json`:

| Interval | G (record) | Δlog(Vs·Ceff) | −Δlog t0 | Ceff pre → post (1/Pa) | dp0 pre → post (kPa) |
|---|---|---|---|---|---|
| inj1p1 (S1) | 1.006 | 0.629 | 0.377 | 2.0–2.9e-9 → 5.3e-9–1.6e-8 | 211–408 → 21–29 |
| inj1p2 (S1) | 2.578 | 0.534 | 2.044 | 1.0–1.3e-9 → 1.1–6.9e-9 | 424–563 → 47–261 |
| inj1p3 (S3) | 1.065 | **0.987** | 0.078 | 2.1–3.2e-9 → 2.5–4.0e-8 | 84–383 → 7–39 |
| inj1p4 (S3) | 0.850 | 0.531 | 0.319 | 1.3–1.5e-8 → 2.6–9.7e-8 | 252–386 → 8–16 |
| inj1p5 (S1) | 2.415 | 0.046 | 2.369 | 1.4e-9 → 1.1–2.2e-9 | 126–507 → 77–475 |
| inj2p1 (S1) | 1.373 | 0.613 | 0.761 | 0.6–0.9e-9 → 1.0–6.1e-9 | 83–242 → 10–102 |

- **What a fixed Vs·Ceff would give.** With Vs·Ceff unchanged between campaigns, the gains would be 0.38, 2.04, 0.08, 0.32, 2.37 and 0.76.
  - The S3 gains of record (1.06, 0.85) come almost entirely from the measured compliance rising ×12 and ×4.
  - The slope of G on log T0 survives (−0.49 → −0.59), but the levels and the S1/S3 contrast do not.
- **Why this matters.** In the post tests, the post summary gives c_obs/c_w ≈ 53–206. Very small pulses with large apparent compliance are what packer or system compliance, or leakage during injection, would produce. A test-system change is not a formation T change.
- **Wording to correct.** gains_prepost_v1 says pre and post are "analysed identically". That is true of the model, but the compliance inputs differ ×3–13 for the same intervals.
- **Interval volume Vs differs between campaigns for the same packed interval.** inj1p2 is 0.0305 → 0.0452 m³ (+0.17 log on G). inj1p3 is 0.0606 → 0.0452 m³ (−0.13 log). The pre inj1p2 value equals the inj1p4 and inj2p2 values, which suggests a copied cell.
- **Provenance.** 4 of the 21 post tests have no match in the audited post test table (|dP| < 1 kPa): pt_inj1p1_a, pt_inj1p1_o, pt_inj1p3_a and pt_inj1p5_e. inj1p1 post is the mean of a (−5.10), b (−4.81) and o (−6.26).
- **The "all" selection (used for the G targets) keeps poorly constrained tests.**
  - post pt_inj2p1_d (logT −8.41) is both at the search edge and at the α bound. Without it, the inj2p1 G is 1.79 instead of 1.37.
  - post pt_inj1p2_c and pre pt_inj1p2_2 are at the search edge. The pre inj1p2 range spans −10.9 to −8.0.
  - In post inj1p1 a and b, 84–89 % of the pulse has decayed by the first sample (1 s), and t0 is 0.22 s.
- **Fix.** Before pre-registering the G re-run:
  - decide the compliance treatment: equal compliance (as the PR refit adopted 16 Dec), per-test measured compliance, or both as bounds;
  - reconcile Vs per interval;
  - document the 4 unmatched tests;
  - use the "good" selection or an explicit exclusion rule.

**mi1 (minor).** The pre fits use up to 300 log-resampled points, while the post fits use all points or 29. The 2×-SSE range therefore has a different meaning in the two campaigns, and the widths (and hence se0/se1, which also feed the regression-to-the-mean test) are not comparable.

## 2. Model features against field features

**What I checked**
- `p2n_core.py` (all: `setup_env`, `Model`, `features`, residuals), `windows_lib.py` against `windows.py` (field side, l. 1–75), and `onset/onset.py` against `scen_v26.on_onset`.
- The rate chain `inv1_core.configure` (RATE_FAC = 20/H) → `proto_domain` (FAC, MLMIN) → `concept_campaign.H` (mech height).

**What I ran**
- `scripts/units_check.py`. It reports RATE_FAC 1.0, PD.FAC 1.0, cc.H = mech height = CAL H = 20 m, and MLMIN 1.667e-8.
- Q for 50 mL/min = 4.1667e-8 m³/s per m = q·MLMIN/H, which is correct.
- `Model.q` equals the field Qpre.

**Results that are correct**
- Model dp is Pa/1e3, so kPa. It is normalised by the field rate in mL/min, as the field records are.
- `process` and `fit` are byte-identical copies of the field functions: 60 s median, 10 s baseline, 3σ/Q threshold with a 60 s hold, 20 bins per decade, Bourdet with L = 0.2, 30 % drop rule, Theis via `derivfit.fit_curve`.
- The Theis conversion T = QM3/(4π·C·1000/9810) and S = 4T·tc/r² is the same on both sides, using the same field r (3D midpoints).
- Model fits use the field windows (documented deviation) with the same acceptance thresholds (rms_p ≤ 0.1, rms_d ≤ 0.2).
- t* is constant per source in `fld3_a1/pairs.csv` (0 of 204 pairs below the source maximum), so the model's source-level t* equals the field's pair t*.
- The ON-test onset copy matches onset.py (θ = 3·max(σ/Q) over both epochs, pair t*).

**mi2 (minor).** The field onset change clamps onsets to ≥ 20 s (`max(a, IMM)`) when only one onset is ≤ 20 s. `xh_transient_v1/v2` does not clamp. This affects 7 of 745 model pair-network values, by 0.10 log at the median and 0.12 at most. *Fix:* apply the same clamp.

## 3. Interval conditioning and the step-A shift

**What I checked**
- `sitesec_v15.py` l. 20–95 (T0_IV from `data/aperture_all_intervals.csv`, M14_SHIFT, IV_COND, T_SEALED), l. 232–263 (conditioning, ivcell, IV_NEAREST, bb_invert) and l. 323–326 (interval_T).
- `inv1_core.configure`, the effective environment, and `mechanics.barton_bandis`.

**What I ran**
- `scripts/scen_v26_audit_iv.py` with DRY=1 on all 9 networks: interval_T of G1 and of pre′ against the shifted target T0·10³. Output in `out/iv/`.
- A Barton-Bandis comparison of field-unit and shifted apertures (command and numbers below).

**Results**
- **Effective settings.** R_INT = **0.5 m**: v9 `network_env` overrides sitesec's default of 2.0 and inv1_core's R_INT. IV_NEAREST = 1, IV_COND = shifted, SEALED_IMP = 0 and M14_SHIFT = 3.0.
- **Units of T0.** `T0_IV = 10^(logk0 − dk)` is a transmissivity in m²/s; dk = −(log ρg/μ + log L) per interval. It reproduces the JGR pre values (inj1p1 −6.387, …).
- **G1 is conditioned exactly:** max |log(interval_T / (T0·10³))| = 0.000 over 153 interval cases.
- **The shift is applied consistently** to conditioned T (×10³), to generated T (`lt + M14_SHIFT`) and to the opening (`inc_m` = 46e-6 × 10 = 4.6e-4 m, recorded in r27.json).

**MA2 (major).**
- *Cause.* Conditioning gives each fracture crossing an interval T0/n_frac. scen_v14+ then closes all sealed sub-cells (`seal_sub`), including the interval cells of sealed fractures.
- *Effect.* The pre′ interval T falls below the measured pre T in **48 of 153** interval cases by more than 0.1 log. Examples: 218 inj2p3 −0.70, 199 prp1p1 −0.60, 59 inj2p2 −0.48. In network 27: prp1p1 −0.30, prp1p3 −0.22, inj1p4 −0.12, inj1p1 −0.10.
- *Consequence.* pre′, the baseline for every G, K9o and GK9o change, is no longer conditioned on the field data at those intervals. This also drives C1 (pass 1).
- *Fix.* Renormalise the conditioning over the non-sealed fractures in pre′, or keep the interval cells open.

**MA3 (major).**
- The model's pre interval T comes from the JGR values (`aperture_all_intervals.csv`). The v26 targets are refit gains, G = logT1_refit − logT0_refit.
- The refit pre values differ from the conditioning: inj1p2 is −9.98 against −8.94.
- The implied post model T (conditioning + G) therefore exceeds the refit post T by 0.01, **1.04**, 0.13, 0.16, 0.04 and 0.17 log (inj1p1 to inj2p1).
- *Fix.* Condition pre on the refit values, or define the target as the absolute post T.

**MA4 (major).** Barton-Bandis closure dv = V_m σ/(K_ni V_m + σ) with V_m = 0.9 b₀ is nonlinear in b₀. It is applied to apertures that have been scaled ×10 by the calibrated shift. With K_ni = 20 GPa:

| σ′ | field b | compliance, shifted / field | Δlog compliance from a 46 µm opening: field → shifted |
|---|---|---|---|
| 2 MPa | 5 µm | ×8.8 | 0.95 → 0.52 |
| 2 MPa | 20 µm | ×5.0 | 0.42 → 0.18 |
| 5 MPa | 20 µm | ×7.3 | 0.50 → 0.28 |
| 10 MPa | 5 µm | ×16 | 1.22 → 0.83 |
| 10 MPa | 100 µm | ×5.0 | 0.14 → 0.07 |

Hydraulic apertures are unchanged, because b → b₀ → b is exact. Fracture storage and the storage response to opening, however, depend on the shift, which is a 2D/scale calibration constant with no mechanical meaning. This bears on every ΔS signature.
*Fix.* Evaluate Barton-Bandis on field-equivalent apertures (b/10^(shift/3)), then rescale the aperture only. Alternatively, report ΔS as shift-dependent.

**mi3 (minor).**
- `T_SEALED = 1e-15` is not shifted, so it is about 1e-18 field-equivalent; scen_v26 uses the same value. This is negligible.
- The comment at sitesec_v15 l. 237 and inv1_core cite R_INT = 2 m, but the runs use 0.5 m.

## 4. K9o restored apertures and the GK9o combination

**What I checked** scen_v26 l. 188–191 (pre′ sealing), l. 224 and l. 306 (INC6), l. 318 (GK9o) and l. 259–271 (props). The same blocks in v18, v25 and v27 were checked by diff.

**Results**
- A reactivated sealed cell gets b0n + (b0_orig − b0n + inc_m) = **b0_orig + 4.6e-4 m (model)**: its G1 generated in-situ aperture plus the 46 µm field-equivalent opening. Storage is recomputed through Barton-Bandis, as the docstring says.
- G increments are added to the same b0n, in the same unit (metres of model aperture).
- `np.maximum` of the two increments is therefore dimensionally consistent. Per cell it means "the larger of the two openings", not their sum, which is documented.
- On sealed interval cells K9o always dominates: about 4.6e-4 m against the G amplitude of about 1e-7 m (C1).

**Findings.** No new error beyond C1 and MA4. One modelling point should be stated: on an overlapping cell the combined state is not "G plus bridges", and the realised GK9o gains overshoot the targets (pass 1: +0.12 to +0.32 log in network 27).

## 5. Model–field comparison scripts

**What I checked**
- `xh_transient_v1/v2.py` (all; v1 and v2 differ only in sources and output folder), `xh_drain_closure_v2.py` (all), `strongconn_v1.py` with `strongconn_summary_v1.py` and `strongconn_prereg.md`, and `xh_mean_v2.py` (all).
- I read the outputs in `out/strongconn_v1/`.

**What I ran**
- `scripts/xhmean_steady_check.py` (network 27; 3 sources × pre′ and GK9o; the xh_mean_v2 steady radial set-up against a scaled and refined reference solve), output `out/xhmean_steady_check.json`.

**Results that are correct**
- Pair keys are lowercase `src>obs` on both sides.
- dT, dS = post − pre and onset = log(t_pre/t_post) (positive = earlier) on both sides.
- Theis acceptance is the same on both sides. `astype(bool)` on NaN does no harm, because of the finite-logT filter.
- Drain: `outer_nodes` is patched to include INJ2-2, which `LinearTransient` holds at dp = 0. The drain flow is −A[D]·p, which has the correct sign. The class patch is restored.
- Closure: non-borehole segments with midpoint ≤ 3 m from PRP1-2 or INJ2-1 have T reduced by 1 log, as registered.

**CR1 (critical): strongconn_v1 levels are in the wrong unit.**
- l. 44 applies `bn = max(bG, b_c·1e-6)` to model apertures.
- Model apertures are 10× field-equivalent: `inc_model_m` = 4.6e-4 for the "46 µm" opening.
- The channel's GK9o apertures are min 27–64 µm, median 353–510 µm and max 1.7–2.2 mm (model units, labelled "µm" in the outputs).
- The levels 60–400 µm are therefore 6–40 µm field-equivalent. Even c400 only lifts the path minimum to below one bridge opening (460 µm).
- The registered calibration (mean dp rise at INJ1-1/INJ1-2 of +1.15) was "not reached" in 8 of 9 networks: rises at c400 were 0.15–0.79. That led to the registered verdict **NOT SUPPORTED (under-calibrated)**.
- The pre-registration itself compares the levels with "GK9o bridge opening is 46 µm", i.e. field-equivalent units.
- *Fix.* State the unit and re-run as an amendment with levels in field-equivalent µm (×10 in the model). Until then, label the 28 Dec verdict as invalid for the stated test. If model units were intended, the pre-registration text and the plausibility check are mislabelled instead.

**mi4 (minor).**
- In network 231, pre′ INJ2-4 is disconnected from INJ1-1 and INJ1-2 (dp/q at 1200 s ≈ 6e-41). The calibration rise is therefore 37.9 log and is flagged "reached".
- It drops out of the primary statistic only because the pre′ onset is infinite.
- *Fix.* Treat baselines below a floor (e.g. < 1e-6 of the field θ) as "no response".

**MA5 (major): xh_mean_v2 steady heads.** These are the radial solves of `backbone.steady_field`, which uses `flow.solve`.

| State, source | Nodes with |Δh| > 0.01 (of 75,636 live) | max |Δh| | L_h1, solve vs reference (m) | L_h10, solve vs reference (m) |
|---|---|---|---|---|
| pre′, inj1p4 | 8,574 | 5.12 | 9,832 vs 11,096 | 7,001 vs 6,951 |
| pre′, inj2p4 | 9,814 | 5.23 | 10,102 vs 11,404 | 9,353 vs 9,359 |
| GK9o, inj1p1 | 8,577 | 1.12 | 10,109 vs 11,386 | 9,363 vs 9,336 |

- *Problem.* Heads outside [0, 1] are impossible: they violate the maximum principle. The docstring attributes v1's negative heads to "nodes outside the source-connected cluster", but they are ill-conditioned solves on live nodes. v2's NaN mask removes about 11 % of live nodes from the head maps and under-estimates L_h1 by 11–12 %. L_h10 and the flux-based metrics are within 1 %, consistent with pass 1.
- *Fix.* The pass-1 M2 fix (scaling plus refinement) and `steady_qc` gating, then re-run xh_mean.

## 6. Regression-to-the-mean test (`rtm_v1.py`, `rtm_v2.py`, `rtm_prereg.md`, `rtm_amend1.md`)

**What I checked** Line by line against the registration:
- the shrunken x_true;
- error variances (k·se)² + f²;
- G_sim = G_true + e1 − e0;
- the OLS slope, one-sided p, N = 100,000 and seed 20261227;
- the k and f grids, bisection for f* (0–2, tolerance 0.01, report the upper bound), β_c and the category rules;
- for the amendment: the inputs come from gains_prepost_v1 "all" and b_obs is recomputed.

**Result.** The implementation matches exactly, and the β_c algebra is correct. The registered category "artefact cannot be excluded" holds: p(1, 0) = 0.0112 ≥ 0.01, with Monte Carlo s.e. about 3e-4, and f* = 0.39. **No error found.**

**Caveat.** The inputs of the amended test inherit MA1. A compliance change correlated with T is a systematic error that the registered null explicitly does not cover. With Vs·Ceff held fixed the slope is −0.59, so the trend itself is not a compliance artefact; the levels are.

---

## Bearing on the G/GK9o re-run pre-registration

These need decisions before it is written:
1. **Compliance treatment and the gain inputs (MA1).** Choose the compliance treatment, the test selection and Vs. These decide whether the S3 targets are about 0.1–0.3 or about 0.9–1.1 log.
2. **Conditioning and the pre′ baseline (MA2, MA3).** Use one pre baseline for both conditioning and targets, and renormalise pre′ at the intervals.
3. **Storage (MA4).** Either evaluate Barton-Bandis on field-equivalent apertures, or report every storage result as dependent on the shift.
4. **Gain measure (C1, pass 1).** Use the parallel-sum interval_T as the gain measure.
5. **Steady solver (pass-1 M2 / MA5).** Fix it and gate on `steady_qc` before any steady-head output.
6. **strongconn (CR1).** Re-run it with levels in stated units, as an amendment.
