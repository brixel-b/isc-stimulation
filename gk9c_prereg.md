# Pre-registration DRAFT: G and GK9o re-run with corrected gain matching (gk9c)

Written 29 Dec 2026, before any run. Status: DRAFT, not approved. It will be finalised only after the second audit pass
(audit/code_audit2_20261229) reports, so that any further fix enters before the tag. Approval by Bernard, then tag
`gk9c-prereg-<date>` (made by Bernard on his laptop) before running.

## Why
The code audit of 28-29 Dec (audit/code_audit_20261228/REPORT.md, finding C1) showed that the gain-matched local opening G
(scen_v25/v26, function `ivb`) matched each interval's gain on one harmonic cubic mean pooled over all interval sub-cells of all
crossing fractures. In pre' the closed sealed fractures dominate that mean, so G opened everything by about 1e-7 m and left the open
fractures unchanged in 31 of 54 interval cases (network 27: parallel-sum gains 0.00 / 0.00 / 0.003 log at INJ1-1, INJ1-4, INJ2-1
against targets 1.01 / 0.85 / 1.37). All G and GK9o results on v16u8 since 25 Dec therefore lack most of the local gains.
Finding M1 showed that the K9o bridge choice depends on floating-point ties (networks 194, 231).

## Networks and fixed inputs (unchanged)
The 9 field-like networks: 27, 59, 87, 194, 199, 202, 218, 231, 247. Model v16u8, P2N_BC=noflow (160 m, closed edge), step-A
scaling out/p2n/v16u8_L160_noflow/2a_choice.json (+3.0, H 20 m, line source), SITE_DX 0.25 m, TR-BDF2 at 12 steps per decade,
K9_BUDGET 5 m (set explicitly; the script will refuse to run without it), pre' = generator-sealed fractures closed (log T -15).
Gain targets: out/gains_prepost_v1.csv, selection "all" (same-method refits with measured compliance, 28 Dec): INJ1-1 1.006,
INJ1-2 2.578, INJ1-3 1.065, INJ1-4 0.850, INJ1-5 2.415, INJ2-1 1.373 log.

## Code changes (new script scen_v28.py; scen_v26/v27 stay frozen)
1. Gain metric (fixes C1): the interval transmissivity is the repository's own definition `sitesec_v15.interval_T`: the sum over
   the fractures crossing the interval of the per-fracture median transmissivity of its interval cells (as a pulse test sees it).
   The model gain of an interval = log10(T_interval,state / T_interval,pre'). Closed sealed fractures contribute ~0 to the sum.
2. Opening shape unchanged: K1 patch + interval sub-cells (scen_v9 definition), amplitude per stimulation by bisection,
   combined over stimulations by their maximum, through the Barton-Bandis state (storage coupled).
3. Bridge tie-break (fixes M1): log T rounded to 9 decimals before the widest-path trees; a bridge needs a gain > 1e-9; among
   eligible bridges the choice is the smallest key (-gain, sealed length rounded to 1e-9, well name). The bridge definition is
   otherwise unchanged (widest path, sealed length <= 5 m per stimulation).
4. QC (standing rule): every transient test stores dfnhm.qc.transient_qc, and every run stores dfnhm.qc.settings() plus the
   literal time grid used (t_min 1 s, 12 steps per decade, t_max = t*) and SITE_DX, L_MIN, scheme; dfnhm.qc.gate() stops a run on a
   failed check. Outputs are never overwritten (existing files refused).

## States
- pre' (unchanged).
- G2: local opening matched on the corrected metric: each interval's G2 gain equals its target within 0.02 log.
- K9o2: bridges with the tie-robust selection.
- GK9o2m (PRIMARY): bridges K9o2 in place, then the local amplitudes re-matched so that each interval's FINAL gain (bridges +
  local opening) equals its target within 0.02 log. Reason: the field gain is the total change at the interval after
  stimulation, including any bridge that reaches it; the old GK9o (maximum of increments) overshot the targets (network 27:
  1.12 / 1.15 / 1.70 against 1.01 / 0.85 / 1.37).
- GK9o2: maximum of the G2 and K9o2 increments (as the old GK9o), reported for continuity with the earlier definition.
Outputs: out/scen_gk9_v28/v16u8/ (r<seed>.json with qc, seg_<seed>.npz with b and s of every state).

## Checks before reading any result (pass/fail, reported)
- C-a: every interval reaches its target within 0.02 log in G2 and GK9o2m (54 cases each).
- C-b: K9o2 bridges identical to the frozen scen_gk9_v26 bridges in networks 27, 59, 87, 199, 202, 218, 247 (the audit's
  expectation); 194 and 231 reported with their changes.
- C-c: all QC records pass (transient mass balance <= 1e-5); none missing.
- C-d: network 27 rebuilt twice gives identical bridges and apertures within 1e-12 relative.
If C-a or C-c fails, no result is read; the failure is reported and the plan is amended before any further run.

## Outcomes (computed exactly as before, so that old and new states are comparable)
- Pooled cross-hole changes over the 9 networks (gk9_summary definitions): per-pair median dlog T, dlog S, dlog D (Theis in the
  field windows), onset dlog D_app, S1 contrast s3; bootstrap over networks and sources (seed 20261225).
- Model-field comparison over all sources with field cross-hole tests (xh_transient_v2 definitions): the Theis pairs fitted in
  both epochs in field and model, and the onset pairs; rank correlation, sign agreement, model and field medians per source.
- Readings, per outcome (dlog T, dlog D, onset dlog D_app; field values from the same pairs): CONSISTENT if the field value lies
  inside the 10-90 % range of the 9 network values; otherwise TOO SMALL or TOO LARGE.
- Contribution of the local gains: GK9o2m vs K9o2, paired over networks (sign test) for each outcome; "local gains add a
  measurable cross-hole change" if the median paired difference exceeds 0.03 log (the numerical floor, audit M3) and the sign test
  gives p < 0.05 (9 networks: at least 8 of 9 in the same direction).
- Interval check: post-stimulation interval T against the measured gains (should be exact by construction in GK9o2m).

## Reported, no decision rule
Per-network values; the step-by-step states are not re-run here. Steady flow-path, bottleneck and invasion analyses are not
redone in this registration (the steady solver fix, audit M2, comes first; separate registration).

## What would change the reading
Any deviation from this plan is logged as an amendment before use. Results labelled descriptive if decided after seeing them.

## Files
scen_v28.py, gk9c_summary_v1.py, xh_transient_v3.py (new versions; the old ones stay frozen), outputs out/scen_gk9_v28/,
out/gk9c_summary_v1.json, out/xh_transient_v3/; frozen with chattr +i and a SHA-256 manifest; results tag gk9c-results-<date>.
