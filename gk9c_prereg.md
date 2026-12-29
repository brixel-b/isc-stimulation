# Pre-registration: G and GK9o rebuilt after the two code audits (gk9c)

**Status.** FINAL text, 29 Dec 2026, about 02:15. It replaces the draft of commit cb894553.
- Approval: Bernard, 01:10 ("go ahead and address all the critical and major issues the 2 audits found").
- Tag: `gk9c-prereg-20261229`, created by Bernard on his laptop before the transient runs.
- Development check already made: the states were built for the 9 networks with `--states-only` (out/scen_gk9_v28_dev), to check how
  they are constructed (C-a, C-b, C-d, C-e below). **No transient test and no cross-hole feature has been computed with the new states.**

## Why
- **Audit pass 1** (audit/code_audit_20261228):
  - C1: G was matched on a pooled harmonic mean dominated by closed sealed fractures, so most local gains were absent.
  - M1: bridge choice depended on floating-point ties.
  - M2: the steady solver failed its QC.
  - M3: mesh numerical floor of about 0.02–0.03 log.
- **Audit pass 2** (audit/code_audit2_20261229):
  - MA1: gains of record partly a compliance change.
  - MA2: pre′ lost the interval conditioning where sealed fractures were closed.
  - MA3: conditioning and targets used two different pre baselines.
  - MA4: Barton-Bandis applied to shifted apertures.
  - CR1: strongconn levels in model units (handled in strongconn_amend1.md).

## Inputs that changed (each logged before use)
1. **Gain targets.** `out/gains_prepost_v2.csv`: selection "rule", compliance "measured" (rules in gains_prepost_v2_rules.md; MA1).

   | Interval | Target (log) | s.e. |
   |---|---|---|
   | INJ1-1 | 0.110 | ±1.60, essentially unconstrained |
   | INJ1-2 | 1.742 | ±1.50 |
   | INJ1-3 | 1.062 | ±0.28 |
   | INJ1-4 | 0.851 | ±0.40 |
   | INJ1-5 | 2.420 | ±0.19 |
   | INJ2-1 | 1.794 | ±0.61 |

   - **Bracket:** compliance "fixed" (−0.724, 1.064, 0.078, 0.319, 2.369, 1.026), run with `--gains fixed` into `out/scen_gk9_v28_fixed`
     as a registered sensitivity. It gets the same summaries, with no separate decision.
2. **Baseline (MA3).** sitesec_v16 with IV_T0=refit_v2. The six stimulated intervals are conditioned on the v2 pre values (−6.398, −9.529,
   −7.594, −6.737, −9.375, −8.516); the other intervals keep the JGR values. The 9 networks are not re-screened: they were selected
   under the old conditioning. Their pre′ cross-hole features are recomputed and reported against those of scen_gk9_v26 (descriptive).

## Code (new scripts; scen_v26/v27, sitesec_v15 and dfnhm.flow stay unchanged)
`scen_v28.py`, `sitesec_v16.py`, `dfnhm/steady.py` (not used by scen_v28, which is transient only), `gk9c_summary_v1.py`,
`xh_transient_v3.py`.
1. **Gain metric (C1).** Interval transmissivity = sum over the crossing fractures of the median T of their interval sub-cells
   (`sitesec_v15.interval_T`). Gain = log10(state / pre′). Matched within 0.01 log.
2. **pre′ (MA2).** Sealed sub-cells are closed to T = 1e-15. Each conditioning-zone cell of an OPEN crossing fracture gets T0·10^shift / n_open.
   If all crossing fractures are sealed, the zone stays at its G1 value (none in the 9 networks).
3. **Bridges (M1).** log T is rounded to 9 decimals before the widest-path trees. A bridge needs a gain > 1e-9. The choice is the smallest key
   (−gain, sealed length rounded to 1e-9, well name). The sealed-length budget K9_BUDGET = 5 m must be set; the script refuses to run otherwise.
4. **Storage (MA4).** State storage = G1 storage + the change of Barton-Bandis compliance and fluid volume, evaluated on field-equivalent
   apertures (model / 10^(shift/3)). The pre-stimulation storage stays as calibrated.
5. **QC (standing rule).**
   - For every state, transient_qc is stored for sources inj1p1, inj1p4, inj2p4 and prp1p2 and gated (≤ 1e-5).
   - Also stored: settings(), SITE_DX, L_MIN, scheme and the time grid.
   - Outputs are never overwritten.
6. **Onset clamp (audit mi2)** in the summaries: both onsets ≤ 20 s → dropped; one ≤ 20 s → set to 20 s, as the field.

## States
- **pre′** (as above).
- **G2:** local opening only.
- **K9o2:** bridges only.
- **GK9o2m (PRIMARY):** bridges in place, then local amplitudes re-matched so that each interval's final gain equals its target.
- **GK9o2:** maximum of the G2 and K9o2 increments, the old definition, for continuity.

## Checks
- **C-a.** Every gain within 0.01 log of its target in G2 and GK9o2m (108 cases).
  - Exception: GK9o2m cases where the bridges alone exceed the target (flagged; the local opening cannot reduce T).
  - Development check: pass. Unflagged errors are ≤ 2e-14.
  - Flagged: 59 HS2 0.214, 87 HS2 0.185 and 202 HS3 2.529, against targets 0.110, 0.110 and 1.742.
- **C-b.** K9o2 bridges against scen_gk9_v26 (descriptive, because the conditioning changed).
  - Development check: 52 of 54 targets are the same.
  - Changed: 218 HS3 prp3p1 → inj2p1; 231 HS2 none → prp1p1 (as the audit's tie-robust selection predicted).
  - The audit's other predicted change (194 HS3 → prp1p3) does not occur under the new conditioning.
- **C-c.** All transient QC records pass. Checked in the full run.
- **C-d.** Network 27 built twice gives identical apertures and storage and identical bridges. Development check: identical (0.0).
- **C-e.** pre′ interval T equals its conditioning target at every interval. Development check: max |dev| 1.3e-8 log.

If C-a, C-c or C-e fails in the full run, no outcome is read; the failure is reported and the plan is amended first.

## Outcomes (definitions as gk9_summary_v2 / xh_transient_v2 unless stated)
- **Pooled cross-hole changes over the 9 networks per state:** median dlog T, dlog S, dlog D (Theis in the field windows) and onset dlog D_app.
  Bootstrap over networks and sources, seed 20261225.
- **Readings for GK9o2m, per outcome** (dlog T, dlog D, onset dlog D_app; field values 0.18, 0.35, 0.19):
  - CONSISTENT if the field value lies inside the 10–90 % range of the 9 network values;
  - otherwise TOO SMALL or TOO LARGE.
- **Local-gain contribution:** GK9o2m − K9o2, paired over networks. "Local gains add a measurable cross-hole change" if the median paired
  difference exceeds 0.03 log (the numerical floor, M3) and at least 8 of 9 networks share its sign.
- **Model–field comparison per source and pooled** (xh_transient_v3): rank correlation, sign agreement, model and field medians, and the
  old GK9o median.
- **Numerical floor (M3):** model–field or model–model differences below 0.05 log are reported as unresolved.

## Reported, no decision rule
- Per-network values, all four post states, the fixed-compliance sensitivity, and pre′ against the old pre′.
- xh_mean_v3 (steady and transient mean maps with the fixed, gated steady solver) on pre′ and GK9o2m. Descriptive; the steady-path,
  bottleneck and invasion conclusions of 22–28 Dec are re-read from it.

## What would change the reading
Any deviation is logged as an amendment before use. Anything decided after seeing outcomes is labelled descriptive.

## Files and order
1. Tag `gk9c-prereg-20261229` (Bernard).
2. `K9_BUDGET=5 python3 -I -B scen_v28.py v16u8 --np 1` (one network per call, about 5 min each).
3. `--gains fixed --out out/scen_gk9_v28_fixed`.
4. `gk9c_summary_v1.py`, `xh_transient_v3.py`, `xh_mean_v3.py <seed>` × 9.
5. strongconn_v2 (strongconn_amend1.md).
6. Freeze with chattr +i and a manifest; results tag `gk9c-results-<date>`.
