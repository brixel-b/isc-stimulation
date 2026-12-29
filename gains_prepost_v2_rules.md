# Gains of record, version 2: rules (amendment logged before running gains_prepost_v2.py)

Written 29 Dec 2026, 01:30, after audit pass 2 (finding MA1) and before computing any v2 gain. Approved in principle by Bernard
(29 Dec, 01:10: "go ahead and address all the critical and major issues"). These choices were made after seeing the audit's
per-test diagnostics (which tests are at the search edge, the alpha bound, or unresolved at the first sample) and its statement that
dropping pt_inj2p1_d moves the INJ2-1 gain from 1.37 to 1.79. They are therefore an amendment informed by data, not a blind rule.

1. Storage. rc^2 = (V/dp) rho g / pi from the measured injected volume and pulse amplitude. Both campaigns already define
   Ceff = V/(Vw dp), so Vs*Ceff = V/dp and the assumed interval length cancels. The INJ1-2 / INJ1-3 length question
   (2/4 m vs 3/3 m) therefore does not change T, G or T0. (Correction: fig_gain_t0_volume_cases_v1 of 29 Dec held Ceff fixed while
   changing Vs, following the audit's wording; that premise was wrong and the figure is withdrawn.) Post INJ1-1 had a small
   inconsistency (fit Vs 0.110 m3, Ceff computed with 0.106 m3), corrected by this rule.
2. Test selection, identical in both campaigns. Exclude a test if (a) its 2x-misfit T range reaches the search edge, (b) alpha is at
   the upper bound (storage-dominated fit), or (c) less than 20 % of the pulse remains at the first sample (pulse time not resolved).
   An interval with no remaining test in a campaign keeps all its tests and is flagged.
3. Compliance. PRIMARY: measured (each test's own V/dp). BRACKET: fixed (all tests of an interval re-scaled to the geometric-mean
   pre V/dp of that interval; the gain then comes from the pulse time alone). Model targets are run for the primary; the bracket is
   reported and, if time allows, run as a sensitivity.
4. The four post tests that are not in the audited test table (pt_inj1p1_a, pt_inj1p1_o, pt_inj1p3_a, pt_inj1p5_e) are kept, because
   their records are in the post data (dp_input); a sensitivity without them is reported. The three audited-table tests with no
   extracted record (PT_INJ11_1, PT_INJ13_1, PT_INJ15_6 of March 2017) are listed for Bernard to locate; they are not used.
5. Baseline. The pre-stimulation interval T used to condition the model (sitesec) is the v2 pre value (rule 1-2, measured) for the
   six stimulated intervals, so the conditioning and the gain targets use one pre baseline (audit MA3). Other intervals keep the
   JGR values.
