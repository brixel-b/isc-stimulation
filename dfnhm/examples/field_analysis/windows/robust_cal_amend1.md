# robust_cal amendment 1 (2 Jan 2027, ~04:15): absolute floor in the C0-reproduction check. Written AFTER the results were seen.

robust_cal_summary_v1 marked the test invalid: `C0_reproduces_v29` false in 8 of 9 networks. The independent audit (out/audit_c1_v1,
finding A3) and robust_cal_diag_v1 show that every mismatch is between near-zero quantities (gm.<state>.err.<HS>, |err| ~ 1e-14;
conditioning.<well>.dev ~ 1e-12) that differ by at most 2.2e-16 absolute; state arrays agree within 4.4e-13 and all features within
1.6e-7 relative. The registered relative tolerance (1e-6) had no absolute floor (my omission).
Change: two numbers agree if |a - b| <= max(1e-6 * max(|a|, |b|), 1e-12); arrays with rtol 1e-6, atol 1e-12. Nothing else changes.
Because it was decided after seeing the results, the validity established with it is labelled as resting on this amendment; the
readings R1-R3 themselves are not affected by it. Script robust_cal_summary_v2.py; output out/robust_cal_v1_summary_v2/summary.json.
