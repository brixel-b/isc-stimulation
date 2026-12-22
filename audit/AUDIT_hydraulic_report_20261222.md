# Audit of all hydraulic field data and results: report (22 Dec 2026)

Checklist: audit/AUDIT_hydraulic_checklist_20261222.md (tag audit-hyd-checklist-20261222, committed before any step).
Done by Claude from a clean clone of github.com/brixel-b/isc-stimulation (inv1, c606c432); reruns in a separate copy so frozen
outputs were never touched; archives re-extracted into new empty folders (0 unsafe entries; SHA-256 in audit_work/archives.sha256).
No fixes were made: every proposed fix below needs Bernard's approval and will be a separate commit.

## Summary
- No CRITICAL finding: no reported number was found to be wrong.
- Every field analysis reproduces from the raw archives: FLD3, XS, XS-2, XST, XR (main), PR, PR2 byte-identical; CS main point
  estimates identical and all CS statistics (main, S1, S2, S3) identical. Only the CS bootstrap interval ends differ (≤ 0.045 log; m9).
- Inputs check out: all 36 pair rates match the inventories and, for the four CS sources, the Bronkhorst measured rates within 0.05 %;
  all 36 distances match the interval geometry (≤ 6 mm).
- Main weaknesses are in the pulse tests (fit quality, small n) and in how strongly the cross-hole results can be worded (4 sources).

## MAJOR
M1. Pulse-test fit quality (B3). 27 of 84 fitted pulse records have R² < 0.95 (pre 9, post 18); 12 have R² < 0.8 and 7 have negative
    R² (the type curve fits worse than a constant): INJ1-2 pre (both tests), PRP1-1 pre (tests 1, 2) and post (a, b), INJ2-4 post a.
    Their τ, and so Δlog k at those intervals, is not meaningful. INJ1-2 is one of the six stimulated intervals in F8.
    out/pr/result.json reports POOR = 1 because summing a numpy-bool object column gives a logical OR (pr.py line 82); tests.csv is
    correct. The wrong count was not quoted in RESULTS.md. Proposed fix: cast flags to int before summing, new output file.
M2. F8 slope (B4) is fragile. Recomputed: slope −0.46, R² 0.75, p 0.026, k* −13.4 (n 6) — reproduced. But with storage α = 1e-5:
    slope −0.37, p 0.105; leave-one-out p > 0.05 in 3 of 6 (without INJ1-5 −0.35, p 0.11; INJ1-4 p 0.095; INJ2-1 p 0.069); without INJ1-2
    −0.51, p 0.034. The sign is robust (−0.35 to −0.56), the significance is not. Proposed: F8 "ready" → "descriptive trend, n 6".
    Also: k0 comes from the original fits and Δ from the refit (two sources in one regression).
M3. F12 (the two most seismic stimulations, HS4 at INJ1-4 and HS5 at INJ1-3, gave the smallest local gains). The values move with α
    (INJ1-4 +0.25 → +0.10, INJ1-3 +0.29 → +0.54), but the two remain the smallest of the six at both α (others +0.83 to +2.10, and
    +0.91 to +1.95 at α = 1e-5). Weaknesses: n 6; INJ1-4 post is flagged POOR; partly confounded with F8 (INJ1-4 has the highest k0).
    Proposed: keep as descriptive, with these caveats. (Corrected 22 Dec 01:25: the first version proposed dropping F12 without
    checking the ranking at α = 1e-5.)
M4. Cross-hole results rest on few independent units (C, E3). CS: 19 pairs from 4 sources; source-level sign-flip p 0.125 (T) and 0.25 (D),
    and 0.125 is the smallest p four sources can give; KR df 2.4 (T) and 1.9 (D); the D model is singular (source variance 0).
    S is "not established" by the model but pair-level Wilcoxon gives p 0.005. Proposed wording: always "19 pairs from 4 sources"
    with the KR p; never "19/19" alone.
M5. Missing raw records (A2). Logged constant-rate tests without a raw file in the archives: pre 22 of 36, post 19 of 50 (list in
    audit_work; mostly SBH4, INJ1-5, repeats). One raw post record has no logged test: postCri prp1p1/cri_prp1p1_{inj,mon}_b_bu.txt
    (responses at INJ1-4/5 and INJ2-4/5, unlike PRP1-1 a); unused. Raw files carry only elapsed time, so start times cannot be checked
    against the logs from the data themselves (A3 limited to rates, intervals and distances).
M6. Pre-registration tags exist only locally and in Bernard's bundle; GitHub has none, so the order prereg → results (checked locally:
    correct for FLD3, XS, XS-2, XST, PR, XR, CS, with amendments before results) cannot be seen on the remote.

## MINOR
m1. postCri sbh4p1 cri_*_f_bu.txt in the repo are byte copies of the archive's cri_*_f.txt (renamed for the loader). Resolved.
m2. Pre INJ1-1 injection-borehole record: one repeated time stamp and a 37-min gap at t ≈ 6 h, inside the analysis window
    (post record 35 h). Affects observers in the INJ boreholes for source INJ1-1; effect not tested.
m3. Pre rates of 4 of 7 sources are set-point × meter full scale, not logged flow; for the CS sources the Bronkhorst measured rates agree.
m4. INJ1-1 was injected at 50 mL/min before and 200 after; opening during the test cannot be excluded (S1 sensitivity covers it).
m5. Manifests (C1): all 40 field-result manifests pass. MANIFEST_fig_xhole_box_v2 lists isc_style.py, which has changed since;
    MANIFEST_v11_v12_code fails for backbone.py, flow.py, model.py (model code changed later: for the model audit); README.md changed
    (Bernard's edit). About 30 model manifests point to git-ignored outputs and cannot be checked from GitHub.
m6. fig_kz_three_panel_pr_v1.py reads /home/claude/isc_in (outside the repository); the repo copy isc_in/ should be used.
m7. Single-hole constant-rate tests (D) are used only as an injectivity cross-check (XS-2; ρ 0.64 with the pulse refit, n 8);
    no single-hole derivative analysis exists. A possible independent check of near-well changes.
m8. RESULTS.md F10 "about ±0.5 log" reads as the size of the changes; it is the metadata uncertainty (changes reach 2.6 log).
m9. CS bootstrap seeds use Python hash(), which changes per process, so bootstrap intervals are not exactly reproducible
    (differences ≤ 0.045 log, n_boot differs by up to 9). Proposed fix: seed from hashlib; rerun only the intervals.
m10. Result commits follow their prereg tags by 1–7 min; git times are self-recorded, not independent proof.

## Not done (open)
- Full line-by-line code review (E1): only the parts touched above were read.
- CS S2 variant and cs_absolute were not rerun (manifests pass; S2 statistics reproduced from the frozen S2 table).
- Number trace (E3) done for RESULTS.md F1–F14 against out files (all match); not yet for the five Docs' status sections.
- Effect of m2 on the INJ1-1 pairs.

## Addendum (22 Dec 2026, 01:25-08:40): follow-up after Bernard's questions
Decisions by Bernard: F8 reported as a consistent descriptive trend (OLS and permutation p); F12 kept as descriptive with caveats; F14 reworded
(one clear change of flow path, INJ2-4 -> INJ1-5, plus two flagged pairs); CS main result stays the pre-registered 19 pairs, the 22 determinable
pairs as a sensitivity (T +0.32 p 0.015; D +0.51 p 0.071); code fixes m9 (CS seed) and the pulse flag count (M1) applied (tags
audit-fixes-20261222, audit-fixes2-20261222; PR rerun out/pr_r2: POOR 27, all else identical); pulse tests stay the measure of local change;
pulse-test recut skipped.

New findings from Bernard's continuous logs (prehs_inj, prehs_mon, posths_mon; field_analysis/prehs_parse, audit/pre_record_trace):
- M5 partly resolved: the 22 missing pre and 6 PRP/SBH-source post constant-rate tests were cut from the logs. The pre single-hole tests
  are short (about 18 min) and show no clear cross-hole response at INJ observers. As same-rate single-hole pairs they give injectivity
  gains 3-5 times larger (in log) than the pulse refit at the same intervals, most at INJ1-3 and INJ1-4 (HS5, HS4).
- New MAJOR (resolved by input amendment 1): pre PRP2-2 record was the wrong test (SW_CRI_PRP22_2, 50 mL/min, not PRP22_1, 10 mL/min) and
  started 5 min late; pre INJ1-1 started 61 s after the onset; pre PRP1-1 record not found in the logs. 12 of 14 pre and 30 of 31 post
  records match the logs exactly.
- Input amendment 1 (tag inputs-amend1-20261222; results tag amend1-xs-results-20261222): the three records recut, PRP2-2 primary.
  All readings unchanged: H1 tau 0.86 (n 46); H2 x1.39 (8 sources, sign-flip 0.004); H3 rho -0.56 (p 0.001); H4 not supported;
  new vs lost 13 vs 1; H5 x1.39 no shift; H6 rho -0.51 supported. CS: only the 5 INJ1-1 pairs move (T within 0.02, D within 0.07);
  T +0.32 (p 0.009), D +0.52 (p 0.028), S not established. Full CS bootstrap on the recut records not completed (session restarts).
- CS bootstrap intervals are noise-only and tiny (median width 0.02 log T, 0.04 log D) against a between-pair spread of 0.5 and 1.3;
  4 of 22 T and 3 of 22 D estimates lie outside their own interval (fig_cs_bootstrap_v4).
- Pulse reliability (out/pr_r2, duplicates removed): 55 of 85 fits complete with R2 >= 0.95 (pre 29/41, post 26/44); 5 negative R2;
  among stimulated intervals only INJ1-3, INJ1-4, INJ1-5 have a reliable fit before and after.
- Pulse records cannot be recut exactly from the 1 Hz logs (finer or differently timed source; conflicting versions in the archive).

Open: whether the amendment-1 results become the main results (recommended: yes); posths_inj (March INJ log) not available; SI table of
pulse fit quality and a sentence on the injection-test discrepancy.
