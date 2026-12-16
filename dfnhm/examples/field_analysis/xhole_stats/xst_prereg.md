# XST: statistics of the cross-hole before/after parameter changes (16 Dec 2026)
Status: POST HOC / DESCRIPTIVE. The 23 pairs, their changes and simple paired tests have already been seen
(fig_xhole_hist/box/slope_hist). This file fixes the analysis before it is run, so it is not tuned to results.
Approved by Bernard 16 Dec 17:27 ("yes" to the proposed plan).

Data: data/cri_paired_D_v12.csv, rows with usable == True (23 pairs, 5 sources, 12 observers); t_c from data/cri_paired_D.csv.
Outcome per pair and parameter p in {T, S, D, t_c}: d = log10(after) - log10(before).
Primary parameters: T and S. D = T/S and t_c ~ 1/D are derived; reported as supporting, not as independent evidence.

1. Mixed model (primary): d ~ 1 + (1 | source), REML (lme4), test of the intercept with Kenward-Roger df (lmerTest).
   Sensitivity: d ~ 1 + (1 | source) + (1 | obs). If singular, report that and keep the primary.
   Report: estimate, SE, KR df, 95 % CI (estimate +/- t_KR * SE), p, source variance share.
2. Wilcoxon signed-rank (exact, two-sided) on the 23 d; Hodges-Lehmann median with exact 95 % CI.
3. Source-level sign-flip (exact, 2^5 = 32 flips of source mean d; minimum two-sided p = 0.0625) - reported as is.
4. Effect sizes: mean and median d, fold 10^mean, n up / 23.
5. Holm correction across T and S for the mixed-model p (primary family of two).
Figure: slopegraph (top) + empirical cumulative distributions before/after (bottom), no fitted distributions.
Outputs: out/xst/{result.json, table.csv, run.log}, frozen (chattr +i, SHA-256 manifest).
