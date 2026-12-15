# Pair-by-pair coupling test: field vs calibrated DFN (PRE-REGISTRATION DRAFT, 15 Dec 2026)

Status: DRAFT for Bernard's approval. Nothing has been simulated. On approval: commit + annotated tag `pairs-prereg-20261215`;
results: commit + tag `pairs-results-<date>`, outputs `chattr +i` with a SHA-256 manifest. Reproducibility of all earlier runs checked
first (REPRODUCIBILITY_CHECK_20261215.md, commit 0a91f69): no existing code path is changed; the test runs from a new script only.

## Question
Does the calibrated network reproduce, pair by pair, which source-receiver pairs were hydraulically coupled before stimulation, and
where couplings were gained after it? The coupling status of 168 of the 204 pairs was never a calibration target (calibration used the
36 pairs of cri_paired_D_v12, 7 sources), so the pre-stimulation comparison is out of sample for those pairs.

## Field reference (frozen, tag fld3-results-2026-12-12)
out/fld3/pairs.csv: 204 pairs = 12 sources tested in both campaigns x 17 receivers; class_3 (3 sigma): both 57, gained 19, lost 2,
neither 80, not determinable 46. Field rule per record (fld3.py, classify, k = 3): A = median(dp, last 5 % of [0, t*]) - median(dp, first
30 s); RESPONDS if A > 3 sigma + q and Spearman rho (60 s running median vs time) > 0.8; NO RESPONSE if A < sigma + q or rho < 0.3;
otherwise not determinable. sigma, q, t*: per pair and campaign, as stored in pairs.csv.

## Models and states
- Networks: best network 36 of M-B (corrected v13, F +2.0, H 20 m) and of v15 (F +2.0, H 40 m), BC tunnel, TUN_BUF 1.5, best-fit
  Phase 2b parameters. Robustness (descriptive): all A2-accepted networks (M-B 10, v15 8).
- States: pre-stimulation; after the full sequence with the field-equivalent increments of Phase 3, variant A (primary, as in Phase 3)
  and variant B (secondary). Same code paths as Phase 3 (p3_model environment: P3.props, P3.increment, P3.masks, fw.LT).
- Sources: the 12 FLD3 sources with their field rates (pairs.csv Qpre, Qpost: pre state uses Qpre, post states use Qpost) and durations
  t* (pairs.csv tstar). Receivers: the 17 FLD3 receivers at their model well positions. The 5 sources not in the calibration design
  are added in the new script only (no change to p3_model.py or the dfnhm library).

## Model detection rule (fixed here)
For each simulated record (pressure change at the receiver, kPa, field-equivalent units): A_m = median(dp, last 5 % of [0, t*]) -
median(dp, first 30 s), same windows as the field. A pair is RESPONDS in the model if A_m > 3 sigma + q, with sigma and q the FIELD
noise of that pair and campaign (pre values for the pre state, post values for the post states); NO RESPONSE if A_m < sigma + q;
otherwise not determinable. The rho criterion is not applied (model records have no noise and rise monotonically; stated as a
difference). Model classes: both / gained / lost / neither from pre and post, as in the field.
Reason for absolute amplitudes: the calibration fitted log dp levels (feature misfit with floor 0.35), so absolute levels are calibrated.

## Primary readings (per model, variant A)
P1 Pre-stimulation coupling. Over pairs determinable in both field and model, pre state: Cohen's kappa between field and model
   RESPONDS/NO RESPONSE. Null: model labels permuted within source (10 000 permutations, seed 20261215). Reported on all pairs and on
   the 168 out-of-sample pairs; the reading uses the out-of-sample pairs.
   SUPPORTED if kappa > 0 with p < 0.05; else NOT SUPPORTED.
P2 Where couplings are gained. Per interval (17; a pair counts at its source and its receiver), number of gained pairs in the field vs
   the model; Spearman rho. Null: model gained labels permuted among the model's pre NO RESPONSE pairs (10 000 permutations, same seed).
   SUPPORTED if rho > 0 with p < 0.05; else NOT SUPPORTED.
Both readings are reported whatever they show. Each model is read separately; "robust" only if M-B and v15 agree.

## Secondary (descriptive, no verdict)
S1 Recall and precision of the 19 field-gained pairs (model gained in A, in B, in A or B). S2 Gained share at the S1 stimulation
intervals (HS2, HS3, HS8, HS1) vs S3 (HS4, HS5), field vs model. S3 Variant B. S4 Accepted-network ensembles: distribution of kappa and rho.
S5 Sensitivity to the threshold: 2 and 5 sigma.

## Known risks (stated in advance)
- The model's boundary-time shift is far smaller than the field (Fig. 6g); the model may gain too few couplings. That is a result.
- The 2D scaling factor and the section geometry set absolute amplitudes for off-plane intervals; pairs with large off-plane offsets
  may be misclassified. Offsets are reported with the results (not used to exclude pairs).
- Short records (t* 12-20 min for several sources) limit detectable responses in field and model alike.

## Cost
About 3 s per source and state on this machine: 12 sources x 3 states x 2 models = 72 runs, under 10 min; with the accepted
ensembles about 1 h. Permutation tests: minutes.
