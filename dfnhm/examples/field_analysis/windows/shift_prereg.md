# Scaling-shift sensitivity of the field-like network results — registration (25 Dec 2026; approved by Bernard 18:50; tag shift-prereg-20261225)

Purpose: test whether the main model results depend on the calibrated scaling shift (+3.0 log T). The shift is one fitted number that
absorbs 2D connectivity, the single-hole vs cross-hole scale effect and the assumed thickness. The calibration objective is nearly flat
between +3.0 and +3.5 (2.175 vs 2.176) and worse at +2.5 (2.772) (out/p2n/v16u8_L160_noflow/2a_summary.csv, H 20 m). Nothing is
fitted in this step. All rules below are fixed before any run.

State before this test: tag fieldlike-state-20261225 (commit c74d91ff); REPRODUCE_fieldlike.md lists every frozen result.

## 1. Fixed
- Networks: the 9 field-like networks 27, 59, 87, 194, 199, 202, 218, 231, 247 (defined at +3.0; NOT re-screened at the other shifts).
- Model: G1 v16u8, 160 m, closed edge, H 20 m, line source, as out/p2n/v16u8_L160_noflow/2a_choice.json except M14_SHIFT.
- Shifts: +2.5 and +3.5 (the neighbouring points of the calibration grid). +3.0 = the frozen results (out/scen_gk9_v25).
- Code: scen_v26.py = scen_v25.py plus --shift. The shift propagates to fracture T, the interval conditioning (pulse T × 10^shift)
  and the bridge opening (46 µm × 10^(shift/3)). States pre', G, K9o, GK9o with the same rules: G re-bisected to the same field gains,
  K9o bridges re-selected with the same rule (best-placed ≤ 5 m per stimulation). Post-test rates, noise and durations as at +3.0.
- Signatures and pooling exactly as gk9_summary_v1.py (scen_sig_v3 signatures, medians pooled over the 9 networks, network bootstrap CI).

## 2. Primary measures and decision rule
Pooled over the 9 networks, state GK9o, at each shift: ΔS (median per-pair Theis Δlog S), onset Δlog D_app, and s3 (S1-vs-S3 contrast,
median over networks). Values at +3.0 (frozen): ΔS −0.06, onset +0.06, s3 +0.05.
**Robust** if, at BOTH +2.5 and +3.5, each of the three keeps its sign (ΔS < 0, onset > 0, s3 > 0) AND lies between half and double its
+3.0 value. Otherwise **shift-dependent**, naming the measures and shifts that fail.

## 3. Secondary (reported, no decision rule)
1. G alone: pooled onset at each shift (at +3.0: 0.00; "local opening alone does little at network scale").
2. ΔT and ΔD of GK9o at each shift; network 27 alone.
3. Bridges: share of key bridges lying within the S3 zone is not recomputed (would need the ablation); instead, the share of selected
   K9o bridges within S3 at each shift vs +3.0.
4. Baseline mismatch: pre-stimulation onset RMS vs the field onsets over the responding pairs (as step D, D1) at each shift, all 9 networks.

## 4. Run
- Smoke test first on network 51 (not field-like), printing run time only, no measure values.
- Then `K9_BUDGET=5 SCEN=G,K9o,GK9o python3 scen_v26.py v16u8 --np <cores> --seeds 27,59,87,194,199,202,218,231,247 --shift <s>
  --out ../../out/scen_shift<s>_v26` for s = 2.5 and 3.5; then scen_sig_v3 and the summary (gk9_summary_v2.py, same code with the
  folder as argument). Outputs frozen with chattr +i and SHA-256 manifests; tags shift-prereg-<date> / shift-results-<date>.
- Where: Bernard's laptop (16 threads) or a new Hetzner server (to be decided). The cloud workspace (2 cores, jobs stop between replies)
  is only for the smoke test.

## 5. Choices decided (Bernard, 25 Dec 18:50)
1. Shifts +2.5 and +3.5.
2. Bridges re-selected at each shift with the same rule.
3. Pass rule as in section 2 (same sign, within half to double the +3.0 value).
4. Runs on a new Hetzner server (smoke test in the cloud workspace first).
