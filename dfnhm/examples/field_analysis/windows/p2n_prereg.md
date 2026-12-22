# Step 2: baseline networks without the tunnel (P2N): pre-registration — 22 Dec 2026, APPROVED by Bernard 23:12 (kappa >= 0.4; 90 % boundary check; 80 -> 160 m rule; 1 log no-onset penalty; run on Hetzner after a timing and a reproducibility gate)

Modelling plan v2, step 2. Built on step 1 (windows-results-20261222: GO; targets out/windows/targets.csv). Nothing run.

## 1. Purpose
Condition the M-B networks (main) and v15 (sensitivity) on the boundary-free, pre-stimulation targets, without the drained tunnel, so
that steps 3-4 start from baselines conditioned on what the field records show before any boundary acts.

## 2. Model (unchanged except the boundary)
- M-B: environment as p2_mb.py (sitesec_v15, GEN v13, SEALED_IMP 0, IV_COND shifted, IV_NEAREST 1, M14_EPS_LAMBDA 0.5, TIME_SCHEME trbdf2,
  SITE_DX 0.25). v15: as p2_v15.py. Geometry, fracture statistics and fault zones unchanged.
- Boundary: BC = edge (fixed pressure on the domain edge, no tunnel). Domain side SITE_L = 80 m as now, enlarged to 160 m only if the
  boundary check (section 6 c) fails at 80 m; that is the one allowed change, decided by the check, not by the fit.
- Tunnel multiplier removed from the unknowns (18 instead of 19: log T and log S multipliers of the 9 elements).

## 3. Phase 2a again (scaling factor and thickness)
Same protocol as the A2 Phase 2a (run_mb_calib.py): scaling-factor grid -0.5..4.0 (0.5) with edge extension, H 5/10/20/40/60/80/120 m,
line and point source, seeds 3-8; only the boundary and the objective change. Objective: the section-4 misfit on the fitted pairs
at prior-centre multipliers. Chosen setting = minimum objective, as before.

## 4. Targets and misfit (Phase 2b)
The windows script (field_analysis/windows/windows.py functions, unchanged) is applied to the simulated pre-stimulation records at
the field rates and durations, with the field noise sigma of each pair setting the onset threshold.
- Fitted features per non-held-out pair: log onset (responding pairs), Theis log T and log S in the FIELD window of that pair (pairs
  whose field fit counts). Simulated pairs without an onset contribute a fixed penalty of 1 log on the onset.
- Error model: field-fit standard errors where available, with the model-error floor 0.35 log (as Phase 2b) on every feature.
- Response class is not fitted (binary); it is used for admissibility and for validation (section 6).
- Fit: as Phase 2b (prior N(0,1) on the multipliers, bounds +-3, TRF, MAX_NFEV 30); starts 8 on the first two networks, 2 on the others.

## 5. Networks
Candidate seeds 27-50; the first 10 admissible for M-B and the first 8 for v15, admissible = <= 2 fitted responding pairs without a
simulated onset at the prior centre (the INV1 / Phase 2b rule). The list is written to the output before any fit.

## 6. Acceptance and checks (per model; readings fixed now)
- (a) >= 10 (M-B) / 8 (v15) admissible networks.
- (b) Held-out prediction: median over networks of the held-out whitened RMS (onset and the 7 held-out T/S targets) <= 1.5, AND
  median Cohen's kappa of the held-out response class >= 0.4.
- (c) Boundary check: in >= 90 % of target pairs, the simulated record of the best fit shows no boundary (15 Dec rule) before the
  field window end. If it fails at 80 m, the run is repeated once at 160 m (section 2).
- (d) Built-in check (not fitted): S1 intervals less connected to the backbone than S3 (P2M metric, as before) in >= 80 % of accepted
  networks. If not: stop and report before step 3.
- ACCEPTED if (a), (b) and (c) pass; reported per criterion either way. The "best networks" for steps 3-4: held-out whitened RMS
  <= 1.2 (as on 22 Dec), fixed now.

## 7. Not done here
No RML or twin test in this step (the ensemble spread is the uncertainty); they can be added by amendment if acceptance passes.

## 8. Compute and where
About 2 x 10^4 forward evaluations per model (Phase 2b) plus the Phase 2a grid. The cloud workspace has 2 cores: the cost per
evaluation is measured first (one network, prior centre) and the run goes to the machine Bernard chooses (Hetzner or laptop) if the
estimate exceeds a few hours here. Commands will be given with where each runs.

## 9. Procedure
New scripts p2n_calib.py, p2n_fit.py (copies of the Phase 2a/2b scripts with only the boundary, unknowns and objective changed);
outputs out/p2n/, frozen (chattr +i, SHA-256 manifest). Tags p2n-prereg-DATE after approval and before any run; p2n-results-DATE after.
