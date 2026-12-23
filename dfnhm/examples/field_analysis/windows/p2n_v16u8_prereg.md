# Step 2 check run: v16 upper-bound geometry (v16u8) — registration, 23 Dec 2026

Requested by Bernard (23 Dec 12:07: "run the v16 upper bound at 8 m as a check"). This is an addition to the registered step-2
procedure (p2n_prereg.md, tag p2n-prereg-20261222). Only the network geometry changes; everything else is identical.

## Model
- Generator: concept_model_v15 with GEN v15 (in-section orientations resampled from the Terzaghi-weighted log angles, jitter 5°;
  family-specific damage-zone decay lengths β S1 0.638 m, S3 1.023 m).
- Sealed fractures carry flow (SEALED_IMP 0), as in M-B (Bernard, 23 Dec 11:03).
- Damage-zone lengths: power law, exponent 2.5, 0.5–8 m (v15 default).
- Intensity, upper bound: the whole logged in-section P21 (field_analysis/gen_v15/out/dz_fit.json, in_section_P21) is carried by
  fractures ≥ lmin: background 0.818, damage-zone peaks S1 1.723, S3 2.757 m⁻¹ (v15 targets were 0.681, 1.037, 1.541). Assumption to
  state: the shortest logged fractures are taken as ≥ 0.5 m long.
- Transmissivity (m14, scatter per 0.5 m), interval conditioning, 80 m domain with fixed-pressure edge, no tunnel, element
  multipliers, objective, data (TW targets), Phase 2a grid, Phase 2b fits: exactly as M-B in p2n_prereg.md.
- Code: p2n_core.ENV['v16u8']; p2n_run.py --model v16u8.

## Admissibility and acceptance (unchanged rules)
- Admissible: ≤ 2 fitted responding pairs silent at the Phase 2a prior centre, seeds 27–50 in order, stop at 10.
- Required number of admissible networks: 10 (as M-B, the same transmissivity structure).
- (a) ≥ 10 admissible; (b) held-out RMS median ≤ 1.5 and κ median ≥ 0.4; (c) median share of pairs where the edge is felt before
  the field window end ≤ 10 %; (d) S1 less connected than S3, computed afterwards on accepted networks. Best networks: held-out RMS ≤ 1.2.

## Known beforehand (descriptive pre-check, out/v16_grid, commit 1a4bacdf)
At the M-B prior centre, 5 of 24 seeds were admissible (31, 40, 42, 47, 50). Phase 2a is redone here and may move the prior centre,
so the count can change, but (a) is likely to fail. The run is therefore a check of fit quality (b, c) and of damage-zone flow and the
S1/S3 contrast after calibration, with (a) read as registered. Results are read whatever they are; no rule changes after the run.

## Outputs
out/p2n/v16u8/ (Hetzner), frozen with chattr +i and a SHA-256 manifest; results tag p2n-v16u8-results-<date>.
