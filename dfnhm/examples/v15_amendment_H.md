# Amendment A1 to v15_prereg.md: extension of the H grid in Phase 2a (approved by Bernard 13 Dec 2026, 21:00, "yes")

Reason: in Phase 2a (tag v15-2a-results-20261213) the calibrated H is 40 m, the top of its grid, in the primary and in all four
sensitivities, with the score still falling (primary: 3.27 / 1.97 / 1.26 / 1.01 for H 5 / 10 / 20 / 40 m). The pre-registered edge rule
extends the 2D scaling factor grid only; an edge optimum in H leaves the calibration unfinished, and an unresolved amplitude misfit
would be absorbed by the local multipliers in Phase 2b. Labelled as an amendment made after seeing the Phase 2a results.

H enters the model only as the injection rate per metre (Q/H): linear amplitude scaling of all pressures (plus the detection of weak
responses against field noise). It does not change geometry, connectivity or diffusivity.

Rule: primary variant only. Add H = 60, 80, 120 m (line and point source, full scaling-factor grid -0.5..4.0, seeds 3-8, same objective,
BC tunnel, TUN_BUF 1.5) to the 480 frozen runs (copied, not modified) and re-choose by the same rule; the scaling-factor edge extension
applies as pre-registered. No further H extension in this amendment.
Reading, stated in advance: if the optimum is interior (H < 120 m), Phase 2b uses it. If it is again at the top edge (120 m), the 2D v15
network cannot reproduce the pressure amplitudes; then STOP and discuss option C (3D check) before Phase 2b. Sensitivities stay at
their Phase 2a values (H 40 m, edge), reported as such.
