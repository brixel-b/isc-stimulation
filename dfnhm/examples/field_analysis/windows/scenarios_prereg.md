# Framework v2, step E: kinematic scenarios — registration DRAFT (24 Dec 2026, for Bernard's review; not approved, not tagged)

## Status and framing
The baseline check (step D, tag baseline-results-20261224) found BASELINE NOT ADEQUATE for G1 and G0 (onset RMS 0.59 and 0.53 against
0.5 log). Per plan 12.D and the step-D registration, step E runs on G1 and is reported as **conditional on a mismatched baseline
(onsets off by a typical factor of about 4 rather than 3)**. Scenarios are compared with each other on the same networks, which cancels
a common onset bias but not the network-to-network scatter. G0 (M-B) is run alongside as the comparison.

## Inputs (frozen)
G1 ensemble (13 networks: 27, 28, 29, 30, 31, 33, 34, 36, 37, 45, 46, 47, 50) and G0 (9: 27, 31, 32, 42, 43, 44, 45, 49, 50); 160 m,
closed edge; step-A scaling; element multipliers 0. Six stimulations in the field order HS2, HS4, HS5, HS3, HS8, HS1 (sitesec.ORDER),
openings combined over stimulations by their maximum (as Phase 3); boreholes never opened. Post-stimulation tests simulated at the
field post rates and record lengths (as Model.features with the post sigma, rate and t*).

## Scenarios (nothing fitted; opening size 46 um field-equivalent for all, the Phase 3 size)
- **K1 local reactivation**: Phase 3 variant A, the patch within 1.5 m of each stimulated interval on its host structure.
- **K2 seismic reactivation**: opening on the sub-cells within 1 m of each stimulation's located events (events within 5 m of the
  section plane, projected as in P2M; the E1 rule). Control **K2rot**: the same with the event cloud rotated about the injection
  point (E1rot), to separate location from extent.
- **K3 linking reactivation**: K1 plus opening of the sub-cells along the widest path from each stimulated interval to the nearest
  fault-core trace (the path's constrictions are opened, so the patch links to the backbone). New rule; definition to confirm.
- **K4 dropped** (Bernard, 24 Dec 08:51): the model already couples storage to opening through the Barton-Bandis law, and the
  field shows apparent storage falling after stimulation, not rising; a free storage factor would have no data behind it. The
  storage question becomes signature 6 instead.

## Signatures (same code on model and field; field values computed from the frozen field results before any model run)
| # | Signature | Field value |
|---|---|---|
| 1 | median log10(t_on,pre / t_on,post) over pairs responding before and after | 0.19 (x1.55 earlier; 53 pairs, ON test) |
| 2 | added responses: field-silent-before pairs that respond after | 20 of 122 |
| 3 | S1 contrast: signature 1 for S1-involved pairs minus other pairs | 0.30 - 0.18 = +0.12 (16 vs 38 pairs) |
| 4 | per-source pattern: signature 1 at INJ1-1 minus at INJ2-4 | 0.48 - 0.05 = +0.43 |
| 5 | flow dimension: share of pairs whose Barker n rises (pairs fitted before and after, limits counted by direction) | 15 up / 12 down (0.56) |
| 6 | storage change: median Δlog S (Theis fits in the field windows, pairs fitted before and after; Δlog S = Δlog T − Δlog D) | −0.18, negative in 20 of 25 pairs (TW; repeat-test CS analysis gives −0.20) |

## Readings
- Per scenario, per signature: CONSISTENT if the field value lies inside the 10-90 % range of the network values; otherwise NOT
  CONSISTENT, stating whether the model change is too small or too large.
- Scenario comparison: for each signature, paired differences between scenarios over the same networks (sign test), to say which
  scenario comes closer to the field.
- Independent check (not a signature): post-stimulation model interval T against the measured post-stimulation pulse tests (gain per
  stimulated interval), reported per scenario.
- Overall wording, fixed now: a scenario "reproduces the field change" only if CONSISTENT on signatures 1, 2 and 4; signatures 3, 5 and 6
  are reported but do not decide (small field effects; signature 6 tests the model's storage coupling, which no scenario sets).

## Before registration: discrimination check (descriptive, model only)
Run K1-K3 (and K2rot) on three G1 networks and compute the five signatures without the field values. If two scenarios give
overlapping signatures on all five, they cannot be told apart and are merged or dropped before the registration is finalised.

## Open choices for Bernard
1. K3: confirm the linking rule (widest path from the interval to the nearest fault-core trace), or define it differently.
2. K4: decided, dropped; storage tested as signature 6 (Bernard 08:51).
3. Signature 3: onset-based S1 contrast as above (TW diffusivity gives a similar small contrast: +0.42 vs +0.35), or another measure.
4. Run where: cloud workspace (about 1 h for G1 with five scenarios) or Hetzner.
