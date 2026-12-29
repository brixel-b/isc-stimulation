# strongconn amendment 1 (29 Dec 2026, logged before any amended run)

Amends `strongconn_prereg.md` (tag `strongconn-prereg-20261228`). Reason: audit pass 2, finding CR1 (critical).
- The levels b_c of 60–400 µm were applied to **model** apertures, which are 10^(shift/3) = 10 times field-equivalent.
- So they were 6–40 µm field-equivalent, while the registration compares them with the 46 µm field-equivalent bridge opening.
- The registered result of 28 Dec ("NOT SUPPORTED, under-calibrated in 8 of 9 networks") is therefore **invalid for the stated test**.
  Bernard: if the tag `strongconn-results-20261228` was pushed, please annotate it as invalid rather than deleting it.

## Changes (everything else unchanged: channel definition, calibration rule, primary and secondary outcomes, decision thresholds)
1. **Units.** Levels b_c ∈ {60, 100, 150, 250, 400} µm are field-equivalent. The model aperture is b_c × 10^(shift/3).
2. **Base states.** pre′ and GK9o2m come from `out/scen_gk9_v28` (gk9c_prereg.md). The registration's GK9o is replaced by its corrected
   primary state, because the GK9o of scen_v26/v27 lacks most local gains (audit pass 1, C1). The channel is the widest path in GK9o2m.
3. **Storage.** A raised segment gains (b_new − b) / 10^(shift/3) × c_w, the fluid volume in field-equivalent apertures (audit MA4);
   fracture compressibility is unchanged, as registered.
4. **No-response floor** (audit mi4). A dp/q change is not computed when the pre′ value is below 1e-6 of the pair's onset threshold θ
   (for example network 231, where pre′ INJ2-4 does not reach INJ1-1/INJ1-2: dp/q ≈ 6e-41). In the calibration such a pair is left out
   of the network's mean; if both INJ1-1 and INJ1-2 are left out, the network has no calibration and is reported as such.
5. **Order.** strongconn_v2 runs only after the gk9c states are final and C-a to C-e have passed.

Scripts: `strongconn_v2.py`, `strongconn_summary_v2.py` (new versions; v1 stays frozen). Outputs: `out/strongconn_v2/`.
Tag requested from Bernard before the run: `strongconn-amend1-20261229`.
