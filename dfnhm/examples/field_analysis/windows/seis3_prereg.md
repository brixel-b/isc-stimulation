# seis3: seismicity vs the rebuilt model states (29 Dec 2026) — pre-registration

Requested by Bernard (10:39 and 10:54, "Yes"). Written and committed before any output of seis3. Tag `seis3-prereg-20261229` (Bernard,
from his laptop) before running; `seis3-results-20261229` after.

## Why
The seismicity analyses of 26 Dec used the model states of out/scen_gk9_v25, which the code audits of 28-29 Dec replaced by
out/scen_gk9_v28 (tie-robust bridges K9o2, re-matched local opening GK9o2m, corrected pre' conditioning and storage). Their results
(seis2 A: BRIDGES INSIDE THE EVENT CLOUD, 8/9 networks; seiscon Q1-Q3: NO CLEAR ASSOCIATION / NO DIFFERENCE / NO DIFFERENCE) are
therefore superseded until rerun. Part 1 is a replication with the rules unchanged; part 2 is new. The field-only seismicity results
(F4, S2b, S2c, S2d, tests 3-4, seis2 B) do not use the model and are not rerun.

## Inputs (fixed)
- States: out/scen_gk9_v28/v16u8/seg_<seed>.npz, 9 field-like networks (27, 59, 87, 194, 199, 202, 218, 231, 247). Bridges = K9o2;
  after-state = GK9o2m (primary).
- Events: the model-domain projected events of the site module (fw.Z.EV, all six stimulations), exactly as seis2 and seiscon_v2 (and
  scen K2). This keeps the event set identical to the 26 Dec analyses, so any change is due to the states. (The Villiger v09 catalogue
  catalog/cat.csv used by FLD3 is not in the workspace; it is not needed for this replication.)
- Set-up as scen_v28: P2N_BC noflow, OVR_SITESEC sitesec_v16, IV_T0 refit_v2. Steady solves through the gated dfnhm.steady.solve of
  xh_mean_v5 (t_connect 1e-14, maximum-principle tolerance 1e-8); QC stored and gated (standing rule 1).

## Part 1 — replication (rules of seis2_prereg.md part A and seiscon_prereg.md Q1-Q3, unchanged)
- 1a (seis2 A): bridge segments (K9o2 vs pre', aperture changed, boreholes excluded) vs the stratified null of sealed segments
  (pre' log T <= -14.5, not borehole, not bridge), 2000 draws matched in 1 m bins of distance to the nearest stimulated interval;
  per-network p = fraction of null medians <= the bridges' median distance to the nearest event. Reading as before: BRIDGES INSIDE
  THE EVENT CLOUD if p < 0.05 in >= 7/9 networks; BRIDGES AWAY FROM EVENTS if p > 0.95 in >= 7/9; else NO DIFFERENCE (networks with
  < 5 bridge segments excluded, 78 % rule on the rest).
- 1b (seiscon Q1, Q2, Q3): as seiscon_v2, with the before/after states pre' and GK9o2m; corridor widths X = 1, 2, 3, 5 m, 3 m primary;
  Q1 on the same 19 CS pairs. Readings as in seiscon_prereg.md.
- Code: seiscon_v3.py and seis2_v2.py = copies of seiscon_v2.py and seis2_v1.py with only the state folder and state names changed
  (v25 K9o/GK9o -> v28 K9o2/GK9o2m) and the gated steady solver; the diff is committed with the results.

## Part 2 — new: does the model's flow change sit near the seismicity?
(Revised 29 Dec 10:58 before the tag, agreed with Bernard: matching on the stimulated intervals, G2 control, indirect-only
sensitivity, per-network reading, boundary condition stated.)
- For each network and source INJ1-1, INJ1-4, INJ2-4 (the three sources with long, strong cross-hole tests): steady injection at the
  source, share of the injected flow per segment q/Q in pre', GK9o2m (primary after-state) and G2 (control: local opening only).
  Boundary: the 160 m edge is drained (fixed head), as fig_reroute27_v1; a steady solve needs a fixed head somewhere. The transient
  runs use a closed edge; this difference is stated with the result.
- Changed segments: log10(q_after/q_pre) > 0.3 with max(q_pre, q_after)/Q > 1e-4; comparison segments: |log10 ratio| <= 0.05 with
  the same flow floor. Borehole segments excluded.
- Statistic: median distance from the segment midpoint to the nearest event; null = 2000 draws of comparison segments of the same
  number, matched jointly in 1 m bins of distance to the nearest stimulated interval (fw.Z.XY of the six injection intervals, primary
  matching variable, as seis2 A) and 2 m bins of distance to the source; where a joint bin has too few comparison segments, the source
  bins are merged first (distance to the stimulated intervals is never relaxed). p = fraction of null medians <= the changed
  segments' median. Seed 20261229.
- Units: network x source (27 cells; not independent, the three sources share a network); cells with < 5 changed segments excluded.
- Readings (GK9o2m):
  - Cell rule: FLOW CHANGE NEAR EVENTS if p < 0.05 in >= 70 % of the included cells; AWAY FROM EVENTS if p > 0.95 in >= 70 %;
    else NO DIFFERENCE.
  - Network rule (reported beside it): a network is NEAR (AWAY) if >= 2 of its included sources have p < 0.05 (> 0.95); verdict
    NEAR (AWAY) if >= 7/9 networks (78 % of included networks). The two rules are reported together; where they disagree the result
    is stated as NOT ROBUST.
  - Control: the same rules on G2. Combined reading: NEAR EVENTS, ALSO WITHOUT BRIDGES (GK9o2m and G2 both NEAR); NEAR EVENTS ONLY
    WITH BRIDGES (GK9o2m NEAR, G2 not NEAR); otherwise as the GK9o2m verdict.
- Sensitivities (reported, not used for the readings): (a) indirect changes only: segments opened directly (local opening, GK9o2m
  log aperture rise > 0.1, or bridge, K9o2 rise > 0.3) removed from both groups, so only rerouted flow is tested; (b) changed
  segments defined with log ratio > 0.5.

## What will be said either way
- These are model-side tests of where the modelled changes lie relative to the observed seismicity. They do not test whether the
  field permeability or connectivity change was seismic or aseismic.
- Interpretation of the field results (Bernard, 29 Dec 10:54, recorded): F4 (not supported), S2b (underpowered) and S2d (supported)
  are read as evidence that aseismic deformation contributed to the flow and connectivity enhancement. Reservation logged with it:
  F4 and S2b are absences of a seismic association (S2b underpowered), and S2d concerns S1 vs S3 proximity rather than seismicity;
  S2c (responding paths carry more seismicity, supported) points the other way for existing responses. The paper wording proposed
  is "consistent with a substantial aseismic contribution", supported by the field results together, not "evidence of".

## Outputs (new folders, never overwritten)
out/seis3/ (part1_1a.json, part1_seiscon/, part2_cells.csv, summary.json with the QC record); manifest MANIFEST_seis3_<date>.sha256.

## Addendum 1 (29 Dec 2026, 11:25, logged before use; after a QC-gate stop, before any part-2 verdict was computed)
- What happened: part 2 stopped at network 231 with a failed steady QC gate (dir_balance 1.0: no flow reaches the drained edge). In
  network 231 INJ2-4 is connected to the rest only through sealed fractures in pre' (known since 29 Dec, xh_mean_v4/v5), so a steady
  injection there has no outlet. Part 2 results already written (networks 27-218) were not summarised or looked at.
- Rule added (same treatment as xh_mean_v4 for disconnected pairs): before the solves, a source is ISOLATED in a state if no edge node
  is reachable from it through segments with T >= 1e-14 (t_connect of the steady solver, model units, boreholes included). A cell
  (network x source x state) whose source is isolated in pre' or in the compared after-state is reported as SOURCE ISOLATED and
  excluded, like a cell with < 5 changed segments. Every other solve stays gated.
- Code: seis3_part2_v2.py = seis3_part2.py plus this check, output out/seis3/part2_v2 (all 9 networks rerun); out/seis3/part2 (partial,
  networks 27-218) is kept, unused.
