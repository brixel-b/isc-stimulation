# fbg_structures_prereg (31 Dec 2026): do the structures used by the model, and the mapped structures, pass between the FBG sensors nearest PRP1-2 and PRP2-2?

Committed before running `fbg_structures_v1.py`. Descriptive (the strain results of hs_fbg_v2 are already known; nothing here is a
confirmatory test). Bernard (30 Dec 23:56): "sure", with his GTS 3D viewer (geological model, boreholes, logged structures, model DFN
v15 r27) to check distances in 3D.

## Inputs
- Viewer `gts_boreholes_2_dfn_v15_r27.html` (Bernard's upload, SHA-256 prefix dd127f3bf855), read as untrusted data with `python3 -I`
  (JSON of the Plotly figure only; no script run). Used: the six fault-zone mid-surfaces S1.0-S3.2 (20 x 50 grids) and the logged
  structures (markers: borehole, depth along hole, dip direction, dip, aperture) of all types.
- Sensor positions and the 6 nearest sensors from `out/hs_fbg_v2` (FBS3 32.6, 33.8, 35.1 m for PRP1-2; FBS1 23.35, 24.3, 24.8 m
  for PRP2-2); interval midpoints `interval_midpoints.csv`; all in the viewer frame (amendment 1 check).
- Model: v16u9 step states `out/scen_gk9_v29_seq/v16u8/seg_<seed>.npz` (frozen) for the four field-like networks 27, 199, 218, 247,
  networks rebuilt with the settings of `seq_flowpaths_v3` (p2n_core, sitesec_v17, link_inj2p4_v1, IV_T0 refit_v2, noflow).
  Section frame from `dfnhm/field/site_geom.json` (c0, Vt) with the model SHIFT; the projection is checked on the interval wells
  (model well node vs projected interval midpoint, in-plane mismatch must be < 0.5 m, else the script stops).

## A. Mapped geology in 3D (viewer)
A1. For each of the 6 sensors: logged structures in the same FBS borehole within +-1.5 m along hole (type, depth, dip direction/dip),
    and which logged structures lie between neighbouring sensors of each group.
A2. Distance from each sensor, from the PRP1-2, PRP2-2 midpoints and from the INJ1-3 (HS5) midpoint to each fault-zone mid-surface
    (nearest point on the triangulated grid), with the side (sign of the offset along the local surface normal). A surface "passes
    between" two points if they lie on opposite sides and both within 5 m of it.

## B. Model structures (2D section, v16u9)
B1. Off-plane distance of each sensor from the modelling section (|n|). The in-plane checks below are reported whatever |n|; a
    sensor more than 3 m off the plane is flagged "off-plane".
B2. Widest path (as seq_flowpaths_v3: maximum spanning tree on log T, ties broken by segment id, borehole segments excluded) from
    INJ1-3 to PRP1-2 and to PRP2-2, in the states after_HS4 (before the HS5 step), after_HS5 and after_HS1 (final): minimal in-plane
    distance from each sensor's projection to the path; whether the path crosses the in-plane segment joining the outer sensors of
    the group (FBS3 32.6-35.1 m; FBS1 23.35-24.8 m); the fault zone (model zone name) of the path segments within 3 m of a sensor.
B3. Where the HS5 step acts: in-plane distance from each sensor to the nearest segment opened by the HS5 step (b_after_HS5 >
    1.01 b_after_HS4) and to the nearest HS5 bridge segment (newbr_HS5).
B4. HS5-source steady flow share (|q|/Q, as seq_flowpaths_v3 A; steady QC gated, QC record stored) summed over segments within
    2 m in-plane of each sensor, after_HS4 vs after_HS5.

## Outputs
`out/fbg_structures_v1/`: A_logged.csv, A_faults.csv, B_offplane.csv, B_paths.csv, B_hs5.csv, summary.json (with `qc`: settings,
steady checks, projection check). Frozen with chattr +i and a manifest line.
