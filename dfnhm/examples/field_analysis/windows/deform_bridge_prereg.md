# deform_bridge — pre-registration (29 Dec 2026, 16:45)

Is there more residual FBG deformation near the model bridges than elsewhere, and does it occur where there are no events (aseismic)?
Written and committed before any sensor-level strain was compared with bridge or event positions. Bernard tags
`deform-bridge-prereg-20261229` later. Anything decided after seeing results is descriptive; amendments logged before use.

## Already seen
deform_v1 (26 Dec) family-level aggregates and closestrain_v1 per-sensor strains near closing intervals; bridge_reach_v1 (bridges vs
event clouds). No comparison of strain with bridge positions has been made.

## Units and data
- Unit: (stimulation HS, FBG sensor) with kept == True in out/deform_v1/residual.csv (358 units, 6 HS). Response: |d_eps|, absolute residual
  strain change over that stimulation (microstrain); sign reported descriptively (sign convention unconfirmed).
- Sensor position: gauge midpoint (out/deform_v1/sensors.csv) projected into the model plane with site_geom.json (c0, Vt; in-plane
  coordinates (u2, -u1) + the model SHIFT, checked to reproduce interval positions exactly). Units with |off-plane distance| > 5 m are
  excluded (primary); no exclusion as sensitivity.
- Bridge proximity B (0-1): share of the 9 field-like networks in which a bridged segment (K9o2 log aperture rise > 0.3, not borehole) on the
  post-stimulation widest path of any pair of that HS (graph and tie rule as critbond_v2) lies within R = 2 m (in-plane) of the sensor.
  Sensitivity R = 1 and 3 m.
- Event proximity: number of that HS's events (Z.EV[hs]) within R in-plane; "no events" = 0.
- Stratum: HS x distance from the injection interval (column dist of residual.csv, 3D), bins of 5 m.

## Hypotheses and criteria
Statistic: difference in median |d_eps| between bridge-near units (B >= 0.5) and bridge-far units (B = 0). Null: 5000 permutations of
|d_eps| within strata (seed 20261229); one-sided p (near > far).
- **D1 (deformation at bridges).** All units. SUPPORTED if near median > far median and p < 0.05; NOT SUPPORTED if p >= 0.05; report
  UNDERPOWERED if fewer than 10 bridge-near units.
- **D2 (aseismic deformation at bridges).** Only units with no event of that HS within R. Same criterion.
Readings: D1 and D2 supported = deformation at bridges, also without events (aseismic opening at bottlenecks). D1 supported, D2 not =
deformation at bridges only where seismic. Neither = no FBG evidence for bridge locations.

## Caveats stated before running
FBG measures axial strain along FBS1-3 at ~1-3 m gauges, 2-4 m off the model plane; bridges are a model hypothesis that differs between
networks; residual strain mixes elastic, thermal and permanent components; distance to injection confounds (handled by strata).

## Outputs
windows/deform_bridge.py -> out/deform_bridge/ (units.csv, summary.json); frozen with a manifest; results commit tagged by Bernard.
