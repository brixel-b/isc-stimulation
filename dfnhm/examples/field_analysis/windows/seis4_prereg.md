# seis4 — pre-registration (29 Dec 2026, 22:20)

Three tests of critical-path / aseismic-opening predictions for the induced seismicity. Written and committed before any of the
quantities below was computed (only file contents, counts and event-set coverage were looked at). Bernard tags
`seis4-prereg-20261229` later. Post hoc work is descriptive; amendments logged before use.

## Data
- Catalogue: isc_in/src/data/seismic_catalogue_viewer.csv (4342 located events; time_utc; x, y, z). ALL events are used (not the
  near-section subset Z.EV; see the 22:10 correction).
- Cross-hole responses during the stimulations: data/xhole_during_stim.csv (pre-registered 6 Dec): resp, t_arr_min (minutes after the
  injection flow first exceeds 1 L/min, from the protocol files).
- Flow start per HS for the catalogue clock: first time flow_Lmin > 1 in isc_in/src/data/hs_series/<HS>_injection.csv (time_utc).
- Injection points: isc_in/src/data/hs_injection_points.csv; interval midpoints: data/interval_midpoints.csv (same 3D frame).
- Model (S2 only): 9 field-like networks, post-stimulation (GK9o2m) widest paths of the 38 pairs and their bridged segments, as
  critbond_v2 / bridge_reach_v2; events projected into the model plane (site_geom.json), |off-plane| <= 5 m.

## S-T: does seismicity near a monitoring interval follow the pressure arrival there?
Prediction (bottlenecks open, largely aseismically, and pressure reaches the far side before it triggers events there): the first event
within R of a responding monitoring interval comes after the pressure arrival at that interval.
- Units: (HS, PRP interval) with resp == True (40). t_ev = first event of that HS within R = 3 m (3D) of the interval midpoint,
  minutes after flow start. Determinable if at least one such event.
- Statistic: share of determinable units with t_ev > t_arr. SUPPORTED if share >= 2/3 and one-sided binomial p < 0.05 (null 0.5);
  REVERSED if share <= 1/3 and p < 0.05 (seismicity leads the pressure); otherwise NOT SUPPORTED. Fewer than 10 determinable: UNDERPOWERED.
- Sensitivity: R = 2 and 5 m.

## S-D: are events concentrated downstream of the bridges along the post-stimulation widest paths?
Prediction: bridges open (aseismically) and seismicity occurs beyond them, on the side away from the source.
- Units: (network, pair). Events of that pair's HS within 2 m (in-plane, |off| <= 5 m) of the path polyline get an arc-length position s.
  Bridge window = [first, last] bridged segment along the path. Statistic: log((n_down + 0.5)/L_down) - log((n_up + 0.5)/L_up), with
  L the path length on each side. Null: the bridge window (same arc span) moved to 200 evenly spaced positions along the path; the unit's
  score is the percentile of the observed statistic in its null. Units with fewer than 5 events near the path are not determinable.
- Pooled: mean percentile over determinable units; 95 % interval by cluster bootstrap over networks (2000 draws, seed 20261229).
  SUPPORTED if the lower bound > 0.5; OPPOSITE if the upper bound < 0.5; otherwise NOT SUPPORTED.

## S-M: does event migration come in steps rather than as a smooth sqrt(t) front?
Prediction: as bottlenecks open in sequence, the seismic front jumps.
- Per HS: r = 3D distance of each event from the injection point, t = time after flow start (events with t > 0). Front F(t) = running
  maximum of r. Statistic J = largest single increment of F divided by its final value (largest jump share), ignoring the first 5 events.
- Null: 2000 synthetic catalogues with the same event times, r_i = a * sqrt(t_i) * U_i^(1/3) (uniform in a sphere growing as sqrt(t)),
  a = 95th percentile of r_i / sqrt(t_i) of the observed events. p = share of null J >= observed J.
- Per HS: STEPWISE if p < 0.05. Overall SUPPORTED if at least 4 of the 6 HS are STEPWISE; NOT SUPPORTED otherwise.
- Descriptive: exponent of the front, F proportional to t^(1/b), by log-log fit of F at the times it increases.

## Caveats stated before running
Event locations have metre-scale uncertainty; interval midpoints stand for packed intervals several metres long; the S-T clock
combines protocol (t_arr) and series (flow start) files; S-D depends on model bridges, which are a hypothesis and differ between
networks; S-M's null assumes a homogeneous sqrt(t) front, so a deviation can also reflect injection-rate steps (cycles).

## Outputs
windows/seis4.py -> out/seis4/ (st_units.csv, sd_units.csv, sm_hs.csv, summary.json); frozen with a manifest; results tag by Bernard.

## Clarification 1 (22:25, before running)
"(40)" in S-T counted every responding row of xhole_during_stim.csv, including the passive INJ rows ("inj1/inj2 (passive)"), which
have no single interval midpoint. S-T uses kind == "PRP" rows with resp == True only, as its text says; their number is reported.
