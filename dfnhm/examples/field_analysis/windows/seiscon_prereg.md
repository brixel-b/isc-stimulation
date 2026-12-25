# Seismicity and constrictions: path-proximal events vs model bottlenecks (26 Dec 2026, descriptive, pre-registered readings)

Requested by Bernard (00:50); design choices approved by Bernard (00:5x): Q1, Q2 and Q3; corridor widths X = 1, 2, 3, 5 m with 3 m
primary; Q1 on the 19 CS pairs. Written and committed before any output.

## Inputs
- Field: stimulation events (isc_in/src/data/seismic_catalogue_viewer.csv, events with a magnitude), interval midpoints
  (isc_in/src/data/interval_midpoints.csv). Path-proximal count N(X) = events within X m (3D) of the straight source-receiver segment.
- Field pairs (Q1): the 19 CS pairs from 4 sources (audit/inputs_amend1/cs_a1_quick.csv, shape SAME or SIMILAR).
- Model: G1 field-like networks 27, 59, 87, 194, 199, 202, 218, 231, 247; states pre' and GK9o (out/scen_gk9_v25/v16u8/seg_<seed>.npz).
  The K9o bridges are placed geometrically (widest paths), not from seismicity; G opens the stimulated intervals. Events in model
  coordinates: sitesec.EV (events within +-3 m of the section, projected; as scenario K2).
- Widest-path bottleneck of a pair: minimum log T segment on the max-min path between the two intervals (maximum spanning tree; packed
  borehole segments infinitely conductive), as localind_v1 and fig_constriction.

## Q1 (field pairs): is the path-proximal event count associated with the opening of the pair's bottleneck?
Per network: Spearman rho over the 19 pairs between N(X) and Delta log T_b = log T_b(GK9o) - log T_b(pre') (the pair's widest-path
bottleneck in each state). Primary X = 3 m. Reading: ASSOCIATED if the median rho over networks >= 0.3 and rho > 0 in >= 7/9 networks;
INVERSE if median <= -0.3 and rho < 0 in >= 7/9; else NO CLEAR ASSOCIATION. Other X descriptive. Also reported: the same with the
field Delta log D (CS) instead of the model quantity, for reference.

## Q2 (model): do pre-stimulation bottlenecks lie closer to events than other segments on the same path?
All model pairs (Model.pairs) whose pre widest path exists. For each pair: d_b = 2D distance from the bottleneck segment midpoint to the
nearest event; null = the non-borehole segments of the same path whose distance from the source is within +-2 m of the bottleneck's
(distance-matched, controls for events clustering around the injection intervals); pair statistic z = 1 if d_b < median null distance,
0 if greater (ties and pairs with < 3 null segments dropped). Per network: f = mean z, two-sided sign-test p. Reading: BOTTLENECKS
NEARER EVENTS if the median f >= 0.6 and p < 0.05 with f > 0.5 in >= 7/9 networks; FARTHER if median f <= 0.4 and p < 0.05 with
f < 0.5 in >= 7/9; else NO DIFFERENCE.

## Q3 (model): opened in place vs by-passed
Among the Q2 pairs whose bottleneck changed (Delta log T_b > 0.05): OPENED IN PLACE = the pre bottleneck segment's own log T rose by
> 0.05 and it is still on the post widest path; BY-PASSED = the pre bottleneck segment is not on the post widest path. Compare d_b
between the groups per network (AUC = P(d_opened < d_bypassed)); networks with < 5 pairs in either group excluded. Reading: OPENED
NEARER if the median AUC >= 0.6 and AUC > 0.5 in >= 7/9 included networks (or all, if fewer than 9 are included); BY-PASSED NEARER
mirror (<= 0.4); else NO DIFFERENCE.

Script: seiscon_v1.py -> out/seiscon_v1/ (per-network JSON and summary).
