# fbg_allhs_prereg (31 Dec 2026): FBG strain during all six stimulations, as input for where each step acts

Committed before running `fbg_allhs_v1.py`. Bernard (01:38): "an HS-by-HS flow-back analysis, and the FBG check repeated for the other five
stimulations ... let's do it now". DESCRIPTIVE (HS5 already seen).

Inputs: FBG files FBG_FBS{1,2,3}_strain_all_experiments.mat from each stimulation archive (SHA-256 recorded; if the copies are identical one
is used), injection protocols (.dat) for t0 (first injection pressure >= 0.3 MPa) and end of record; sensor positions out/hs_fbg_v2
/sensor_positions.csv (geometry check of amendment 1); fault-zone mid-surfaces from Bernard's viewer (as fbg_structures; SHA-256 dd127f3bf855);
stimulated-interval midpoints (hs_injection_points.csv); responses during stimulation from hs_monitor_v4.

Per stimulation (window: t0 - 30 min to end of the injection record + 60 min; baseline: median of the 15 min before t0):
1. Per sensor: largest change, noise (SD of the detrended baseline), onset (|change| >= 5 SD for 3 samples), lasting offset (median of the
   last 30 min of the window), distance to the stimulated interval.
2. Lasting deformation: sensors with |offset| >= 20 x noise and >= 10 file units. Count and nearest/farthest distance.
3. Straddled fault zones: two sensors of the same borehole, at most 3 m apart along hole, both with lasting deformation and opposite signs,
   with a fault-zone mid-surface passing between them (opposite sides, both within 5 m); report the fault zone and the sensor pair.
4. Relation to the stimulated interval's fault zone (hs_injection_points zone) and to the intervals that responded hydraulically during
   that stimulation (hs_monitor_v4): distance from each responding interval to the nearest sensor with lasting deformation.
Output: out/fbg_allhs_v1/sensors.csv, straddles.csv, summary.json.
