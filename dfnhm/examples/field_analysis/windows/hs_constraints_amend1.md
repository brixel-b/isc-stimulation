# Amendment 1 to hs_constraints_prereg.md (31 Dec 2026): part F with borehole geometry (hs_fbg_v2)

Logged and committed before running hs_fbg_v2.py. Descriptive, like part F.

Why: rule F ranked FBG sensors by size of change and used no geometry, because none was in the repository. Bernard's request
(30 Dec) was the strain at the sensors nearest PRP1-2 and PRP2-2. Bernard supplied the borehole geometry on 30 Dec 2026 (files
FBS, GEO, INJ, PRP, SBH and a read-me: collar Easting, Northing, Elevation [m], length [m], diameter [mm], azimuth [deg],
upward gradient [deg]), copied unchanged to `isc_in/src/data/borehole_geometry_v1/`.

Geometry check (done before this amendment, no strain data read): straight-line traces from these files reproduce the GTS viewer
traces used for `interval_midpoints.csv` (collars and directions identical to 0.01 m / 0.001), with the viewer frame
x = E - 667400, y = N - 158800, z = Z - 1700. So interval midpoints and sensors are placed in one frame.

Rules for hs_fbg_v2:
1. Sensor position = collar + d * (cos g sin a, cos g cos a, sin g), with d the sensor depth from the FBG file (taken as
   along-hole length from the collar), a the azimuth and g the upward gradient of its borehole (straight hole).
2. Distance of each of the 60 sensors to the midpoints of PRP1-2, PRP2-2 (interval_midpoints.csv) and to the HS5 injection
   interval INJ1-3 (hs_injection_points.csv, HS5 row).
3. The 3 nearest sensors to PRP1-2 and the 3 nearest to PRP2-2 are reported with distance, strain onset (from hs_fbg_v1
   sensors.csv), PRP onset (hs_fbg_v1 summary.json), largest change, and lasting offset = median strain change over the last
   30 min of the 08:00-17:00 window (after HS5 shut-in) relative to the pre-injection baseline. Ties in distance broken by
   (borehole, sensor) number.
4. For all 60 sensors: largest |change| and lasting offset against distance to INJ1-3 (descriptive; no fit).
5. Inputs are the frozen hs_fbg_v1 outputs (traces.npz, sensors.csv, summary.json); no raw file is re-read.

Correction logged: the 31 Dec docs called the size ranking in hs_fbg_v1 a departure from rule F. It was not: rule F asked for it.
The mismatch was between rule F and Bernard's request.
