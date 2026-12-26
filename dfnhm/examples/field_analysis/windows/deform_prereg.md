# Deformation (FBG strain) vs shear-zone family and vs model bridges (26 Dec 2026, descriptive, pre-registered readings)

Requested by Bernard (01:12, "ok" to checks 2 then 1 of the list sent at 01:10). Written and committed before any strain value is
computed. Data: FBG strain records of FBS1-3 (20 sensors each; file identical in all six HS archives; extracted copy verified against
/mnt/user-data/uploads/HS3.zip, SHA-256 9a3c169f4ec264ac...; read with h5py), injection protocols of the six stimulations (same archives),
FBS structure logs (uploads FBS1/2/3_structures.txt; types "S1 Shear-zone" and "S3 Shear-zone"), borehole trajectories (gts_geom).

## Definitions
- Injection window of stimulation h: first to last sample with cleaned_flow_lpm > 0.5 L/min in its injection protocol.
- Residual strain of sensor s for stimulation h: d_eps = median(strain in [t_end + 1 h, t_end + 2 h]) - median(strain in [t_start - 1 h,
  t_start]) (microstrain; sign as recorded). Screening: a sensor-stimulation is dropped if either window has < 50 % finite samples or
  if the pre window has a standard deviation > 20 microstrain (noisy or drifting).
- Sensor gauge: from halfway to the previous sensor to halfway to the next (first and last: symmetric). Family: S1 if an "S1 Shear-zone"
  depth of that borehole lies in the gauge, S3 if an "S3 Shear-zone" depth does, "both" if both (reported, not used in the comparison),
  else "none".
- Distance of a sensor to stimulation h: 3D distance from the gauge midpoint to the injection interval midpoint (interval_midpoints.csv).

## Check 2 (primary): residual opening at S1 vs S3 crossings
Sensor-stimulation pairs within 20 m of the stimulated interval. Statistic: |d_eps|. Per stimulation: median |d_eps| of S1 and of S3
sensors; pooled: Mann-Whitney S1 vs S3 over all sensor-stimulation pairs, and the ratio of medians. Reading: S1 LARGER if pooled p < 0.05,
ratio > 1 and the S1 median exceeds the S3 median in >= 4 of the stimulations with both families present; S3 LARGER mirror; else NO
DIFFERENCE. Descriptive: residual strain per seismic moment (|d_eps| median over sensors within 20 m divided by the stimulation's
summed M0 from seis2_v1) by stimulation family (S1 vs S3 injection).

## Check 1 (conditional): residual strain near model bridges
Sensors whose gauge midpoint lies within 3 m of the model section (site_geom plane), projected to model coordinates (translation fitted
on the interval positions: site_geom intervals -> fw.Z.XY). Run only if >= 10 such sensors; else NOT EVALUABLE. Per sensor:
|d_eps|max = maximum |d_eps| over the six stimulations; per network: Spearman rho between |d_eps|max and the 2D distance to the nearest
bridge segment (K9o, as seis2). Reading: STRAIN CONCENTRATES NEAR BRIDGES if the median rho over the 9 networks <= -0.3 and rho < 0 in
>= 7/9; OPPOSITE if median >= 0.3 and rho > 0 in >= 7/9; else NO CLEAR RELATION.

Script: deform_v1.py -> out/deform_v1/.
