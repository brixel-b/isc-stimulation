# Near-field closure vs residual FBG strain (26 Dec 2026, descriptive; Bernard 01:20 "sure")

Question: do the three non-stimulated intervals that lost transmissivity (adopted refit: INJ2-5 -0.70, PRP1-1 -0.49, INJ2-2 -0.30 log)
sit where the rock was left in residual compression? Written before looking at any per-sensor residual strain (deform_v1 printed only
family-level aggregates).
- Intervals: the non-stimulated intervals with a refit value (out/pr/intervals.csv, stimulated == False). Closing = Delta log T <= -0.3
  (the 3 above); others = the rest.
- Strain: residual strain per sensor and stimulation from out/deform_v1/residual.csv (kept rows); cumulative residual strain of a
  sensor = sum over the six stimulations. Sign as recorded; positive is taken as extension (FBG convention, not stated in the readme:
  an assumption).
- Per interval: sensors with gauge midpoint within 5 m (3D) of the interval midpoint; statistic = median cumulative residual strain of
  those sensors (intervals with no sensor within 5 m are reported as not evaluable; a 10 m radius is reported as sensitivity).
- Reading: CONSISTENT WITH COMPRESSIVE CLOSURE if every evaluable closing interval has a negative statistic and each is below the
  median statistic of the other non-stimulated intervals; CONTRADICTS if every evaluable closing interval has a positive statistic above
  that median; else INCONCLUSIVE. With at most 3 closing intervals this is descriptive only.
Script: closestrain_v1.py -> out/closestrain_v1.json.
