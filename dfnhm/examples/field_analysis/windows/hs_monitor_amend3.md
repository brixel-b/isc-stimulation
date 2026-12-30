# hs_monitor amendment 3 (31 Dec 2026, 00:12; Bernard "ok"), logged before running hs_monitor_v4.py

Written after seeing the per-stimulation check pages (hs_check_*_v1), so DESCRIPTIVE. Replaces rules 3-4 of amendment 2; its rules
1, 2, 5 are kept. Script hs_monitor_v4.py, outputs out/hs_monitor_v4/. hs_monitor_v3 stays as the record.

Why: (a) in HS2 period 3 (the longest, highest-pressure period) the 1-min level at a period boundary is missing in all eight channels
(data gap), so that period was never scored; (b) the fall-after condition rejected responses where pressure stayed high after injection
because the well was shut in, not bled off (e.g. HS8 PRP3-2 +346 kPa); (c) sub-kPa signals (SBH4) and 2-3 kPa rises were below the
5 kPa floor and not reported at all; (d) "deformation-like" implied a mechanism.

1. Level at a boundary: as before (median of 6 bins); if all 6 are missing, the median of the nearest 6-bin window with data within
   5 min (searching outward from the boundary); else the period is marked 'gap' and not scored.
2. Drift guard: drift_k = slope of the level over the 10 min before the period start x period duration (0 if fewer than 30 valid bins).
   Net rise_k = rise_k - drift_k.
3. Responding period: net rise_k >= thr = max(5 SD, 5 kPa). No fall condition. Each responding period is labelled 'bled off' if
   fall_k >= 0.3 rise_k, else 'held'.
4. Small period: not responding, net rise_k >= 5 SD (no 5 kPa floor).
5. Classes per channel and stimulation, in order: HYDRAULIC (>= 2 responding periods); SMALL (>= 2 periods responding or small);
   PRESSURE DROP (>= 2 periods with net rise_k <= -thr); NONE.
6. Reported per channel: number of responding / small / held periods, first responding (or small) period, its onset (first bin with
   p - level(start) >= 3 SD for 3 bins, minutes after the period start) and its net rise.
7. Downstream: comparison with January/March and the model as in v3 (category "during" = HYDRAULIC); hs_constraints rerun as
   hs_constraints_v2 on hs_monitor_v4 (parts C, D, E; A and B unchanged by construction but recomputed). Bernard's marks on the new
   check pages are logged as corrections and do not overwrite hs_monitor_v4.
