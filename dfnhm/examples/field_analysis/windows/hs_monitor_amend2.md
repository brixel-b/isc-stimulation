# hs_monitor amendment 2 (logged before use; Bernard 23:25 "Go with 1": cycle-by-cycle criterion)

31 Dec 2026, 00:15. Written after seeing the v1/v2 traces and results, so DESCRIPTIVE. Replaces rules 2-4 (and amendment 1);
rules 1, 5, 6, 7 of hs_monitor_prereg.md kept. Script hs_monitor_v3.py, outputs out/hs_monitor_v3/.

1. Injection periods: contiguous 10 s bins with cleaned flow >= 0.2 L/min, gaps < 2 min merged, periods shorter than 5 min dropped.
   (The low-rate steps of cycle 1.1, below 0.1 L/min, are therefore not cycles here.) After-period k = end of injection period k to
   the start of period k+1, at most 30 min (to the end of the record for the last period).
2. Monitoring pressure p (kPa, 10 s bins). Noise s = SD of the 15 min before injection start after a linear detrend.
   Level at a time = median of the 1 min (6 bins) ending at that time (starting at it for period starts).
3. Per period k: rise_k = level(end of injection k) - level(start of injection k); fall_k = level(end of injection k) - level(end of
   after-period k).
4. Classes (per channel and stimulation):
   HYDRAULIC          in at least 2 periods: rise_k >= max(5 s, 5 kPa) and fall_k >= 0.3 rise_k;
   DEFORMATION-LIKE   otherwise, in at least 2 periods: rise_k <= -max(5 s, 5 kPa);
   NONE/UNCLEAR       otherwise.
   Per period: responding (rise and fall criteria met) yes/no; onset = first bin after the period start where p - level(start)
   >= 3 s for 3 consecutive bins (minutes after period start). Reported: first responding period, its onset, rise/peak in kPa.
5. Hydromechanical caveat (Bernard 23:25): a 'hydraulic' response here means flow-driven pressure communication through fractures that
   may be opening and shearing; no diffusivity is derived from it.
