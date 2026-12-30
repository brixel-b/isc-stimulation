# hs_monitor amendment 1 (logged before use; Bernard 23:21 "yes")

30 Dec 2026, 23:55. Written after seeing the traces of hs_monitor_v1 (hs_monitor_traces_v1.png), so the classification below is
informed by data and the analysis stays DESCRIPTIVE. Rules 1, 5, 6, 7 of hs_monitor_prereg.md are kept; rules 2-4 are replaced:

2'. Drift: a straight line through the median of the 15 min before injection start and the median of the last 30 min of the
    injection record is removed from each monitoring trace (10 s bins). r(t) = p(t) - line(t).
3'. Cycle correlation: Pearson correlation of r(t) with the injection pressure lagged by L = 0 to 30 min (10 s steps), over the
    window injection start to end of record. rho* = the correlation of largest magnitude, L* its lag. Residual scatter s = SD of
    r - (a + b * lagged injection pressure) at L* (least squares).
4'. Classes:
    HYDRAULIC          rho* >= 0.6, L* >= 10 s, and peak positive r >= 10 kPa + 3 s;
    DEFORMATION-LIKE   rho* <= -0.6 (any lag), or rho* >= 0.6 at L* = 0 (no lag at 10 s resolution) with peak >= 10 kPa + 3 s;
    DRIFT/OTHER        |rho*| < 0.6 but max |r| >= 10 kPa;
    NONE               otherwise.
    Onset (for HYDRAULIC): first 10 s bin after injection start where r >= 3 s for 3 consecutive bins.
Script hs_monitor_v2.py, outputs out/hs_monitor_v2/. v1 outputs stay frozen as the record of the registered screen.
