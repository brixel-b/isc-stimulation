"""Closed-edge (upward) boundary check (23 Dec 2026; framework v2, plan 12.B; Bernard 22:37).
A closed (no-flow) edge makes the pressure build up: the log-log slope of the Bourdet derivative tends to 1. For the Barker model the
derivative slope is 1 - n/2, i.e. at most 0.5 for the physical range n >= 1. Rule: after the derivative has first settled to a slope
< 0.5 (infinite-acting flow established), any later window of 0.3 log-time units (>= 4 binned points) with slope >= 0.75 before the
field window end te flags an upward (closed-boundary) signature. Applied unchanged to field and simulated records."""
import numpy as np
from dfnhm import derivfit as DF
SLOPE_SETTLE, SLOPE_UP, SPAN = 0.5, 0.75, 0.3
def up_early(tb, pb, ton, te):
    if not (np.isfinite(ton) and np.isfinite(te)): return False
    td, d = DF.bourdet(np.asarray(tb, float), np.asarray(pb, float)); k = (td >= ton) & (td <= te) & (d > 0)
    lt, ld = np.log10(td[k]), np.log10(d[k]); settled = False
    for i in range(len(lt)):
        j = (lt >= lt[i]) & (lt <= lt[i] + SPAN)
        if j.sum() < 4 or lt[j][-1] - lt[i] < 0.8 * SPAN: continue
        s = np.polyfit(lt[j], ld[j], 1)[0]
        if not settled:
            settled = s < SLOPE_SETTLE; continue
        if s >= SLOPE_UP: return True
    return False
