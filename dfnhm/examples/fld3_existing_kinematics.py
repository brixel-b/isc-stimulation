"""Descriptive (post hoc, not pre-registered): same kinematics for the 36 paired EXISTING links (data/cri_paired_D.csv) from the POST raw records.
  dpQ600 : median dp over 540-660 s (60-s running median, baseline = median of first 30 s) / Q_post  [kPa per mL/min]
  t_det  : first time the 60-s running median exceeds 3 x post_sigma and stays above for the next 300 s  [s]
  r      : 3D distance between interval midpoints [m];  D_det = r^2 / (4 t_det)  [m2/s], an order-of-magnitude speed only
Caveat: t_det depends on the source rate (detection threshold is absolute), so D_det is biased fast for high-rate sources."""
import os, sys, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import fld3 as F
OUT = 'out/fld3_gained_kin/existing_kinematics.csv'; assert not os.path.exists(OUT)
P = pd.read_csv('out/fld3/pairs.csv'); C = pd.read_csv('../../data/cri_paired_D.csv')
G = C[['source', 'obs', 'post_test', 'Qpost']].merge(P[['source', 'obs', 'post_sigma', 'tstar']], on=['source', 'obs'], how='left')
M = pd.read_csv('../../data/interval_midpoints.csv', index_col=0)
rows = []
for r in G.itertuples():
    D = F.load('post', r.source, r.post_test); t, x = D[r.obs]; x = x - np.nanmedian(x[t <= 30]); xs = F.rmed(x, 60)
    w = (t >= 540) & (t <= 660); dp600 = float(np.nanmedian(xs[w])) if w.any() else np.nan
    thr = 3 * r.post_sigma; above = xs > thr; td = np.nan
    for i in np.where(above)[0]:
        j = (t >= t[i]) & (t <= t[i] + 300)
        if np.all(above[j]): td = float(t[i]); break
    rr = float(np.linalg.norm(M.loc[r.source].values - M.loc[r.obs].values))
    rows.append(dict(source=r.source, obs=r.obs, Qpost=r.Qpost, tstar=r.tstar, r_m=rr, dp600_kPa=dp600, dpQ600=dp600 / r.Qpost, t_det_s=td,
                     D_det=rr ** 2 / (4 * td) if td and np.isfinite(td) else np.nan))
R = pd.DataFrame(rows); R.to_csv(OUT, index=False); print(R.round(4).to_string())
