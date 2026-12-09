"""FS7: reach of stimulation-induced changes (field only; user request 9 Dec 2026 04:10; pre-registered before any run).
How far from the stimulated intervals do significant changes occur, at the single-hole (local) and cross-hole (network) scales?
Stimulated locations: midpoints of the six stimulated intervals (inj1p1-p5, inj2p1; aperture_all_intervals.stimulated), local 3D frame
(interval_midpoints.csv). Limitation: the stimulated patches are extended (seismic clouds); intervals are point proxies.
Distances: single-hole = interval midpoint to nearest stimulated midpoint (non-stimulated intervals, n = 10);
  cross-hole = closest point of the 3D segment between the pair's midpoints to the nearest stimulated midpoint (0 if an end is stimulated);
  usable pairs (n = 23).
Significance: single-hole |dlogk| > 1.96 se_d; cross-hole |dlogD_theis| > sqrt(ci_pre^2 + ci_post^2) (Theis 95% half-widths).
Reach: R = largest distance of a significant change (any sign), and of a significant increase; shares significant in bands
  {0}, (0,5], (5,10], >10 m.
Rules (decay): RA single-hole: Spearman rho(|dlogk|, d) <= -0.4 and one-sided permutation p < 0.05 (10000, seed 3) -> DECAYING;
  else NO DETECTABLE DECAY.  RB cross-hole: rho(|dlogD|, d) same rule (seed 4).
Descriptive: pressure reach during stimulation (xhole_during_stim.csv: largest distance of a responding PRP interval per HS; median).
  python fs7_reach.py -> figures_out/fs7_summary[_k].json + _rows.csv"""
import os, json, numpy as np, pandas as pd
from scipy.stats import spearmanr
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE); DA = '../../data'
A = pd.read_csv(f'{DA}/aperture_all_intervals.csv', index_col=0); M = pd.read_csv(f'{DA}/interval_midpoints.csv', index_col=0)
F = pd.read_csv(f'{DA}/cri_paired_D_v12.csv'); F = F[F.usable.astype(bool)].copy()
X = pd.read_csv(f'{DA}/xhole_during_stim.csv')
P = lambda k: M.loc[k, ['x', 'y', 'z']].values.astype(float)
ST = [k for k in A.index if A.stimulated[k]]; SP = np.array([P(k) for k in ST])
def dpt(p): return float(np.min(np.linalg.norm(SP - p, axis=1)))
def dseg(a, b):
    if a in ST or b in ST: return 0.0
    p, q = P(a), P(b); v = q - p; t = np.clip((SP - p) @ v / (v @ v), 0, 1); return float(np.min(np.linalg.norm(p + np.outer(t, v) - SP, axis=1)))
S = pd.DataFrame([dict(scale='single', id=k, d=dpt(P(k)), delta=A.dlogk[k], sig=abs(A.dlogk[k]) > 1.96 * A.se_d[k]) for k in A.index if not A.stimulated[k]])
C = pd.DataFrame([dict(scale='cross', id=f'{r.source}-{r.obs}', d=dseg(r.source, r.obs), delta=r.dlogD_theis,
                       sig=abs(r.dlogD_theis) > np.hypot(r.theis_ci_pre, r.theis_ci_post)) for r in F.itertuples()])
def rule(q, seed):
    y = q.delta.abs().values; r0 = spearmanr(y, q.d)[0]; rng = np.random.default_rng(seed)
    p = (sum(spearmanr(y, rng.permutation(q.d.values))[0] <= r0 for _ in range(10000)) + 1) / 10001
    return dict(rho=float(r0), p=float(p), n=len(q), verdict='DECAYING' if (r0 <= -0.4 and p < 0.05) else 'NO DETECTABLE DECAY')
def reach(q):
    b = pd.cut(q.d, [-0.01, 0.0, 5, 10, 1e9], labels=['0', '0-5', '5-10', '>10'])
    return dict(R_any=float(q[q.sig].d.max()) if q.sig.any() else 0.0, R_inc=float(q[q.sig & (q.delta > 0)].d.max()) if (q.sig & (q.delta > 0)).any() else 0.0,
                d_max=float(q.d.max()), bands={str(k): dict(n=int(len(g)), sig=int(g.sig.sum()), inc=int((g.sig & (g.delta > 0)).sum()), dec=int((g.sig & (g.delta < 0)).sum()))
                                               for k, g in q.groupby(b, observed=False)})
pr = X[(X.kind == 'PRP') & X.resp].groupby('hs').dist.max()
out = dict(stimulated=ST, single=dict(**rule(S, 3), **reach(S)), cross=dict(**rule(C, 4), **reach(C)),
           pressure_reach_during_stim=dict(per_hs={k: float(v) for k, v in pr.items()}, median=float(pr.median())))
st_ = 'figures_out/fs7_summary'; k = 1
while os.path.exists(st_ + '.json'): st_ = f'figures_out/fs7_summary_{k}'; k += 1
json.dump(out, open(st_ + '.json', 'w'), indent=1, default=float); pd.concat([S, C]).to_csv(st_ + '_rows.csv', index=False)
print(json.dumps(out, indent=1, default=float)); print('written', st_)
