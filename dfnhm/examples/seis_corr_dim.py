"""Correlation dimension D2 of the ISC induced seismicity (catalogue: data/seismic_catalogue_viewer.csv, 4342 events HS1-HS8).
Grassberger-Procaccia correlation integral over all event pairs (no edge correction: the clouds lie well inside the monitored volume).
Sets: 3D locations; 2D = projection onto the model section plane (dip 41 deg towards 303 deg, same Vt and c0 as the site model), using
events within the 10 m model slab (|n| <= 5 m). All events pooled and per stimulation (>= 300 events). Fit from 0.3 m to half the cloud's radius of gyration
(lower bound above the tight relative-location spacing, upper bound below cloud-size saturation). Bootstrap (events resampled) for 10-90% ranges."""
import json, os, numpy as np, pandas as pd
from scipy.spatial import cKDTree
H = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(H))
g = json.load(open(f'{ROOT}/dfnhm/field/site_geom.json')); c0, Vt = np.array(g['c0']), np.array(g['Vt'])
d = pd.read_csv(f'{ROOT}/data/seismic_catalogue_viewer.csv'); X = d[['x', 'y', 'z']].values; U = (X - c0) @ Vt.T
R = np.geomspace(0.1, 30, 40)
def C(P):
    t = cKDTree(P); n = len(P); return np.array([(t.count_neighbors(t, r) - n) / (n * (n - 1)) for r in R])
def D2(P, nboot=40, seed=0):
    rg = np.sqrt(((P - P.mean(0))**2).sum(1).mean()); FIT = (R >= 0.3) & (R <= 0.5 * rg)      # fit range scaled to each cloud
    rng = np.random.default_rng(seed); c = C(P); m = np.polyfit(np.log10(R[FIT]), np.log10(c[FIT]), 1)[0]
    bs = []
    for _ in range(nboot):
        Q = P[rng.integers(0, len(P), len(P))]; Q = Q + rng.normal(0, 1e-3, Q.shape)   # jitter: duplicates from resampling
        cb = C(Q); bs.append(np.polyfit(np.log10(R[FIT]), np.log10(cb[FIT]), 1)[0])
    return m, np.percentile(bs, 10), np.percentile(bs, 90), c, 0.5 * rg
slab = np.abs(U[:, 2]) <= 5; out = {}
groups = [('all', np.ones(len(d), bool))] + [(h, (d.hs == h).values) for h in ('HS4', 'HS5', 'HS8')]
for nm, m in groups:
    for dim, P in (('3D', X[m]), ('2D section', U[m & slab, :2])):
        r = D2(P); out[f'{nm} {dim}'] = dict(n=int(len(P)), D2=r[0], p10=r[1], p90=r[2], C=r[3].tolist(), fit=[0.3, r[4]])
        print(f'{nm:4s} {dim:10s} n {len(P):5d}  fit 0.3-{r[4]:.1f} m  D2 = {r[0]:.2f} [{r[1]:.2f}, {r[2]:.2f}]', flush=True)
json.dump(dict(r=R.tolist(), sets=out, slab_fraction=float(slab.mean())), open(f'{H}/out/concept_campaign/corr_dim/seismicity.json', 'w'))
