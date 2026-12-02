"""Network-scale constitutive law for cross-hole diffusivity: D1^(1/3) = D0^(1/3) + D*^(1/3) on links whose path was hit
by the stimulation (path-proximal seismicity, events within W of the source-receiver line), D1 = D0 otherwise."""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]  # project root
import json, numpy as np, pandas as pd
from scipy.optimize import minimize_scalar, minimize
DATA = str(_ROOT / "data") + ''; W = 3.0
M = pd.read_csv(f'{DATA}/interval_midpoints.csv', index_col=0); cat = pd.read_csv(f'{DATA}/seismic_catalogue_viewer.csv').dropna(subset=['MA'])
X = cat[['x', 'y', 'z']].values.astype(float); P = pd.read_csv(f'{DATA}/cri_paired_D.csv')
def corridor_n(a, b, w=W):
    A, B = M.loc[a, ['x', 'y', 'z']].values.astype(float), M.loc[b, ['x', 'y', 'z']].values.astype(float); v = B - A
    s = np.clip((X - A) @ v / (v @ v), 0, 1); return int((np.linalg.norm(X - (A + s[:, None] * v), axis=1) < w).sum())
P['N'] = [corridor_n(a, b) for a, b in zip(P.source, P.obs)]
d0, d1, N = np.log10(P.D0.values), np.log10(P.D1.values), P.N.values; n = len(P)
law = lambda d0, a: 3 * np.log10(10 ** (d0 / 3) + a)            # a = D*^(1/3)
def sse(pred): return np.sum((d1 - pred) ** 2)
def aicc(s, k): return n * np.log(s / n) + 2 * k + 2 * k * (k + 1) / (n - k - 1)
res = {}
res['M0 no change'] = dict(sse=sse(d0), k=0)
f = minimize_scalar(lambda la: sse(law(d0, 10 ** la)), bounds=(-4, 1), method='bounded'); res['M1 uniform law'] = dict(sse=f.fun, k=1, Dstar=float(10 ** (3 * f.x)))
best = None
for nc in sorted(set(N)):
    hit = N >= nc
    if hit.sum() < 4 or (~hit).sum() < 4: continue
    g = minimize_scalar(lambda la: sse(np.where(hit, law(d0, 10 ** la), d0)), bounds=(-4, 1), method='bounded')
    if best is None or g.fun < best[1]: best = (nc, g.fun, g.x, hit.sum())
res['M2 hit/miss'] = dict(sse=best[1], k=2, Nc=int(best[0]), n_hit=int(best[3]), Dstar=float(10 ** (3 * best[2])))
best2 = None
for nc in sorted(set(N)):
    hit = N >= nc
    if hit.sum() < 4 or (~hit).sum() < 4: continue
    g = minimize(lambda p: sse(np.where(hit, law(d0, 10 ** p[0]), law(d0, 10 ** p[1]))), [-1, -2], method='Nelder-Mead')
    if best2 is None or g.fun < best2[1]: best2 = (nc, g.fun, g.x, hit.sum())
res['M3 hit/miss, two D*'] = dict(sse=best2[1], k=3, Nc=int(best2[0]), Dstar_hit=float(10 ** (3 * best2[2][0])), Dstar_miss=float(10 ** (3 * best2[2][1])))
g = minimize(lambda p: sse(law(d0, 10 ** p[0] * np.log10(1 + N) ** p[1] + 1e-9)), [-1, 1], method='Nelder-Mead')
res['M4 D*^(1/3) = c·log(1+N)^β'] = dict(sse=g.fun, k=2, c=float(10 ** g.x[0]), beta=float(g.x[1]))
for k_, v in res.items(): v['rms'] = float(np.sqrt(v['sse'] / n)); v['AICc'] = float(aicc(v['sse'], v['k']))
# permutation test for M2 (threshold re-optimised on each shuffle)
rng = np.random.default_rng(0); null = []
for _ in range(2000):
    Np = rng.permutation(N); b = np.inf
    for nc in sorted(set(Np)):
        hit = Np >= nc
        if hit.sum() < 4 or (~hit).sum() < 4: continue
        b = min(b, minimize_scalar(lambda la: sse(np.where(hit, law(d0, 10 ** la), d0)), bounds=(-4, 1), method='bounded').fun)
    null.append(b)
res['M2 hit/miss']['perm_p'] = float(np.mean(np.array(null) <= res['M2 hit/miss']['sse']))
# also M2 vs M1 improvement under shuffles
P['hit'] = N >= res['M2 hit/miss']['Nc']
for k_, v in res.items(): print(f"{k_:30s} k={v['k']} rms={v['rms']:.3f} AICc={v['AICc']:.1f}", {a: (round(b, 4) if isinstance(b, float) else b) for a, b in v.items() if a not in ('sse', 'k', 'rms', 'AICc')})
print('N per link: median', np.median(N), 'range', N.min(), N.max(), '| links with N=0:', int((N == 0).sum()))
print('mean dlogD hit vs miss:', round((d1 - d0)[P.hit].mean(), 2), round((d1 - d0)[~P.hit].mean(), 2))
json.dump({k: {a: b for a, b in v.items()} for k, v in res.items()}, open('netlaw_fit.json', 'w'), indent=1, default=float); P.to_csv('netlaw_links.csv', index=False)
