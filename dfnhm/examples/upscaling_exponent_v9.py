"""Pre-registered 4 Dec 2026 15:20: power-averaging (upscaling) exponent of the stimulation, after de Dreuzy et al. (2012, JGR 117, B11207).
R_N = log10(K_post/K_pre) from B1 permeameter steady flow (head fixed on two opposite faces, others no-flow), held-out realisations 27-50,
x and y, targeted zones and control. f(w) = log10(M_w(T_post)/M_w(T_pre)), M_w = length-weighted power mean of segment T = b^3/12
(non-borehole segments). w* solves f(w*) = R_N on [-1, 1]. Writes out/concept_campaign/upscaling_exponent_v9.{csv,txt}."""
import os, sys, json, numpy as np, pandas as pd, scipy.sparse as sp, scipy.sparse.linalg as spl
from scipy.sparse.csgraph import connected_components
HERE = os.path.dirname(os.path.abspath(__file__)); CFG = json.load(open(os.path.join(HERE, 'v9_best_config.json')))
os.environ.update({**CFG['network_env'], **CFG['stimulation_env'], 'OPEN_MODE': 'patch'}); sys.argv = ['x']
sys.path[:0] = [HERE, os.path.dirname(HERE)]
import sitesec as SS
OUT = 'out/concept_campaign'; LFLOOR = 1e-6; W = np.linspace(-1, 1, 401)
def steady(net, C, dn, dv):
    n = len(net.nodes); i, j = net.seg_i, net.seg_j
    G = sp.coo_matrix((np.ones(len(i)), (i, j)), shape=(n, n)); nc, lab = connected_components(G, directed=False)
    has = np.zeros(nc, bool); has[lab[dn]] = True; act = has[lab]; isd = np.zeros(n, bool); isd[dn] = True; free = act & ~isd
    A = sp.coo_matrix((np.r_[C, C, -C, -C], (np.r_[i, j, i, j], np.r_[i, j, j, i])), shape=(n, n)).tocsr()
    p = np.full(n, np.nan); p[dn] = dv; fi = np.where(free)[0]; p[fi] = spl.spsolve(A[fi][:, fi].tocsc(), -A[fi][:, dn] @ np.asarray(dv, float))
    return np.nan_to_num(C * (p[i] - p[j]))
def keq(S, b):
    m = S['model']; net = m.net; C = b ** 3 / (12 * m.fluid.mu) / np.maximum(net.seg_len, LFLOOR)
    x, y = net.nodes[:, 0], net.nodes[:, 1]; o = np.asarray(net.outer_nodes); out = {}
    for d, (lo, hi) in {'x': (o[x[o] < 1e-6], o[x[o] > SS.L - 1e-6]), 'y': (o[y[o] < 1e-6], o[y[o] > SS.L - 1e-6])}.items():
        qe = steady(net, C, np.r_[lo, hi], np.r_[np.ones(len(lo)), np.zeros(len(hi))]); out[d] = float(np.sum(np.abs(qe[np.isin(net.seg_i, lo) | np.isin(net.seg_j, lo)])))
    return out
def logpm(T, L, w):
    lt = np.log(T)
    if abs(w) < 1e-9: return np.sum(L * lt) / np.sum(L) / np.log(10)
    a = w * lt; mx = a.max(); return (mx + np.log(np.sum(L * np.exp(a - mx)) / np.sum(L))) / w / np.log(10)
rows = []
for sd in range(27, 51):
    S = SS.setup(sd); dl, _ = SS.v8_solve(S); net = S['model'].net; ok = ~S['bh']; L = net.seg_len[ok]
    b0, _ = SS.insitu(S, S['bz']); K0 = keq(S, b0); T0 = (b0 ** 3 / 12)[ok]
    for place, key in (('real', 'targeted'), ('misplaced', 'control')):
        b1, _ = SS.insitu(S, SS.v8_apply(S, dl, place, upto='HS1')); K1 = keq(S, b1); T1 = (b1 ** 3 / 12)[ok]
        f = np.array([logpm(T1, L, w) - logpm(T0, L, w) for w in W])
        for d in ('x', 'y'):
            RN = np.log10(K1[d] / K0[d]); g = f - RN; cr = np.where(np.sign(g[:-1]) != np.sign(g[1:]))[0]
            if len(cr): k = cr[0]; ws = W[k] - g[k] * (W[k + 1] - W[k]) / (g[k + 1] - g[k]); lab = ''
            else: ws = np.nan; lab = '<-1' if (g[0] > 0) == (f[-1] > f[0]) else '>1'
            rows.append(dict(seed=sd, set=key, dir=d, R_N=RN, f_m1=f[0], f_0=f[200], f_p1=f[-1], w_star=ws, w_label=lab,
                             frac_changed=float(np.mean(np.abs(np.log10(T1 / T0)) > 0.01)), f_monotone=bool(np.all(np.diff(f) >= -1e-12) or np.all(np.diff(f) <= 1e-12))))
    print(sd, flush=True)
D = pd.DataFrame(rows); D.to_csv(f'{OUT}/upscaling_exponent_v9.csv', index=False)
Lr = []
for key, G in D.groupby('set'):
    w = G.w_star.dropna(); Lr.append(f'{key}: n {len(G)} (24 realisations x 2 directions); R_N median {G.R_N.median():+.3f}; f(-1) {G.f_m1.median():+.3f}, f(0) {G.f_0.median():+.3f}, f(+1) {G.f_p1.median():+.3f}; '
              f'w* found in {len(w)}: median {w.median():+.2f} [16-84 %: {w.quantile(.16):+.2f}, {w.quantile(.84):+.2f}]; no crossing: {G.w_label.value_counts().to_dict()}; '
              f'f monotone in {int(G.f_monotone.sum())}/{len(G)}; segments changed by > 0.01 log: median {G.frac_changed.median():.1%}')
open(f'{OUT}/upscaling_exponent_v9.txt', 'w').write('\n'.join(Lr) + '\n'); print('\n'.join(Lr))
