"""Pre-registered 4 Dec 2026 15:30: dissipation-weighted (first-order sensitivity) upscaling of the stimulation.
w_e = C_e dp_e^2 / sum C dp^2 = d ln K / d ln C_e (B1 permeameter). R_N = log10(K_post/K_pre); R_lin = sum w_pre dlog10 C;
R_lin_post with post shares; eta = R_N / R_lin. Held-out 27-50, x and y, targeted zones and control. Floor 1e-6 m (as Q2b)."""
import os, sys, json, numpy as np, pandas as pd, scipy.sparse as sp, scipy.sparse.linalg as spl
from scipy.sparse.csgraph import connected_components
from scipy.stats import wilcoxon
HERE = os.path.dirname(os.path.abspath(__file__)); CFG = json.load(open(os.path.join(HERE, 'v9_best_config.json')))
os.environ.update({**CFG['network_env'], **CFG['stimulation_env'], 'OPEN_MODE': 'patch'}); sys.argv = ['x']
sys.path[:0] = [HERE, os.path.dirname(HERE)]
import sitesec as SS
OUT = 'out/concept_campaign'; LFLOOR = 1e-6
def solve(net, C, dn, dv):
    n = len(net.nodes); i, j = net.seg_i, net.seg_j
    G = sp.coo_matrix((np.ones(len(i)), (i, j)), shape=(n, n)); nc, lab = connected_components(G, directed=False)
    has = np.zeros(nc, bool); has[lab[dn]] = True; act = has[lab]; isd = np.zeros(n, bool); isd[dn] = True; free = act & ~isd
    A = sp.coo_matrix((np.r_[C, C, -C, -C], (np.r_[i, j, i, j], np.r_[i, j, j, i])), shape=(n, n)).tocsr()
    p = np.full(n, np.nan); p[dn] = dv; fi = np.where(free)[0]; p[fi] = spl.spsolve(A[fi][:, fi].tocsc(), -A[fi][:, dn] @ np.asarray(dv, float))
    dp = np.nan_to_num(p[i] - p[j]); return dp
def state(S, b):
    m = S['model']; net = m.net; C = b ** 3 / (12 * m.fluid.mu) / np.maximum(net.seg_len, LFLOOR)
    x, y = net.nodes[:, 0], net.nodes[:, 1]; o = np.asarray(net.outer_nodes); out = {}
    for d, (lo, hi) in {'x': (o[x[o] < 1e-6], o[x[o] > SS.L - 1e-6]), 'y': (o[y[o] < 1e-6], o[y[o] > SS.L - 1e-6])}.items():
        dp = solve(net, C, np.r_[lo, hi], np.r_[np.ones(len(lo)), np.zeros(len(hi))]); E = C * dp ** 2
        out[d] = (E.sum(), E / E.sum())   # K = total dissipation for unit head drop
    return C, out
rows = []
for sd in range(27, 51):
    S = SS.setup(sd); dl, _ = SS.v8_solve(S); net = S['model'].net
    b0, _ = SS.insitu(S, S['bz']); C0, s0 = state(S, b0)
    for place, key in (('real', 'targeted'), ('misplaced', 'control')):
        b1, _ = SS.insitu(S, SS.v8_apply(S, dl, place, upto='HS1')); C1, s1 = state(S, b1); dlc = np.log10(C1 / C0); ch = np.abs(dlc) > 0.01
        for d in ('x', 'y'):
            K0, w0 = s0[d]; K1, w1 = s1[d]; RN = np.log10(K1 / K0); Rl = float(np.sum(w0 * dlc)); Rlp = float(np.sum(w1 * dlc))
            rows.append(dict(seed=sd, set=key, dir=d, R_N=RN, R_lin=Rl, R_lin_post=Rlp, R_trap=0.5 * (Rl + Rlp), eta=RN / Rl if Rl > 1e-6 else np.nan,
                             diss_share_changed_pre=float(w0[ch].sum()), diss_share_changed_post=float(w1[ch].sum()), len_share_changed=float(net.seg_len[ch].sum() / net.seg_len.sum())))
    print(sd, flush=True)
D = pd.DataFrame(rows); D.to_csv(f'{OUT}/dissipation_upscaling_v9.csv', index=False)
q = lambda s: f'{s.median():+.3f} [{s.quantile(.16):+.3f}, {s.quantile(.84):+.3f}]'
Lr = []
for key, G in D.groupby('set', sort=False):
    Lr.append(f'{key} (n {len(G)}): R_N {q(G.R_N)}; R_lin (pre shares) {q(G.R_lin)}; R_lin (post shares) {q(G.R_lin_post)}; trapezoid {q(G.R_trap)}; '
              f'eta = R_N/R_lin {q(G.eta.dropna())}; dissipation share of changed segments pre {G.diss_share_changed_pre.median():.1%}, post {G.diss_share_changed_post.median():.1%}; '
              f'their length share {G.len_share_changed.median():.1%}')
a = D[D.set == 'targeted'].set_index(['seed', 'dir']).eta; b = D[D.set == 'control'].set_index(['seed', 'dir']).eta; j = a.index.intersection(b.index)
k = a[j].notna() & b[j].notna(); Lr.append(f'eta targeted vs control (paired, n {k.sum()}): Wilcoxon p {wilcoxon(a[j][k], b[j][k])[1]:.3g}')
open(f'{OUT}/dissipation_upscaling_v9.txt', 'w').write('\n'.join(Lr) + '\n'); print('\n'.join(Lr))
