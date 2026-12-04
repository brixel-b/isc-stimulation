"""Q2b (post-hoc; definitions and equations logged 3 Dec 2026 22:50 before computing): community-aligned backbone and flow channelling.
Steady flow. B1: unit head drop between opposite faces (x and y), no flow on the other faces. B2: injection at each cross-hole source
interval, head 0 on the outer boundary. Backbone: segments with |q_e| >= 1e-6 Q_in (dead ends carry no steady flow).
Fracture exchange flow Q_f = 1/2 sum_nodes |net flow of f at node|; d_Q = (1/A)(sum L_f Q_f)^2 / sum L_f Q_f^2; d_Q/P21 (Maillot et al. 2016, 2D form).
24 held-out realisations, pre vs after HS1, targeted zones (v9) and control: other fault zone (C1)."""
import os, sys, numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
os.environ.update(dict(SITE_L='80', SITE_DX='0.5', SUB='1', R_INT='0.5', SS_M='1e-7', FIT_WINDOWS='1', TAPER_R='0', SEG_RULES='1', BC='edge', MATCH_SRC_DP='0',
                       FIT_PROTO='v13', TSTRUCT='m14', DSCALE='1', HS1Z='', M14_SHIFT='4.0', RATE_FAC='4.0', LINE='1', LAM='5', OPEN_MODE='patch', TAG='_q2b'))
sys.argv = ['x']
import scipy.sparse as sp, scipy.sparse.linalg as spl
from scipy.sparse.csgraph import connected_components
import sitesec as SS
EPS = 1e-6; OUT = 'out/concept_campaign'
LFLOOR = float(os.environ.get('Q2B_LMIN', '1e-6')); OSUF = os.environ.get('Q2B_SUFFIX', '')   # archived run: 1e-6, ''
def steady(net, C, dir_nodes, dir_vals, q):
    """Solve sum_e C_e (p_i - p_j) = q_j with Dirichlet nodes; components without a Dirichlet node are excluded (p = nan, no flow)."""
    n = len(net.nodes); i, j = net.seg_i, net.seg_j
    G = sp.coo_matrix((np.ones(len(i)), (i, j)), shape=(n, n)); nc, lab = connected_components(G, directed=False)
    has = np.zeros(nc, bool); has[lab[dir_nodes]] = True; act = has[lab]
    isdir = np.zeros(n, bool); isdir[dir_nodes] = True; free = act & ~isdir
    A = sp.coo_matrix((np.r_[C, C, -C, -C], (np.r_[i, j, i, j], np.r_[i, j, j, i])), shape=(n, n)).tocsr()
    p = np.full(n, np.nan); p[dir_nodes] = dir_vals; fi = np.where(free)[0]
    rhs = q[fi] - A[fi][:, dir_nodes] @ np.asarray(dir_vals, float)
    p[fi] = spl.spsolve(A[fi][:, fi].tocsc(), rhs)
    qe = np.nan_to_num(C * (p[i] - p[j]))   # flow from i to j
    return p, qe, act
def indicators(net, qe, Qin, bh):
    L = net.seg_len; fid = net.seg_fid; i, j = net.seg_i, net.seg_j; ok = ~bh
    bb = (np.abs(qe) >= EPS * Qin) & ok
    # fracture exchange: per (fracture, node) net flow into node from the fracture's own segments
    keys = np.r_[fid[ok] * (len(net.nodes) + 1) + i[ok], fid[ok] * (len(net.nodes) + 1) + j[ok]]; val = np.r_[-qe[ok], qe[ok]]
    uk, inv = np.unique(keys, return_inverse=True); s = np.bincount(inv, weights=val); f_of = uk // (len(net.nodes) + 1)
    uf, finv = np.unique(f_of, return_inverse=True); Qf = 0.5 * np.bincount(finv, weights=np.abs(s))
    Lf = np.bincount(np.unique(fid[ok], return_inverse=True)[1], weights=L[ok]); fl = np.unique(fid[ok])
    Lf = pd.Series(Lf, index=fl).reindex(uf).values; A = SS.L ** 2; P21 = L[ok].sum() / A
    dQ = (np.sum(Lf * Qf)) ** 2 / np.sum(Lf * Qf ** 2) / A if np.sum(Lf * Qf ** 2) > 0 else np.nan
    return dict(bb_len=float(L[bb].sum()), bb_frac=int(len(np.unique(fid[bb]))), bb_share=float(L[bb].sum() / L[ok].sum()), dQ_P21=float(dQ / P21), Qin=float(Qin))
def run(S, bz):
    m = S['model']; net = m.net; b, _ = SS.insitu(S, bz); C = b ** 3 / (12 * m.fluid.mu) / np.maximum(net.seg_len, LFLOOR); bh = S['bh']
    x, y = net.nodes[:, 0], net.nodes[:, 1]; o = np.asarray(net.outer_nodes); tol = 1e-6; res = {}
    for d, (lo, hi) in {'x': (o[x[o] < tol], o[x[o] > SS.L - tol]), 'y': (o[y[o] < tol], o[y[o] > SS.L - tol])}.items():
        dn = np.r_[lo, hi]; p, qe, _ = steady(net, C, dn, np.r_[np.ones(len(lo)), np.zeros(len(hi))], np.zeros(len(net.nodes)))
        Qin = float(np.sum(np.abs(qe[np.isin(net.seg_i, lo) | np.isin(net.seg_j, lo)]))) or 1e-300
        res[f'B1{d}'] = indicators(net, qe, Qin, bh)
    for src in SS.SRC:
        q = np.zeros(len(net.nodes)); w = net.wells[src]; q[w] = 1.0
        p, qe, act = steady(net, C, o, np.zeros(len(o)), q)
        res[f'B2_{src}'] = indicators(net, qe, 1.0, bh) if act[w] else None
    return res
rows = []
for sd in range(27, 51):
    S = SS.setup(sd); dl, _ = SS.v8_solve(S); r0 = run(S, S['bz'])
    for place, key in (('real', 'v9'), ('misplaced', 'C1')):
        r1 = run(S, SS.v8_apply(S, dl, place, upto='HS1'))
        for prob in r0:
            if r0[prob] is None or r1[prob] is None: rows.append(dict(seed=sd, model=key, problem=prob, skipped=True)); continue
            rows.append(dict(seed=sd, model=key, problem=prob, skipped=False, **{f'{k}_pre': v for k, v in r0[prob].items()}, **{f'{k}_post': v for k, v in r1[prob].items()}))
    print(sd, flush=True)
D = pd.DataFrame(rows); D.to_csv(f'{OUT}/q2b_backbone{OSUF}.csv', index=False)
from scipy.stats import wilcoxon
Lr = [f"B2 skipped (source cluster without boundary): {int(D[(D.model == 'v9') & D.problem.str.startswith('B2')].skipped.sum())} of {int((D.model == 'v9').sum() - 2 * 24)} source-realisations"]
for grp, sel in (('B1 (x and y pooled)', D.problem.str.startswith('B1')), ('B2 (all sources pooled)', D.problem.str.startswith('B2') & ~D.skipped)):
    for key in ('v9', 'C1'):
        G = D[sel & (D.model == key)]
        for k, nm in (('Qin', 'flow (eq. permeability), dlog'), ('bb_len', 'backbone length (m)'), ('bb_frac', 'backbone fractures'), ('bb_share', 'backbone share of trace length'), ('dQ_P21', 'd_Q/P21 (lower = more channelled)')):
            a, b = G[f'{k}_pre'].astype(float), G[f'{k}_post'].astype(float)
            if k == 'Qin': ch = np.log10(b / a); txt = f'median dlog {ch.median():+.3f}'
            else: ch = (b - a) / a * 100; txt = f'{a.median():.3g} -> {b.median():.3g}, median change {ch.median():+.1f} %'
            nz = (b != a); p = wilcoxon(a[nz], b[nz])[1] if nz.sum() > 5 else np.nan
            Lr.append(f'{grp} {key} {nm}: {txt}; up in {int((b > a).sum())}/{len(a)}; Wilcoxon p {p:.2g}')
print('\n'.join(Lr)); open(f'{OUT}/q2b_backbone{OSUF}.txt', 'w').write('\n'.join(Lr) + '\n')
