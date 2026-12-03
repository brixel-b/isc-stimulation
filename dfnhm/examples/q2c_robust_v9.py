"""Q2c robustness (post-hoc; definitions logged 3 Dec 2026 22:50 before computing). Usage: python q2c_robust_v9.py CASE
CASE: main (v9 main, eps 1e-4/1e-6/1e-8), noND, sig10, sig25 (sensitivity variants, seeds 27-42), nocontrast (R3: core T = trend at 5 cm).
Same steady-flow problems and indicators as q2b_backbone_v9.py."""
import os, sys, json, numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
CASE = sys.argv[1]
BASE = dict(SITE_L='80', SITE_DX='0.5', SUB='1', R_INT='0.5', SS_M='1e-7', FIT_WINDOWS='1', TAPER_R='0', SEG_RULES='1', BC='edge', MATCH_SRC_DP='0',
            FIT_PROTO='v13', TSTRUCT='m14', DSCALE='1', HS1Z='', M14_SHIFT='4.0', RATE_FAC='4.0', LINE='1', LAM='5', OPEN_MODE='patch', TAG='_q2c')
VAR = {'main': {}, 'noND': dict(M14_A='-8.86', M14_B='-1.35', M14_SIG='1.6', M14_SHIFT='3.5', LAM='6'), 'sig10': dict(M14_SIG='1.0', M14_SHIFT='3.5', LAM='6'),
       'sig25': dict(M14_SIG='2.5', M14_SHIFT='3.5', LAM='6'), 'nocontrast': dict(M14_CORE_S1='-6.28', M14_CORE_S3='-6.28'),
       'fam_sparse': dict(BG_P21='0.4'), 'fam_dense': dict(BG_P21='1.2'), 'fam_short': dict(BG_ALPHA='3.0'), 'fam_long': dict(BG_ALPHA='2.0')}   # Q2d families (logged 23:05)
SEEDS = range(27, 51) if CASE in ('main', 'nocontrast') or CASE.startswith('fam_') else range(27, 43)
EPSL = (1e-4, 1e-6, 1e-8) if CASE == 'main' else (1e-6,)
os.environ.update({**BASE, **VAR[CASE]}); sys.argv = ['x']
import scipy.sparse as sp, scipy.sparse.linalg as spl
from scipy.sparse.csgraph import connected_components
import sitesec as SS
EPS = 1e-6; OUT = 'out/concept_campaign'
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
def indicators(net, qe, Qin, bh, EPS=1e-6):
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
    m = S['model']; net = m.net; b, _ = SS.insitu(S, bz); C = b ** 3 / (12 * m.fluid.mu) / np.maximum(net.seg_len, 1e-6); bh = S['bh']
    x, y = net.nodes[:, 0], net.nodes[:, 1]; o = np.asarray(net.outer_nodes); tol = 1e-6; res = {}
    for d, (lo, hi) in {'x': (o[x[o] < tol], o[x[o] > SS.L - tol]), 'y': (o[y[o] < tol], o[y[o] > SS.L - tol])}.items():
        dn = np.r_[lo, hi]; p, qe, _ = steady(net, C, dn, np.r_[np.ones(len(lo)), np.zeros(len(hi))], np.zeros(len(net.nodes)))
        Qin = float(np.sum(np.abs(qe[np.isin(net.seg_i, lo) | np.isin(net.seg_j, lo)]))) or 1e-300
        res.update({f'B1{d}|{e:g}': indicators(net, qe, Qin, bh, e) for e in EPSL})
    for src in SS.SRC:
        q = np.zeros(len(net.nodes)); w = net.wells[src]; q[w] = 1.0
        p, qe, act = steady(net, C, o, np.zeros(len(o)), q)
        res.update({f'B2_{src}|{e:g}': (indicators(net, qe, 1.0, bh, e) if act[w] else None) for e in EPSL})
    return res
rows = []; dl_log = {}
for sd in SEEDS:
    S = SS.setup(sd); dl, _ = SS.v8_solve(S); dl_log[sd] = {k: float(v) for k, v in dl.items()}; r0 = run(S, S['bz'])
    for place, key in (('real', 'v9'), ('misplaced', 'C1')):
        r1 = run(S, SS.v8_apply(S, dl, place, upto='HS1'))
        for prob in r0:
            pr, e = prob.split('|')
            if r0[prob] is None or r1[prob] is None: rows.append(dict(seed=sd, model=key, problem=pr, eps=float(e), skipped=True)); continue
            rows.append(dict(seed=sd, model=key, problem=pr, eps=float(e), skipped=False, **{f'{k}_pre': v for k, v in r0[prob].items()}, **{f'{k}_post': v for k, v in r1[prob].items()}))
    print(CASE, sd, flush=True)
D = pd.DataFrame(rows); D.to_csv(f'out/concept_campaign/q2c_{CASE}.csv', index=False); json.dump(dl_log, open(f'out/concept_campaign/q2c_{CASE}_delta.json', 'w'))
from scipy.stats import wilcoxon
Lr = []
for e in EPSL:
    for grp, pre in (('B1', 'B1'), ('B2', 'B2')):
        for key in ('v9', 'C1'):
            G = D[(D.eps == e) & D.problem.str.startswith(pre) & ~D.skipped.astype(bool) & (D.model == key)]
            for k in ('Qin', 'bb_len', 'dQ_P21'):
                if grp == 'B2' and k == 'Qin': continue
                a, b = G[f'{k}_pre'].astype(float), G[f'{k}_post'].astype(float)
                ch = np.log10(b / a) if k == 'Qin' else (b - a) / a * 100; nz = b != a
                p = wilcoxon(a[nz], b[nz])[1] if nz.sum() > 5 else np.nan
                Lr.append(f'{CASE} eps {e:g} {grp} {key} {k}: median {"dlog" if k == "Qin" else "change %"} {ch.median():+.3g}; up {int((b > a).sum())}/{len(a)}; p {p:.2g}')
print('\n'.join(Lr)); open(f'out/concept_campaign/q2c_{CASE}.txt', 'w').write('\n'.join(Lr) + '\n')
