"""Patch-scale tests 1-2 (pre-registered 2026-12-01 23:00). No transient runs."""
import os, pickle, numpy as np, pandas as pd, importlib
from multiprocessing import Pool
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from scipy.sparse.csgraph import connected_components
import perc_concept as PC
OUT = 'out/concept_campaign/patch_tests'; os.makedirs(OUT, exist_ok=True)
PATCH = ['inj1p1', 'inj1p2', 'inj1p3', 'inj1p4', 'inj1p5', 'inj2p1']; TC = 1e-8; RAD = (3.0, 5.0, 10.0)
class UF:
    def __init__(s, n): s.p = np.arange(n)
    def f(s, a):
        r = a
        while s.p[r] != r: r = s.p[r]
        while s.p[a] != r: s.p[a], a = r, s.p[a]
        return r
def invasion(net, T):
    """threshold-free backbone: lower the T threshold (invasion order); T_span = first left-right or top-bottom spanning; T_join per patch."""
    n = len(net.nodes); x, y = net.nodes[:, 0], net.nodes[:, 1]; Ld = x.max()
    side = {'L': x < 1, 'R': x > Ld - 1, 'B': y < 1, 'T': y > Ld - 1}
    uf = UF(n); flags = {k: v.copy() for k, v in side.items()}
    order = np.argsort(-T, kind='stable'); T_span = None; root_span = None; join = {}
    wells = {k: net.wells[k] for k in PATCH}
    for e in order:
        a, b = uf.f(net.seg_i[e]), uf.f(net.seg_j[e])
        if a != b:
            uf.p[b] = a
            for k in flags: flags[k][a] |= flags[k][b]
        if T_span is None and ((flags['L'][a] and flags['R'][a]) or (flags['B'][a] and flags['T'][a])): T_span = T[e]; root_span = a
        if T_span is not None:
            rs = uf.f(root_span)
            for k, w in wells.items():
                if k not in join and uf.f(w) == rs: join[k] = T[e]
            if len(join) == len(wells): break
    return T_span, {k: join.get(k, np.nan) for k in PATCH}
def cond_edge(net, T, w):
    """steady conductance from node w (p=1) to the outer edge (p=0)."""
    from dfnhm.flow import laplacian
    A = laplacian(net, T).tolil(); n = A.shape[0]; fixed = np.zeros(n, bool); fixed[net.outer_nodes] = True; fixed[w] = True
    p = np.zeros(n); p[w] = 1.0; free = ~fixed; A = A.tocsr()
    lab = connected_components(A, directed=False)[1]; reach = np.isin(lab, np.unique(lab[np.r_[net.outer_nodes, w]]))
    fr = free & reach
    if fr.sum(): p[fr] = spsolve(A[fr][:, fr].tocsc(), -A[fr][:, fixed] @ p[fixed])
    return float((A[w] @ p)[0]) if np.ndim(A[w] @ p) else float(A[w] @ p)
def connected_edge(net, T, w):
    c = T >= TC; n = len(net.nodes); lab = connected_components(coo_matrix((np.ones(c.sum()), (net.seg_i[c], net.seg_j[c])), shape=(n, n)), directed=False)[1]
    return bool(np.isin(lab[w], lab[net.outer_nodes]))
def run(a):
    v, sd, mode = a; f = f'{OUT}/{v}_{mode}_{sd}.pkl'
    if os.path.exists(f): return
    os.environ.update(SITE_DX='0.5', SUB='1', BC='edge', SITE_L='80', R_INT='0.5', SS_M='1e-7', RATE_FAC='2', LINE='1', SEG_RULES='1', OMP_NUM_THREADS='1', BG_P21='', BG_ALPHA='', DELTA='80e-6', EV_DIST='1.0', F_CLOSE='0.35', OPEN_MODE=mode)
    os.environ.update(PC.VAR[v]); import sitesec as Z; importlib.reload(Z); Z.OPEN_MODE = mode
    S = Z.setup(sd); bz = S['bz'].copy()
    for h in Z.ORDER: bz, _ = Z.stimulate(S, bz, h)
    m = S['model']; net = m.net; Tf = lambda z: m.fluid.rho_g * Z.insitu(S, z)[0] ** 3 / (12 * m.fluid.mu)
    T0, T1 = Tf(S['bz']), Tf(bz); bh = S['bh']; mid = 0.5 * (net.nodes[net.seg_i] + net.nodes[net.seg_j]); L = net.seg_len
    Tsp, join = invasion(net, T0); rows = []
    lab0 = None
    for k in PATCH:
        w = net.wells[k]; u, ww = Z.IVSEG[k]; ab = ww - u; t = np.clip(((mid - u) @ ab) / (ab @ ab), 0, 1); dseg = np.linalg.norm(mid - (u + np.outer(t, ab)), axis=1)
        r = dict(var=v, seed=sd, mode=mode, patch=k, T_span=Tsp, T_join=join[k], logr=np.log10(join[k] / Tsp) if np.isfinite(join[k]) else np.nan,
                 C0=cond_edge(net, T0, w), C1=cond_edge(net, T1, w), conn0=connected_edge(net, T0, w), conn1=connected_edge(net, T1, w))
        for R in RAD:
            sel = (dseg <= R) & ~bh
            r[f'ploc0_{R:.0f}'] = float(L[sel & (T0 >= TC)].sum() / max(L[sel].sum(), 1e-12)); r[f'ploc1_{R:.0f}'] = float(L[sel & (T1 >= TC)].sum() / max(L[sel].sum(), 1e-12))
        rows.append(r)
    pickle.dump(rows, open(f, 'wb'))
if __name__ == '__main__':
    import glob
    jobs = [(v, sd, mo) for v in PC.VAR for sd in range(3, 19) for mo in ('events', 'events_rot')]
    with Pool(2) as p: p.map(run, jobs, chunksize=1)
    df = pd.DataFrame([r for f in glob.glob(f'{OUT}/*.pkl') for r in pickle.load(open(f, 'rb'))]); df.to_csv('out/concept_campaign/patch_tests.csv', index=False); print('done', len(df))
