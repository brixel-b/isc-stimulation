"""Pre-registered 6 Dec 2026 (log rev 291): percolation measures of v9 networks through the six stimulations."""
import os, sys, glob, re, pickle, numpy as np, pandas as pd, warnings; warnings.filterwarnings("ignore")
os.environ.update(dict(SITE_L='80', SITE_DX='0.5', SUB='1', R_INT='0.5', SS_M='1e-7', FIT_WINDOWS='1', TAPER_R='0', SEG_RULES='1', BC='edge', MATCH_SRC_DP='0',
                       FIT_PROTO='v13', TSTRUCT='m14', DSCALE='1', HS1Z='', M14_SHIFT='4.0', RATE_FAC='4.0', LINE='1', LAM='5', OPEN_MODE='patch', TAG='_perc', OMP_NUM_THREADS='1'))
sys.argv = ['perc_v9.py']
OUT = 'out/concept_campaign'
def find(par, i):
    while par[i] != i: par[i] = par[par[i]]; i = par[i]
    return i
def crit(Tlog, si, sj, n, wells):
    order = np.argsort(-Tlog); par = list(range(n)); W = set(wells); comp = {}
    root_w = {w: w for w in W}
    for k in order:
        a, b = find(par, si[k]), find(par, sj[k])
        if a != b: par[a] = b
        r = {find(par, w) for w in W}
        if len(r) == 1: return Tlog[k]
    return np.nan
def crit_fast(Tlog, si, sj, n, wells):
    order = np.argsort(-Tlog); par = np.arange(n); W = np.array(wells)
    def f(i):
        r = i
        while par[r] != r: r = par[r]
        while par[i] != r: par[i], i = r, par[i]
        return r
    nW = len(set(W)); wset = {int(w) for w in W}; cnt = {}  # count of wells per root
    for w in wset: cnt[w] = 1
    for k in order:
        a, b = f(si[k]), f(sj[k])
        if a == b: continue
        par[a] = b; c = cnt.pop(a, 0) + cnt.get(b, 0)
        if c: cnt[b] = c
        if c == nW: return Tlog[k]
    return np.nan
def pair_bottleneck(Tlog, si, sj, n, pairs):
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import minimum_spanning_tree, breadth_first_order
    w = (Tlog.max() + 1.0) - Tlog
    M = minimum_spanning_tree(coo_matrix((w, (si, sj)), shape=(n, n)).tocsr()); M = M + M.T; M = M.tocsr(); out = []
    for a, b in pairs:
        order, pred = breadth_first_order(M, a, directed=False, return_predecessors=True)
        if pred[b] < 0 and a != b: out.append(np.nan); continue
        x, mn = b, np.inf
        while x != a: p = pred[x]; mn = min(mn, (Tlog.max() + 1.0) - M[p, x]); x = p
        out.append(mn)
    return np.array(out)
def run(sd):
    import sitesec as SS, analyse_v7 as V, sitesec_v10
    X = pickle.load(open(f'{OUT}/site_v10_parts/patch_{sd}.pkl', 'rb')); dl = {h: v * 1e-6 for h, v in X['qc']['v8']['delta_um'].items()}
    S = SS.setup(sd); m = S['model']; net = m.net; bh = np.asarray(S['bh'], bool); L = net.seg_len
    si, sj, n = np.asarray(net.seg_i), np.asarray(net.seg_j), len(net.nodes)
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    _, lab = connected_components(coo_matrix((np.ones(len(si)), (si, sj)), shape=(n, n)), directed=False)
    W0 = [int(net.wells[k]) for k in SS.IVS]; main = np.bincount(lab[W0]).argmax()
    wells = [w for w in W0 if lab[w] == main]; n_iso = len(W0) - len(wells)   # deviation (rev 291): intervals not geometrically connected to the main cluster are excluded
    pairs = [(int(net.wells[k[0]]), int(net.wells[k[1]])) for k, u in zip(V.K, V.U) if u]
    rows = []; kc = None
    for st in ['pre'] + list(SS.ORDER):
        bz = S['bz'] if st == 'pre' else SS.v8_apply(S, dl, 'real', upto=st)
        b, _ = SS.insitu(S, bz); Tlog = np.log10(b ** 3 / (12 * m.fluid.mu)); Tlog = np.where(bh, Tlog.max() + 5, Tlog)
        Ts = crit_fast(Tlog, si, sj, n, wells)
        if kc is None: kc = Ts
        fr = ~bh; above = (Tlog >= kc) & fr
        pb = pair_bottleneck(Tlog, si, sj, n, pairs)
        rows.append(dict(seed=sd, state=st, logTstar=Ts, kc=kc, p_len=L[above].sum() / L[fr].sum(), p_cnt=above.sum() / fr.sum(), pair_med=np.nanmedian(pb), n_wells=len(wells), n_iso=n_iso))
    return rows
if __name__ == '__main__':
    from multiprocessing import Pool
    seeds = [int(a) for a in sys.argv[1:]] or list(range(27, 51))
    with Pool(2) as P: R = [r for rows in P.map(run, seeds) for r in rows]
    D = pd.DataFrame(R); D.to_csv(f'{OUT}/v10_percolation.csv', index=False); print(D[D.seed == seeds[0]].round(4).to_string())
