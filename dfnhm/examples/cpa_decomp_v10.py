"""Pre-registered 6 Dec 2026 (log rev 303): CPA analyses 2 (bottleneck -> T*/L -> steady G -> D) and 3 (f90 sparsity), v9 seeds 27-50."""
import os, sys, pickle, numpy as np, pandas as pd, warnings; warnings.filterwarnings("ignore")
sys.argv = ['x']; exec(open('perc_v9.py').read().split("if __name__")[0])
import scipy.sparse as sp, scipy.sparse.linalg as sla
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import minimum_spanning_tree, breadth_first_order, connected_components
def run(sd):
    import sitesec as SS, analyse_v7 as V, sitesec_v10
    X = pickle.load(open(f'{OUT}/site_v10_parts/patch_{sd}.pkl', 'rb')); dl = {h: v * 1e-6 for h, v in X['qc']['v8']['delta_um'].items()}
    S = SS.setup(sd); m = S['model']; net = m.net; bh = np.asarray(S['bh'], bool); si, sj, n = np.asarray(net.seg_i), np.asarray(net.seg_j), len(net.nodes); Ls = np.asarray(net.seg_len)
    ks = [k for k, u in zip(V.K, V.U) if u]; ju = [j for j, u in enumerate(V.U) if u]
    eid = {(min(i, j), max(i, j)): e for e, (i, j) in enumerate(zip(si, sj))}; rows = []
    for st in ['pre'] + list(SS.ORDER):
        bz = S['bz'] if st == 'pre' else SS.v8_apply(S, dl, 'real', upto=st)
        b, _ = SS.insitu(S, bz); T = np.log10(b ** 3 / (12 * m.fluid.mu)); Tf = T[~bh].max()
        Tw = np.where(bh, T.max() + 5, T); w = (Tw.max() + 1.0) - Tw
        M = minimum_spanning_tree(coo_matrix((w, (si, sj)), shape=(n, n)).tocsr()); M = (M + M.T).tocsr()
        C = 10 ** (np.where(bh, Tf + 2, T) - Tf) / np.maximum(Ls, 0.05); good = np.isfinite(C) & (C > 1e-16)
        _, lab = connected_components(coo_matrix((np.ones(good.sum()), (si[good], sj[good])), shape=(n, n)), directed=False)
        dD = V.arr({sd: X}, [sd], st, 1)[0] if st != 'pre' else np.zeros(len(V.K))
        cache = {}
        for q, k in enumerate(ks):
            a, c = int(net.wells[k[0]]), int(net.wells[k[1]]); r = dict(seed=sd, state=st, pair=f'{k[0]}-{k[1]}', dD=dD[ju[q]])
            _, pred = breadth_first_order(M, a, directed=False, return_predecessors=True)
            if pred[c] >= 0:
                path = []; x = c
                while x != a: p = pred[x]; path.append(eid[(min(p, x), max(p, x))]); x = p
                path = np.array(path); r['logB'] = Tw[path].min(); r['logBL'] = r['logB'] - np.log10(Ls[path][~bh[path]].sum() if (~bh[path]).any() else 1.0)
            if lab[a] == lab[c]:
                comp = lab[a]
                if comp not in cache:
                    keep = np.where(lab == comp)[0]; idx = -np.ones(n, int); idx[keep] = np.arange(len(keep)); e = good & (lab[si] == comp)
                    i_, j_, c_ = idx[si[e]], idx[sj[e]], C[e]; nn = len(keep)
                    A = sp.coo_matrix((np.r_[c_, c_, -c_, -c_], (np.r_[i_, j_, i_, j_], np.r_[i_, j_, j_, i_])), shape=(nn, nn)).tocsc()
                    g0 = 0; fr = np.ones(nn, bool); fr[g0] = False; lu = sla.splu(A[fr][:, fr].tocsc()); cache[comp] = (idx, e, lu, fr, nn)
                idx, e, lu, fr, nn = cache[comp]; f = np.zeros(nn); f[idx[a]] += 1; f[idx[c]] -= 1
                pp = np.zeros(nn); pp[fr] = lu.solve(f[fr]); dp = pp[idx[a]] - pp[idx[c]]; r['logG'] = -np.log10(dp) if dp > 0 else np.nan
                P = np.zeros(n); P[idx >= 0] = pp[idx[idx >= 0]]; dis = np.where(e, C * (P[si] - P[sj]) ** 2, 0.0); fm = ~bh & e
                o = np.argsort(-dis[fm]); cum = np.cumsum(dis[fm][o]) / dis[fm].sum(); L90 = Ls[fm][o][:np.searchsorted(cum, 0.9) + 1].sum(); r['f90'] = L90 / Ls[~bh].sum()
            rows.append(r)
    return rows
if __name__ == '__main__' and os.environ.get('TEST'):
    import time; t = time.time(); R = pd.DataFrame(run(int(os.environ['TEST']))); print(round(time.time() - t), 's'); print(R[R.state.isin(['pre', 'HS8'])].head(8).round(3).to_string())
elif __name__ == '__main__':
    from multiprocessing import Pool
    with Pool(2) as P: R = [r for rows in P.map(run, range(27, 51)) for r in rows]
    pd.DataFrame(R).to_csv(f'{OUT}/v10_cpa_decomp.csv', index=False); print(len(R))
