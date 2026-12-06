"""Pre-registered 6 Dec 2026 (log rev 298, part A): where are the pair bottlenecks in v9?"""
import os, sys, pickle, numpy as np, pandas as pd, warnings; warnings.filterwarnings("ignore")
sys.argv = ['x']; exec(open('perc_v9.py').read().split("if __name__")[0])
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import minimum_spanning_tree, breadth_first_order
def run(sd):
    import sitesec as SS, analyse_v7 as V, sitesec_v10
    X = pickle.load(open(f'{OUT}/site_v10_parts/patch_{sd}.pkl', 'rb')); dl = {h: v * 1e-6 for h, v in X['qc']['v8']['delta_um'].items()}
    S = SS.setup(sd); m = S['model']; net = m.net; bh = np.asarray(S['bh'], bool); si, sj, n = np.asarray(net.seg_i), np.asarray(net.seg_j), len(net.nodes); xy = np.asarray(net.nodes)
    W = {k: xy[int(net.wells[k])] for k in SS.IVS}; ks = [k for k, u in zip(V.K, V.U) if u]
    eid = {(min(i, j), max(i, j)): e for e, (i, j) in enumerate(zip(si, sj))}; rows = []
    for st in ['pre'] + list(SS.ORDER):
        bz = S['bz'] if st == 'pre' else SS.v8_apply(S, dl, 'real', upto=st)
        b, _ = SS.insitu(S, bz); T = np.log10(b ** 3 / (12 * m.fluid.mu)); Tw = np.where(bh, T.max() + 5, T); w = (Tw.max() + 1.0) - Tw
        M = minimum_spanning_tree(coo_matrix((w, (si, sj)), shape=(n, n)).tocsr()); M = (M + M.T).tocsr()
        for k in ks:
            a, c = int(net.wells[k[0]]), int(net.wells[k[1]]); _, pred = breadth_first_order(M, a, directed=False, return_predecessors=True)
            if pred[c] < 0: rows.append(dict(seed=sd, state=st, pair=f'{k[0]}-{k[1]}', logT=np.nan)); continue
            path = []; x = c
            while x != a: p = pred[x]; path.append(eid[(min(p, x), max(p, x))]); x = p
            path = np.array(path); e = path[np.argmin(Tw[path])]; mid = 0.5 * (xy[si[e]] + xy[sj[e]])
            d = {iv: float(np.hypot(*(mid - W[iv]))) for iv in W}; dpair = min(d[k[0]], d[k[1]]); dother = min(v for iv, v in d.items() if iv not in k)
            rows.append(dict(seed=sd, state=st, pair=f'{k[0]}-{k[1]}', logT=Tw[e], d_pair=dpair, d_other=dother, near={iv for iv, v in d.items() if v <= 1.5}.__repr__()))
    return rows
if __name__ == '__main__':
    from multiprocessing import Pool
    with Pool(2) as P: R = [r for rows in P.map(run, range(27, 51)) for r in rows]
    pd.DataFrame(R).to_csv(f'{OUT}/v10_bottleneck_location.csv', index=False); print(len(R))
