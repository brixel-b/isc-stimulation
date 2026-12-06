"""Pre-registered 6 Dec 2026 (log rev 293; v10 copy 6 Dec): pair bottleneck vs simulated pair diffusivity, v9 realisations 27-50."""
import os, sys, pickle, numpy as np, pandas as pd, warnings; warnings.filterwarnings("ignore")
sys.argv = ['x']; exec(open('perc_v9.py').read().split("if __name__")[0])
def run(sd):
    import sitesec as SS, analyse_v7 as V, sitesec_v10  # v10: patches SS.v8_apply
    X = pickle.load(open(f'{OUT}/site_v10_parts/patch_{sd}.pkl', 'rb')); dl = {h: v * 1e-6 for h, v in X['qc']['v8']['delta_um'].items()}
    S = SS.setup(sd); m = S['model']; net = m.net; bh = np.asarray(S['bh'], bool); si, sj, n = np.asarray(net.seg_i), np.asarray(net.seg_j), len(net.nodes)
    ks = [k for k, u in zip(V.K, V.U) if u]; pairs = [(int(net.wells[k[0]]), int(net.wells[k[1]])) for k in ks]; ju = [j for j, u in enumerate(V.U) if u]
    def pb(bz):
        b, _ = SS.insitu(S, bz); T = np.log10(b ** 3 / (12 * m.fluid.mu)); T = np.where(bh, T.max() + 5, T); return pair_bottleneck(T, si, sj, n, pairs)
    B0 = pb(S['bz']); rows = []
    for h in SS.ORDER:
        B = pb(SS.v8_apply(S, dl, 'real', upto=h)); dD = V.arr({sd: X}, [sd], h, 1)[0]
        for q, k in enumerate(ks): rows.append(dict(seed=sd, state=h, pair=f'{k[0]}-{k[1]}', dB=B[q] - B0[q], dD=dD[ju[q]]))
    return rows
if __name__ == '__main__':
    from multiprocessing import Pool
    with Pool(2) as P: R = [r for rows in P.map(run, range(27, 51)) for r in rows]
    pd.DataFrame(R).to_csv(f'{OUT}/v10_bottleneck_vs_D.csv', index=False); print(len(R))
