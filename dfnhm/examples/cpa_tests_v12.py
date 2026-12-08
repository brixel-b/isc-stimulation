"""CPA tests (pre-registered, Docs log 8 Dec 2026 01:55): v12 realisations 27-50, states pre + after each HS, usable pairs.
Per pair/state: log g_c (widest-path bottleneck, segment log T), log C_eff (steady pair conductance, closed network, extraction node grounded),
log tau (minimum diffusive time of flight sum L/sqrt(T/S), Dijkstra), simulated Theis log D change (as fig. a).
  python cpa_tests_v12.py SEED0 SEED1     -> out/concept_campaign/cpa_v12/rows_{seed}.csv (one file per realisation; resumable, never overwritten)"""
import os, sys, json, pickle, numpy as np, pandas as pd, warnings; warnings.filterwarnings("ignore")
sys.argv, ARGS = ['x'], sys.argv[1:]; exec(open('perc_v9.py').read().split("if __name__")[0])
os.environ.update(DPATH_UM=str(json.load(open(f'{OUT}/v12_choices.json'))['dpath_um']), CTRL='0'); assert 'sitesec' not in sys.modules
TAG = '_v12_test'; DST = f'{OUT}/cpa_v12'
def run(sd):
    f = f'{DST}/rows_{sd}.csv'
    if os.path.exists(f): return sd
    import sitesec_v12, sitesec as SS, analyse_v7 as V
    from scipy.sparse import coo_matrix, diags
    from scipy.sparse.linalg import splu
    from scipy.sparse.csgraph import dijkstra, connected_components
    assert SS.BC == 'tunnel' and SS._v8_inc is sitesec_v12._v8_inc_v12
    X = pickle.load(open(f'{OUT}/site{TAG}_parts/patch_{sd}.pkl', 'rb')); dl = {h: v * 1e-6 for h, v in X['qc']['v8']['delta_um'].items()}
    S = SS.setup(sd); m = S['model']; net = m.net; bh = np.asarray(S['bh'], bool); si, sj, n = np.asarray(net.seg_i), np.asarray(net.seg_j), len(net.nodes)
    L = np.maximum(np.asarray(net.seg_len), 1e-6)
    ks = [k for k, u in zip(V.K, V.U) if u]; pairs = [(int(net.wells[k[0]]), int(net.wells[k[1]])) for k in ks]; ju = [j for j, u in enumerate(V.U) if u]
    dup = float(np.mean(pd.Series(list(zip(np.minimum(si, sj), np.maximum(si, sj)))).duplicated()))
    def state(bz):
        b, st = SS.insitu(S, bz); T = b ** 3 / (12 * m.fluid.mu); lT = np.log10(T)
        gc = pair_bottleneck(np.where(bh, lT.max() + 5, lT), si, sj, n, pairs)
        C = T / L; A = coo_matrix((np.r_[C, C, -C, -C], (np.r_[si, sj, si, sj], np.r_[si, sj, sj, si])), shape=(n, n)).tocsr()
        ncomp, lab = connected_components(A, directed=False)
        Dseg = T / np.maximum(st, 1e-300); W = coo_matrix((L / np.sqrt(Dseg), (si, sj)), shape=(n, n)).tocsr()
        ceff, tau = [], []
        for a, c in pairs:
            if lab[a] != lab[c]: ceff.append(np.nan); tau.append(np.nan); continue
            keep = np.where((lab == lab[a]) & (np.arange(n) != c))[0]; pos = -np.ones(n, int); pos[keep] = np.arange(len(keep))
            Ar = A[keep][:, keep] + diags(np.full(len(keep), 0.0)); rhs = np.zeros(len(keep)); rhs[pos[a]] = 1.0
            x = splu(Ar.tocsc()).solve(rhs); ceff.append(np.log10(1.0 / x[pos[a]]))
            tau.append(np.log10(dijkstra(W, directed=False, indices=a)[c]))
        return gc, np.array(ceff), np.array(tau)
    g0, c0, t0 = state(S['bz']); rows = []
    for q, k in enumerate(ks): rows.append(dict(seed=sd, state='pre', pair=f'{k[0]}-{k[1]}', lgc=g0[q], lceff=c0[q], ltau=t0[q], dB=0.0, dC=0.0, dtau=0.0, dD=0.0, dup=dup))
    for h in SS.ORDER:
        g, c, t = state(SS.v8_apply(S, dl, 'real', upto=h)); dD = V.arr({sd: X}, [sd], h, 1)[0]
        for q, k in enumerate(ks): rows.append(dict(seed=sd, state=h, pair=f'{k[0]}-{k[1]}', lgc=g[q], lceff=c[q], ltau=t[q], dB=g[q] - g0[q], dC=c[q] - c0[q], dtau=t[q] - t0[q], dD=dD[ju[q]], dup=dup))
    tmp = f + '.part'; pd.DataFrame(rows).to_csv(tmp, index=False); os.replace(tmp, f); return sd
if __name__ == '__main__':
    from multiprocessing import Pool
    os.makedirs(DST, exist_ok=True); s0, s1 = int(ARGS[0]), int(ARGS[1])
    with Pool(2) as P:
        for sd in P.imap_unordered(run, range(s0, s1 + 1)): print('done', sd, flush=True)
