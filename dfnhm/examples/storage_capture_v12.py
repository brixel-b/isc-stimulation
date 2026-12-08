"""Storage-capture and backbone tests (pre-registered, Docs log 8 Dec 2026 02:10). v12 realisations 27-50, pre + after each HS, usable pairs.
Per pair/state: pair backbone = segments with steady dipole flux > 1e-3 Q (source a, sink b grounded, closed network); V_bb = storage on it;
V_acc = storage of segments whose two end nodes are reached by diffusion from a within tau_ab (minimum diffusive time of flight a->b);
V_de = V_acc - V_bb. Plus the union backbone share per state (item 4).
  python storage_capture_v12.py S0 S1 -> out/concept_campaign/storcap_v12/rows_{seed}.csv (resumable, never overwritten)"""
import os, sys, json, pickle, numpy as np, pandas as pd, warnings; warnings.filterwarnings("ignore")
sys.argv, ARGS = ['x'], sys.argv[1:]; exec(open('perc_v9.py').read().split("if __name__")[0])
os.environ.update(DPATH_UM=str(json.load(open(f'{OUT}/v12_choices.json'))['dpath_um']), CTRL='0'); assert 'sitesec' not in sys.modules
TAG = '_v12_test'; DST = f'{OUT}/storcap_v12'; FTH = 1e-3
def run(sd):
    f = f'{DST}/rows_{sd}.csv'
    if os.path.exists(f): return sd
    import sitesec_v12, sitesec as SS, analyse_v7 as V
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import splu
    from scipy.sparse.csgraph import dijkstra, connected_components
    assert SS.BC == 'tunnel' and SS._v8_inc is sitesec_v12._v8_inc_v12
    X = pickle.load(open(f'{OUT}/site{TAG}_parts/patch_{sd}.pkl', 'rb')); dl = {h: v * 1e-6 for h, v in X['qc']['v8']['delta_um'].items()}
    S = SS.setup(sd); m = S['model']; net = m.net; si, sj, n = np.asarray(net.seg_i), np.asarray(net.seg_j), len(net.nodes); bh = np.asarray(S['bh'], bool)
    L = np.maximum(np.asarray(net.seg_len), 1e-6)
    ks = [k for k, u in zip(V.K, V.U) if u]; pairs = [(int(net.wells[k[0]]), int(net.wells[k[1]])) for k in ks]; ju = [j for j, u in enumerate(V.U) if u]
    def state(bz):
        b, st = SS.insitu(S, bz); T = b ** 3 / (12 * m.fluid.mu); C = T / L; vol = st * L * (~bh)
        A = coo_matrix((np.r_[C, C, -C, -C], (np.r_[si, sj, si, sj], np.r_[si, sj, sj, si])), shape=(n, n)).tocsr(); _, lab = connected_components(A, directed=False)
        W = coo_matrix((L / np.sqrt(T / np.maximum(st, 1e-300)), (si, sj)), shape=(n, n)).tocsr()
        out, union = [], np.zeros(len(L), bool)
        for a, c in pairs:
            if lab[a] != lab[c]: out.append((np.nan,) * 4); continue
            keep = np.where((lab == lab[a]) & (np.arange(n) != c))[0]; pos = -np.ones(n, int); pos[keep] = np.arange(len(keep))
            rhs = np.zeros(len(keep)); rhs[pos[a]] = 1.0; x = np.zeros(n); x[keep] = splu(A[keep][:, keep].tocsc()).solve(rhs)
            q = C * np.abs(x[si] - x[sj]); bb = q > FTH; union |= bb
            ta = dijkstra(W, directed=False, indices=a); tab = ta[c]; acc = (ta[si] <= tab) & (ta[sj] <= tab)
            Vbb, Vacc = vol[bb].sum(), vol[acc | bb].sum(); out.append((np.log10(Vbb), np.log10(Vacc), np.log10(max(Vacc - Vbb, 1e-300)), np.log10(tab)))
        return np.array(out), float(vol[union].sum() / vol.sum()), float(L[union & ~bh].sum() / L[~bh].sum())
    o0, us0, ul0 = state(S['bz']); rows = []
    for h in ['pre'] + list(SS.ORDER):
        o, us, ul = (o0, us0, ul0) if h == 'pre' else state(SS.v8_apply(S, dl, 'real', upto=h))
        dD = np.zeros(len(V.K)) if h == 'pre' else V.arr({sd: X}, [sd], h, 1)[0]; dS = np.zeros(len(V.K)) if h == 'pre' else V.arr({sd: X}, [sd], h, 2)[0]
        for q, k in enumerate(ks):
            rows.append(dict(seed=sd, state=h, pair=f'{k[0]}-{k[1]}', lVbb=o[q, 0], lVacc=o[q, 1], lVde=o[q, 2], ltau=o[q, 3],
                             dVbb=o[q, 0] - o0[q, 0], dVacc=o[q, 1] - o0[q, 1], dVde=o[q, 2] - o0[q, 2], dD=dD[ju[q]], dS=dS[ju[q]], union_storage_share=us, union_length_share=ul))
    tmp = f + '.part'; pd.DataFrame(rows).to_csv(tmp, index=False); os.replace(tmp, f); return sd
if __name__ == '__main__':
    from multiprocessing import Pool
    os.makedirs(DST, exist_ok=True); s0, s1 = int(ARGS[0]), int(ARGS[1])
    with Pool(2) as P:
        for sd in P.imap_unordered(run, range(s0, s1 + 1)): print('done', sd, flush=True)
