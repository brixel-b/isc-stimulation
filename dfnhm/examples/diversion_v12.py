"""Flow-diversion test (pre-registered, Docs log 8 Dec 2026 02:30). v12 realisations 27-50, pre + after each HS, usable pairs.
Steady injection Q = 1 at a with the model BC (drained tunnel nodes at p = 0): p_a, p_b, connectivity ratio kappa = p_b / p_a.
  python diversion_v12.py S0 S1 -> out/concept_campaign/divert_v12/rows_{seed}.csv ; python diversion_v12.py --analyse -> figures_out/divert_v12_tests[_k].json"""
import os, sys, glob, json, pickle, numpy as np, pandas as pd, warnings; warnings.filterwarnings("ignore")
sys.argv, ARGS = ['x'], sys.argv[1:]; exec(open('perc_v9.py').read().split("if __name__")[0])
os.environ.update(DPATH_UM=str(json.load(open(f'{OUT}/v12_choices.json'))['dpath_um']), CTRL='0'); assert 'sitesec' not in sys.modules
TAG = '_v12_test'; DST = f'{OUT}/divert_v12'
def run(sd):
    f = f'{DST}/rows_{sd}.csv'
    if os.path.exists(f): return sd
    import sitesec_v12, sitesec as SS, analyse_v7 as V
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import splu
    assert SS.BC == 'tunnel' and SS._v8_inc is sitesec_v12._v8_inc_v12
    X = pickle.load(open(f'{OUT}/site{TAG}_parts/patch_{sd}.pkl', 'rb')); dl = {h: v * 1e-6 for h, v in X['qc']['v8']['delta_um'].items()}
    S = SS.setup(sd); m = S['model']; net = m.net; si, sj, n = np.asarray(net.seg_i), np.asarray(net.seg_j), len(net.nodes)
    L = np.maximum(np.asarray(net.seg_len), 1e-6); dr = np.asarray(S['drained']); free = np.setdiff1d(np.arange(n), dr); pos = -np.ones(n, int); pos[free] = np.arange(len(free))
    ks = [k for k, u in zip(V.K, V.U) if u]; pairs = [(int(net.wells[k[0]]), int(net.wells[k[1]])) for k in ks]; ju = [j for j, u in enumerate(V.U) if u]
    def state(bz):
        b, _ = SS.insitu(S, bz); C = b ** 3 / (12 * m.fluid.mu) / L
        A = coo_matrix((np.r_[C, C, -C, -C], (np.r_[si, sj, si, sj], np.r_[si, sj, sj, si])), shape=(n, n)).tocsr()[free][:, free].tocsc()
        dg = A.diagonal(); eps = 1e-9 * np.median(dg[dg > 0])   # weak grounding of clusters not connected to a drained node (fix before any result)
        A = A + coo_matrix((np.full(len(free), eps), (np.arange(len(free)), np.arange(len(free)))), shape=A.shape).tocsc(); lu = splu(A); out = []; cache = {}
        for a, c in pairs:
            if a not in cache: r = np.zeros(len(free)); r[pos[a]] = 1.0; cache[a] = lu.solve(r)
            x = cache[a]; pa, pb = x[pos[a]], x[pos[c]]; out.append((np.log10(pa), np.log10(max(pb, 1e-300)), np.log10(max(pb, 1e-300) / pa)))
        return np.array(out)
    o0 = state(S['bz']); rows = []
    for h in ['pre'] + list(SS.ORDER):
        o = o0 if h == 'pre' else state(SS.v8_apply(S, dl, 'real', upto=h))
        dD = np.zeros(len(V.K)) if h == 'pre' else V.arr({sd: X}, [sd], h, 1)[0]; dS = np.zeros(len(V.K)) if h == 'pre' else V.arr({sd: X}, [sd], h, 2)[0]
        for q, k in enumerate(ks): rows.append(dict(seed=sd, state=h, pair=f'{k[0]}-{k[1]}', lpa=o[q, 0], lpb=o[q, 1], lkap=o[q, 2], dpb=o[q, 1] - o0[q, 1], dkap=o[q, 2] - o0[q, 2], dD=dD[ju[q]], dS=dS[ju[q]]))
    tmp = f + '.part'; pd.DataFrame(rows).to_csv(tmp, index=False); os.replace(tmp, f); return sd
def analyse():
    from scipy.stats import spearmanr
    D = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(f'{DST}/rows_*.csv'))]); seeds = sorted(D.seed.unique()); C = D[D.state != 'pre']
    F = pd.read_csv('../../data/cri_paired_D_v12.csv')
    def rho(d, a, b):
        m = np.isfinite(d[a]) & np.isfinite(d[b]); return spearmanr(d[a][m], d[b][m])[0] if m.sum() > 4 else np.nan
    out = {'n_seeds': len(seeds)}
    for a, b in (('dS', 'dkap'), ('dS', 'dpb'), ('dD', 'dkap')):
        out[f'within_{a}_{b}'] = float(np.nanmedian([rho(C[C.seed == s], a, b) for s in seeds])); out[f'pooled_{a}_{b}'] = rho(C, a, b)
    rng = np.random.default_rng(20261208); G = {s: C[C.seed == s] for s in seeds}; bt = {k: [] for k in ('dS_dkap', 'dS_dpb', 'dD_dkap')}
    for _ in range(2000):
        d = pd.concat([G[s] for s in rng.choice(seeds, len(seeds))])
        for k in bt: a, b = k.split('_'); bt[k].append(rho(d, a, b))
    out['bootstrap_5_50_95'] = {k: [round(float(x), 3) for x in np.nanpercentile(v, [5, 50, 95])] for k, v in bt.items()}
    out['DV1_supported'] = bool(np.nanpercentile(bt['dS_dkap'], 95) < 0)
    m = np.isfinite(C.dD) & np.isfinite(C.dkap); neg = m & (C.dD < -0.1)
    out['DV2_share_kappa_down_given_dD_neg'] = float((C.dkap[neg] < -0.05).mean()); out['DV2_share_kappa_down_otherwise'] = float((C.dkap[m & ~neg] < -0.05).mean())
    fpos = {f'{r.source}-{r.obs}' for r in F.itertuples() if np.isfinite(r.dlogS_theis) and r.dlogS_theis > 0}; L_ = C[C.state == 'HS1']
    out['DV3_dkap_HS1_field_dS_pos'] = {p: round(float(L_[L_.pair == p].dkap.median()), 3) for p in sorted(fpos) if p in set(L_.pair)}
    out['DV3_dkap_HS1_others_median'] = round(float(L_[~L_.pair.isin(fpos)].dkap.median()), 3)
    fo = 'figures_out/divert_v12_tests.json'; k = 1
    while os.path.exists(fo): fo = f'figures_out/divert_v12_tests_{k}.json'; k += 1
    json.dump(out, open(fo, 'w'), indent=1); print(json.dumps(out, indent=1)); print('written', fo)
if __name__ == '__main__':
    if ARGS and ARGS[0] == '--analyse': analyse(); sys.exit()
    from multiprocessing import Pool
    os.makedirs(DST, exist_ok=True); s0, s1 = int(ARGS[0]), int(ARGS[1])
    with Pool(2) as P:
        for sd in P.imap_unordered(run, range(s0, s1 + 1)): print('done', sd, flush=True)
