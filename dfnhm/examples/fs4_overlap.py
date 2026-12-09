"""FS4: cross-hole sensitivity = overlap of source and observation flow fields (reciprocity); does it explain why single-hole
changes do not predict cross-hole changes (FS1 null)? User-approved 9 Dec 2026 03:28; pre-registered before any run.
Model: v12 forward runs 27-50 (PRE in situ -> POST after all six HS; insitu b, T = b^3/12mu; same as FS3).
Pairs: the 36 field CRI pairs (cri_paired_D_v12.csv; all, not only usable) where both intervals are on the same connected component.
Steady Green's functions: unit injection at a node, h = 0 at nodes >= R_p from the pair midpoint, R_p = d/2 + 20 m, no-flow elsewhere.
  Transfer conductance g = 1 / h_obs(unit Q at source) (cross-hole); driving-point conductances G_s = 1/h_s(s), G_o = 1/h_o(o) (single-hole).
  Sensitivities (exact first order, reciprocity):  d ln g / d ln C_i = s_i = C_i dh_i^s dh_i^o * g   (sum s_i = 1, can be < 0)
                                                    d ln G_s / d ln C_i = w_i^s = C_i (dh_i^s)^2 * G_s    (single-hole, as FS3).
  Predictions:  overlap:  dlog g_lin = sum s_i dlogT_i;  single-hole weights: sum w^s_i dlogT_i, sum w^o_i dlogT_i, mean of the two.
Rules (pooled over seeds and pairs; network-block bootstrap 2000, seed 42):
  F4a: Spearman rho(overlap prediction, actual dlog g) >= 0.7 -> OVERLAP FIRST ORDER HOLDS; 0.4-0.7 PARTIAL; < 0.4 FAILS.
  F4b: drho = rho_overlap - max(rho_src-weights, rho_obs-weights, rho_mean-weights) >= 0.1 with bootstrap 95% CI > 0
       -> CROSS-HOLE SEES THE BETWEEN-WELL ZONE; else NOT DISTINGUISHED.
  F4c (FS1 analogue in the model): rho(dlog g, min(dlogG_s, dlogG_o)) < 0.4 -> MODEL REPRODUCES THE WEAK SINGLE-TO-CROSS LINK;
       >= 0.4 -> MODEL PREDICTS A LINK (field null then attributable to noise / small n). Also reported: rho with dlogG_s, dlogG_o, mean.
  Descriptive: share of sum|s_i dlogT_i| from segments within 2 m of the straight inter-well segment (corridor) and within 5 m of either
  end; median s-weight entropy N_eff = 1/sum s_i^2 (positive part normalised).
  python fs4_overlap.py -> figures_out/fs4_summary[_k].json + _rows.csv"""
import os, sys, json, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE)
import fs3_dissipation as FS
PAIRS = pd.read_csv('../../data/cri_paired_D_v12.csv')[['source', 'obs', 'usable', 'dlogD_theis']]


def green(K, n, comp, far, s):
    from scipy.sparse.linalg import spsolve
    free = np.flatnonzero(comp & ~far); h = np.zeros(n); e = np.zeros(n); e[s] = 1.0
    h[free] = spsolve(K[free][:, free].tocsc(), e[free]); return h


def compute(tag, seed, net, TL, lTip, mid, X, core, L):
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    si, sj, n = np.asarray(net.seg_i), np.asarray(net.seg_j), len(net.nodes)
    lab = connected_components(coo_matrix((np.ones(len(si)), (si, sj)), shape=(n, n)), directed=False)[1]
    W = {k: int(v) for k, v in net.wells.items()}; dT = TL['post'] - TL['pre']; rows = []
    Ks = {}
    for st in ('pre', 'post'):
        C = 10 ** TL[st] / L; Ks[st] = (C, coo_matrix((np.r_[C, C, -C, -C], (np.r_[si, sj, si, sj], np.r_[si, sj, sj, si])), shape=(n, n)).tocsr())
    for p in PAIRS.itertuples():
        if p.source not in W or p.obs not in W: continue
        a, b = W[p.source], W[p.obs]
        if lab[a] != lab[b]: continue
        comp = lab == lab[a]; xm = 0.5 * (X[a] + X[b]); d = np.hypot(*(X[a] - X[b])); far = np.hypot(*(X - xm).T) >= d / 2 + 20
        if far[a] or far[b] or not (far & comp).any(): continue
        out = {}
        for st in ('pre', 'post'):
            C, K = Ks[st]; hs, ho = green(K, n, comp, far, a), green(K, n, comp, far, b)
            g, Gs, Go = 1 / hs[b], 1 / hs[a], 1 / ho[b]
            dhs, dho = hs[si] - hs[sj], ho[si] - ho[sj]
            out[st] = dict(g=g, Gs=Gs, Go=Go, s=C * dhs * dho * g, ws=C * dhs ** 2 * Gs, wo=C * dho ** 2 * Go)
        P = out['pre']; s, ws, wo = P['s'], P['ws'], P['wo']; con = np.abs(s * dT)
        u = (X[b] - X[a]) / d; v = mid - X[a]; t = v @ u; dist = np.where((t >= 0) & (t <= d), np.abs(v @ np.r_[-u[1], u[0]]),
                                                                                np.minimum(np.hypot(*v.T), np.hypot(*(mid - X[b]).T)))
        near = (np.hypot(*(mid - X[a]).T) <= 5) | (np.hypot(*(mid - X[b]).T) <= 5); sp = np.clip(s, 0, None); sp = sp / sp.sum()
        rows.append(dict(model=tag, seed=seed, source=p.source, obs=p.obs, usable=bool(p.usable), d=float(d),
                         dlog_g=float(np.log10(out['post']['g'] / P['g'])), dlogGs=float(np.log10(out['post']['Gs'] / P['Gs'])),
                         dlogGo=float(np.log10(out['post']['Go'] / P['Go'])), lin_overlap=float(np.sum(s * dT)),
                         lin_src=float(np.sum(ws * dT)), lin_obs=float(np.sum(wo * dT)), lin_mean=float(0.5 * np.sum((ws + wo) * dT)),
                         sum_s=float(s.sum()), corridor2=float(con[dist <= 2].sum() / con.sum()), near5=float(con[near].sum() / con.sum()),
                         Neff=float(1 / np.sum(sp ** 2))))
    return rows


def worker(sd):
    FS.analyse = compute; return FS.run_v12(sd)


def main():
    from scipy.stats import spearmanr
    from multiprocessing import Pool
    rows = []
    with Pool(2) as P:
        for r in P.imap_unordered(worker, range(27, 51)): rows += r; print('v12', r[0]['seed'] if r else '-', len(r), flush=True)
    D = pd.DataFrame(rows); D['dlogG_min'] = np.minimum(D.dlogGs, D.dlogGo); D['dlogG_mean'] = 0.5 * (D.dlogGs + D.dlogGo)
    rho = lambda q, c: spearmanr(q[c], q.dlog_g)[0]
    def stats(q):
        r = {c: rho(q, c) for c in ('lin_overlap', 'lin_src', 'lin_obs', 'lin_mean', 'dlogG_min', 'dlogG_mean', 'dlogGs', 'dlogGo')}
        r['drho'] = r['lin_overlap'] - max(r['lin_src'], r['lin_obs'], r['lin_mean']); return r
    r0 = stats(D); rng = np.random.default_rng(42); seeds = D.seed.unique()
    bs = pd.DataFrame([stats(pd.concat([D[D.seed == s] for s in rng.choice(seeds, len(seeds))])) for _ in range(2000)])
    ci = {c: np.percentile(bs[c], [2.5, 97.5]).tolist() for c in bs}
    out = dict(n=len(D), n_seeds=int(D.seed.nunique()), n_pairs_per_seed_median=float(D.groupby('seed').size().median()),
               rho=r0, ci=ci, sum_s_check=[float(D.sum_s.min()), float(D.sum_s.max())],
               F4a='OVERLAP FIRST ORDER HOLDS' if r0['lin_overlap'] >= 0.7 else ('PARTIAL' if r0['lin_overlap'] >= 0.4 else 'FAILS'),
               F4b='CROSS-HOLE SEES THE BETWEEN-WELL ZONE' if (r0['drho'] >= 0.1 and ci['drho'][0] > 0) else 'NOT DISTINGUISHED',
               F4c='MODEL REPRODUCES THE WEAK SINGLE-TO-CROSS LINK' if r0['dlogG_min'] < 0.4 else 'MODEL PREDICTS A LINK',
               descriptive=dict(corridor2_median=float(D.corridor2.median()), near5_median=float(D.near5.median()), Neff_median=float(D.Neff.median()),
                                usable_only={c: float(rho(D[D.usable], c)) for c in ('lin_overlap', 'lin_mean', 'dlogG_min')}))
    st_ = 'figures_out/fs4_summary'; k = 1
    while os.path.exists(st_ + '.json'): st_ = f'figures_out/fs4_summary_{k}'; k += 1
    json.dump(out, open(st_ + '.json', 'w'), indent=1, default=float); D.to_csv(st_ + '_rows.csv', index=False)
    print(json.dumps(out, indent=1, default=float)); print('written', st_)


if __name__ == '__main__':
    main()
