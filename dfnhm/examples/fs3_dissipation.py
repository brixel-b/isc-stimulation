"""FS3: first-order (dissipation-weighted) link between local transmissivity changes and radial connectivity change, and its breakdown
by critical-path reorganisation (user-approved 9 Dec 2026 03:10; pre-registered before any run).
Theory: for a resistor network, d ln G / d ln C_i = w_i = C_i dh_i^2 / sum_j C_j dh_j^2 (dissipation share). First-order prediction:
  dlogG_lin = sum_i w_i (PRE flow) * dlogT_i.  Nonlinear remainder NL = |dlogG - dlogG_lin|.
Primary model: v12 forward runs 27-50 (spatially local stimulation; PRE in situ, POST after all six HS; insitu b, T = b^3/12mu, actual
  borehole apertures in the flow solve). Secondary (reported, no verdict): INV1 networks (14).
Sources: all intervals of the main cluster + 30 random core nodes in [25,55]^2 m (rng 9000 + seed). Radial steady flow to R = 20 m
  (head 1 at source, 0 at nodes >= 20 m) on the source's component.
Relocation: invasion percolation (borehole segments max+5, as PERC8) binding segment to 20 m differs PRE vs POST.
Rules (v12, pooled; network-block bootstrap CIs):
  F1: Spearman rho(dlogG_lin, dlogG) >= 0.7 -> FIRST ORDER HOLDS; 0.4-0.7 -> PARTIAL; < 0.4 -> FAILS.
  F2: NL larger for relocated than non-relocated sources: one-sided Mann-Whitney p < 0.05 AND median ratio >= 1.5 ->
      REORGANISATION-DRIVEN NONLINEARITY; else NOT.
  Descriptive: median |dlogG_lin|/|dlogG|; share of sum|w_i dlogT_i| from segments within 5 m of the source (local vs distributed).
  python fs3_dissipation.py -> figures_out/fs3_summary[_k].json + _rows.csv"""
import os, sys, json, pickle, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE)
R0 = 20.0; NR = 30


def radial(n, si, sj, L, T, s, comp_nodes, far):
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import spsolve
    C = T / L; K = coo_matrix((np.r_[C, C, -C, -C], (np.r_[si, sj, si, sj], np.r_[si, sj, sj, si])), shape=(n, n)).tocsr()
    fixed = far | (np.arange(n) == s); h = np.zeros(n); h[s] = 1.0
    idx = np.flatnonzero(comp_nodes & ~fixed); fx = np.flatnonzero(comp_nodes & fixed)
    h[idx] = spsolve(K[idx][:, idx].tocsc(), -K[idx][:, fx] @ h[fx]); G = float((K[s] @ h).item())
    dh = h[si] - h[sj]; e = C * dh ** 2; return G, e / e.sum()


def analyse(tag, seed, net, TL, lTip, mid, X, core, L):
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    from perc4_radial_theory import invasion_from
    si, sj, n = np.asarray(net.seg_i), np.asarray(net.seg_j), len(net.nodes)
    lab = connected_components(coo_matrix((np.ones(len(si)), (si, sj)), shape=(n, n)), directed=False)[1]
    W0 = {k: int(v) for k, v in net.wells.items()}; main_ = np.bincount(lab[list(W0.values())]).argmax()
    comp = np.zeros(n, bool); mm = lab[si] == main_; comp[np.r_[si[mm], sj[mm]]] = True
    src = [(k, 'INJ' if k.startswith('inj') else 'OBS', v) for k, v in W0.items() if lab[v] == main_]
    rng = np.random.default_rng(9000 + seed); idx = np.flatnonzero(((mid >= 25) & (mid <= 55)).all(1) & mm & core)
    src += [(f'RND-{i}', 'RND-core', int(si[p])) for i, p in enumerate(rng.choice(idx, NR, replace=True, p=L[idx] / L[idx].sum()))]
    o = np.argsort(np.r_[si, sj], kind='stable'); a_from = np.r_[si, sj][o]; a_to = np.r_[sj, si][o]
    a_seg = np.r_[np.arange(len(si)), np.arange(len(si))][o]; ptr = np.r_[0, np.cumsum(np.bincount(a_from, minlength=n))]
    dT = TL['post'] - TL['pre']; rows = []
    for k, cls, s0 in src:
        d = np.hypot(*(X - X[s0]).T); rs = np.hypot(*(mid - X[s0]).T); far = d >= R0
        G0, w = radial(n, si, sj, L, 10 ** TL['pre'], s0, comp, far); G1, _ = radial(n, si, sj, L, 10 ** TL['post'], s0, comp, far)
        lin = float(np.sum(w * dT)); contrib = np.abs(w * dT); loc = float(contrib[rs <= 5.0].sum() / max(contrib.sum(), 1e-30))
        b = []
        for st in ('pre', 'post'):
            Tq, rq, sq = invasion_from(n, ptr, a_to, lTip[st][a_seg], a_seg, s0, d); j = np.flatnonzero(rq >= R0)
            b.append(int(sq[int(np.argmin(Tq[:j[0] + 1]))]) if j.size else -1)
        rows.append(dict(model=tag, seed=seed, k=k, cls=cls, dlogG=float(np.log10(G1 / G0)), dlogG_lin=lin, local_share5=loc, relocated=bool(b[0] != b[1])))
    return rows


def run_v12(sd):
    sys.argv = ['x']; exec(open('perc_v9.py').read().split("if __name__")[0], globals())
    os.environ.update(DPATH_UM=str(json.load(open(f'{OUT}/v12_choices.json'))['dpath_um']), CTRL='0')
    import sitesec_v12, sitesec as SS
    assert SS.BC == 'tunnel' and SS._v8_inc is sitesec_v12._v8_inc_v12
    X_ = pickle.load(open(f'{OUT}/site_v12_test_parts/patch_{sd}.pkl', 'rb')); dl = {h: v * 1e-6 for h, v in X_['qc']['v8']['delta_um'].items()}
    S = SS.setup(sd); m = S['model']; net = m.net; bh = np.asarray(S['bh'], bool); X = np.asarray(net.nodes)
    si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j); L = np.maximum(np.asarray(net.seg_len), 1e-6); mid = 0.5 * (X[si] + X[sj])
    core = np.asarray(net.fr.is_fault)[np.asarray(net.seg_fid)] & ~bh; TL, lTip = {}, {}
    for st, bz in (('pre', S['bz']), ('post', SS.v8_apply(S, dl, 'real', upto=SS.ORDER[-1]))):
        b, _ = SS.insitu(S, bz); lT = np.log10(b ** 3 / (12 * m.fluid.mu)); TL[st] = lT; lTip[st] = np.where(bh, lT.max() + 5, lT)
    return analyse('v12', sd, net, TL, lTip, mid, X, core, L)


def run_inv1(seed):
    import inv1_core as I; I.configure(); import adjoint_loc_v1 as J
    fw = I.Forward(seed); net = fw.m.net; X = np.asarray(net.nodes); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j)
    L = np.maximum(np.asarray(net.seg_len, float), 1e-6); mid = 0.5 * (X[si] + X[sj]); core = np.asarray(net.fr.is_fault)[np.asarray(net.seg_fid)]
    x1, x2 = J.load_state(seed); ne = I.NE; TL = {}
    for st in ('pre', 'post'):
        mT = x1[:ne] + (x2[:ne] if st == 'post' else 0); mS = x1[ne:2 * ne] + (x2[ne:2 * ne] if st == 'post' else 0)
        b, _ = fw.properties(mT, mS, x1[2 * ne]); TL[st] = np.log10(fw.m.fluid.rho_g * b ** 3 / (12 * fw.m.fluid.mu))
    return analyse('inv1', seed, net, TL, TL, mid, X, core, L)


def main():
    from scipy.stats import spearmanr, mannwhitneyu
    from multiprocessing import Pool
    mode = sys.argv[1] if len(sys.argv) > 1 else 'all'
    rows = []
    if mode in ('all', 'v12'):
        with Pool(2) as P:
            for r in P.imap_unordered(run_v12, range(27, 51)): rows += r; print('v12', r[0]['seed'], flush=True)
    if mode in ('all', 'inv1'):
        used = json.load(open('figures_out/perc3_summary.json'))['used']
        with Pool(2) as P:
            for r in P.imap_unordered(run_inv1, used): rows += r; print('inv1', r[0]['seed'], flush=True)
    D = pd.DataFrame(rows); D['NL'] = (D.dlogG - D.dlogG_lin).abs(); rng = np.random.default_rng(42); out = {}
    for tag in D.model.unique():
        q = D[D.model == tag]; seeds = q.seed.unique()
        f = lambda d: spearmanr(d.dlogG_lin, d.dlogG)[0]
        bs = [f(pd.concat([q[q.seed == s] for s in rng.choice(seeds, len(seeds))])) for _ in range(2000)]
        r1 = float(f(q)); a, b = q[q.relocated].NL, q[~q.relocated].NL
        p2 = float(mannwhitneyu(a, b, alternative='greater').pvalue) if len(a) and len(b) else np.nan; ratio = float(a.median() / b.median()) if len(b) and b.median() > 0 else np.nan
        sig = q.dlogG.abs() > 0.05
        out[tag] = dict(n=len(q), F1=dict(rho=r1, ci=np.percentile(bs, [2.5, 97.5]).tolist(),
                                        verdict='FIRST ORDER HOLDS' if r1 >= 0.7 else ('PARTIAL' if r1 >= 0.4 else 'FAILS')),
                        F2=dict(p=p2, median_ratio=ratio, frac_relocated=float(q.relocated.mean()),
                                verdict='REORGANISATION-DRIVEN NONLINEARITY' if (p2 < 0.05 and ratio >= 1.5) else 'NOT'),
                        median_lin_over_actual=float(np.median((q.dlogG_lin.abs() / q.dlogG.abs())[sig])),
                        median_local_share5=float(q.local_share5.median()),
                        by_class={c: dict(n=int((q.cls == c).sum()), rho=float(f(q[q.cls == c])) if (q.cls == c).sum() > 5 else np.nan) for c in q.cls.unique()})
        if tag == 'inv1': out[tag]['note'] = 'secondary, no verdict'
    st_ = 'figures_out/fs3_summary'; k = 1
    while os.path.exists(st_ + '.json'): st_ = f'figures_out/fs3_summary_{k}'; k += 1
    json.dump(out, open(st_ + '.json', 'w'), indent=1, default=float); D.to_csv(st_ + '_rows.csv', index=False)
    print(json.dumps(out, indent=1, default=float)); print('written', st_)


if __name__ == '__main__':
    main()
