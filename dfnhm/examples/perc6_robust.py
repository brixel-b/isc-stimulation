"""PERC6: robustness of 'radial critical path controls connectivity; continuum radial upscaling fails' (user-approved 9 Dec 2026 01:01;
pre-registered before any run). Networks: 14 INV1 networks, PRE and POST INV1 transmissivities. Inference unit = network; all CIs are
network-block bootstrap (2000 resamples, seed 42).
Sources (A, B): the 17 intervals (main cluster) + 50 random nodes on core and 50 on non-core segments in [25,55]^2 m (prob ~ length),
rng seed 6000 + network seed. Radius R = 20 m. log T_app(20) = log G(20) + log(ln(20/0.5)/2pi) (rank-invariant constant).
Predictors (disk = source-cluster segments with midpoint < 20 m): P_C = critical-path bottleneck T*(20) (invasion percolation);
  continuum ALL segments: H (harmonic), G (geometric), D (1/r^2-weighted log mean, r >= 0.5 m);
  continuum FLOWING segments only (|q| >= 1e-3 max |q| in the source's own radial steady solution; generous to continuum since it uses flow):
  Hf, Gf, Df.
TEST A (regime): log T compressed about its length-weighted network mean m: log T' = m + c (log T - m), c in {1, 0.75, 0.5, 0.25, 0.1};
  everything recomputed for each c. gap(c) = rho_C - max(rho of the six continuum predictors) with log T_app (pooled sources x states).
  Rule A: gap(1) - gap(0.25) >= 0.20 and its CI lower bound > 0 -> REGIME-DEPENDENT (critical-path advantage shrinks as heterogeneity drops);
  else REGIME-INDEPENDENT. Descriptive: sigma_logT (length-weighted SD) of the calibrated networks; c* = largest c with gap < 0.10.
TEST B (fair continuum, c = 1): gap vs the best of the six; >= 0.10 & CI > 0 -> CRITICAL PATH BETTER (FAIR); <= -0.10 & CI < 0 ->
  CONTINUUM BETTER; else COMPARABLE. Also reported for the changes POST - PRE.
TEST C (transient, field-design tests): simulated Theis log T_app and log dp(te) of the 36 cross-hole pairs (inv1_core.simulate +
  features, field windows; tunnel drained as in INV1), PRE and POST. CPA predictor: pair bottleneck T_b (widest path source->obs).
  Continuum predictors: H, G, D over the disk of radius = pair distance around the source.
  Rule C1: Spearman(T_b, sim log T_app) pooled (pairs x networks x states): >= 0.7 HOLDS IN TRANSIENT; 0.4-0.7 PARTIAL; < 0.4 FAILS.
  Rule C2: gap T_b vs best continuum, as Test B. Secondary (reported): the same with log dp(te), and for the changes.
  python perc6_robust.py -> figures_out/perc6_summary[_k].json + _rows*.csv"""
import os, sys, json, heapq, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import spsolve
from scipy.stats import spearmanr
from perc4_radial_theory import invasion_from
from perc3_radial import widest
CS = [1.0, 0.75, 0.5, 0.25, 0.1]; R = 20.0; NR = 50; CONT = ['H', 'G', 'D', 'Hf', 'Gf', 'Df']


def radial_q(n, si, sj, ln, T, s, far, comp_nodes):
    C = T / np.maximum(ln, 1e-3)
    K = coo_matrix((np.r_[C, C, -C, -C], (np.r_[si, sj, si, sj], np.r_[si, sj, sj, si])), shape=(n, n)).tocsr()
    fixed = far | (np.arange(n) == s); h = np.zeros(n); h[s] = 1.0
    idx = np.flatnonzero(comp_nodes & ~fixed); fx = np.flatnonzero(comp_nodes & fixed)
    h[idx] = spsolve(K[idx][:, idx].tocsc(), -K[idx][:, fx] @ h[fx])
    G = float((K[s] @ h).item()); q = C * (h[si] - h[sj])
    return G, q


def cont(Tlog, ln, rs, m):
    w = ln[m]; t = 10 ** Tlog[m]; wd = w / np.maximum(rs[m], 0.5) ** 2
    return (float(np.log10(w.sum() / np.sum(w / t))), float(np.sum(w * Tlog[m]) / w.sum()), float(np.sum(wd * Tlog[m]) / wd.sum()))


def main():
    import inv1_core as I; I.configure()
    import adjoint_loc_v1 as J
    FIG = os.path.join(HERE, 'figures_out'); used = json.load(open(os.path.join(FIG, 'perc3_summary.json')))['used']
    RA, RC_, SIG = [], [], {}
    for seed in used:
        fw = I.Forward(seed); net = fw.m.net; X = np.asarray(net.nodes)
        si, sj, ln, n = np.asarray(net.seg_i), np.asarray(net.seg_j), np.asarray(net.seg_len, float), len(net.nodes)
        fid = np.asarray(net.seg_fid); core = np.asarray(net.fr.is_fault)[fid]; mid = 0.5 * (X[si] + X[sj])
        lab = connected_components(coo_matrix((np.ones(len(si)), (si, sj)), shape=(n, n)), directed=False)[1]
        W0 = {k: int(v) for k, v in net.wells.items()}; main_ = np.bincount(lab[list(W0.values())]).argmax()
        src = [(k, 'INJ' if k.startswith('inj') else 'OBS', v) for k, v in W0.items() if lab[v] == main_]
        rng = np.random.default_rng(6000 + seed); inwin = ((mid >= 25) & (mid <= 55)).all(1) & (lab[si] == main_)
        for cls, m in (('RND-core', inwin & core), ('RND-other', inwin & ~core)):
            idx = np.flatnonzero(m); pick = rng.choice(idx, NR, replace=True, p=ln[idx] / ln[idx].sum())
            src += [(f'{cls}-{i}', cls, int(si[p])) for i, p in enumerate(pick)]
        o = np.argsort(np.r_[si, sj], kind='stable'); a_from = np.r_[si, sj][o]; a_to = np.r_[sj, si][o]
        a_seg = np.r_[np.arange(len(si)), np.arange(len(si))][o]; ptr = np.r_[0, np.cumsum(np.bincount(a_from, minlength=n))]
        x1, x2 = J.load_state(seed); ne = I.NE; TL = {}; XS = {}
        for st in ('pre', 'post'):
            mT = x1[:ne] + (x2[:ne] if st == 'post' else 0); mS = x1[ne:2 * ne] + (x2[ne:2 * ne] if st == 'post' else 0)
            b, _ = fw.properties(mT, mS, x1[2 * ne]); TL[st] = np.log10(fw.m.fluid.rho_g * b ** 3 / (12 * fw.m.fluid.mu)); XS[st] = (mT, mS)
        mm = lab[si] == main_; SIG[seed] = {st: float(np.sqrt(np.average((TL[st][mm] - np.average(TL[st][mm], weights=ln[mm])) ** 2, weights=ln[mm]))) for st in TL}
        compn = np.zeros(n, bool); compn[np.r_[si[mm], sj[mm]]] = True
        # ---------------- A/B
        for c in CS:
            for st in ('pre', 'post'):
                mu = np.average(TL[st][mm], weights=ln[mm]); Tl = mu + c * (TL[st] - mu); a_w = Tl[a_seg]
                for k, cls, s in src:
                    d = np.hypot(*(X - X[s]).T); rs = np.hypot(*(mid - X[s]).T)
                    Tq, rq, _ = invasion_from(n, ptr, a_to, a_w, a_seg, s, d); j = np.flatnonzero(rq >= R)
                    PC = float(Tq[:j[0] + 1].min()) if j.size else np.nan
                    G, q = radial_q(n, si, sj, ln, 10 ** Tl, s, d >= R, compn)
                    disk = mm & (rs < R); fl = disk & (np.abs(q) >= 1e-3 * np.abs(q[disk]).max())
                    H_, G_, D_ = cont(Tl, ln, rs, disk); Hf, Gf, Df = cont(Tl, ln, rs, fl)
                    RA.append(dict(seed=seed, c=c, st=st, k=k, cls=cls, logTapp=np.log10(G) + np.log10(np.log(R / 0.5) / (2 * np.pi)) if G > 0 else np.nan,
                                   PC=PC, H=H_, G=G_, D=D_, Hf=Hf, Gf=Gf, Df=Df))
        # ---------------- C (transient)
        for st in ('pre', 'post'):
            mT, mS = XS[st]; post = st == 'post'
            sim = fw.simulate(mT, mS, x1[2 * ne], post); feat = I.features(sim, fw.F, post, fw.H, fw.m.fluid.rho_g)
            a_w = TL[st][a_seg]; cache = {}
            for (sname, oname), f in feat.items():
                if sname not in W0 or oname not in W0: continue
                s, ob = W0[sname], W0[oname]
                if s not in cache: cache[s] = widest(n, ptr, a_to, a_w, s)
                rp = float(np.hypot(*(X[ob] - X[s]))); rs = np.hypot(*(mid - X[s]).T); disk = mm & (rs < max(rp, 1.0))
                H_, G_, D_ = cont(TL[st], ln, rs, disk)
                RC_.append(dict(seed=seed, st=st, src=sname, obs=oname, r=rp, simlogT=f['logT'], simlogdp=f['logdp'], Tb=float(cache[s][ob]), H=H_, G=G_, D=D_))
        print(seed, 'done', SIG[seed], flush=True)
    A = pd.DataFrame(RA); C = pd.DataFrame(RC_); rng = np.random.default_rng(42); seeds = np.array(used)
    def rho(df, p, y):
        ok = np.isfinite(df[p]) & np.isfinite(df[y]); return spearmanr(df.loc[ok, p], df.loc[ok, y])[0] if ok.sum() > 5 else np.nan
    def gap(df, preds, y='logTapp', pc='PC'):
        return rho(df, pc, y) - np.nanmax([rho(df, p, y) for p in preds])
    def boot(D_, f, B=2000):
        v = []
        for _ in range(B):
            ss = rng.choice(seeds, len(seeds), replace=True); v.append(f(pd.concat([D_[D_.seed == s] for s in ss])))
        return np.nanpercentile(v, [2.5, 97.5]).tolist()
    def chg(df, cols):
        p = df.pivot_table(index=['seed', 'k'], columns='st', values=cols)
        return pd.DataFrame({c_: p[(c_, 'post')] - p[(c_, 'pre')] for c_ in cols}).reset_index()
    res_c = {}
    for c in CS:
        Ac = A[A.c == c]; res_c[str(c)] = dict(rho={p: float(rho(Ac, p, 'logTapp')) for p in ['PC'] + CONT}, gap=float(gap(Ac, CONT)))
    A1, A25 = A[A.c == 1.0], A[A.c == 0.25]
    dA = res_c['1.0']['gap'] - res_c['0.25']['gap']
    ciA = boot(A[A.c.isin([1.0, 0.25])], lambda df: gap(df[df.c == 1.0], CONT) - gap(df[df.c == 0.25], CONT))
    cstar = max([c for c in CS if res_c[str(c)]['gap'] < 0.10], default=None)
    sig = np.array([v for d in SIG.values() for v in d.values()])
    TA = dict(by_c=res_c, diff_gap_1_minus_025=dA, ci=ciA, verdict='REGIME-DEPENDENT' if dA >= 0.20 and ciA[0] > 0 else 'REGIME-INDEPENDENT',
              c_star=cstar, sigma_logT_median=float(np.median(sig)), sigma_logT_range=[float(sig.min()), float(sig.max())],
              sigma_star=(float(cstar * np.median(sig)) if cstar else None))
    gB = gap(A1, CONT); ciB = boot(A1, lambda df: gap(df, CONT))
    A1c = chg(A1, ['logTapp', 'PC'] + CONT); gBc = gap(A1c, CONT); ciBc = boot(A1c, lambda df: gap(df, CONT))
    def rule(g, ci):
        return 'CRITICAL PATH BETTER (FAIR)' if g >= 0.10 and ci[0] > 0 else ('CONTINUUM BETTER' if g <= -0.10 and ci[1] < 0 else 'COMPARABLE')
    TB = dict(levels=dict(gap=float(gB), ci=ciB, best_continuum=max(CONT, key=lambda p: rho(A1, p, 'logTapp')), verdict=rule(gB, ciB)),
              changes=dict(gap=float(gBc), ci=ciBc, rho={p: float(rho(A1c, p, 'logTapp')) for p in ['PC'] + CONT}, verdict=rule(gBc, ciBc)))
    rC = float(rho(C, 'Tb', 'simlogT')); gC = gap(C, ['H', 'G', 'D'], 'simlogT', 'Tb'); ciC = boot(C, lambda df: gap(df, ['H', 'G', 'D'], 'simlogT', 'Tb'))
    rCdp = float(rho(C, 'Tb', 'simlogdp')); gCdp = gap(C, ['H', 'G', 'D'], 'simlogdp', 'Tb')
    pc_ = C.pivot_table(index=['seed', 'src', 'obs'], columns='st', values=['simlogT', 'Tb', 'H', 'G', 'D'])
    Cc = pd.DataFrame({c_: pc_[(c_, 'post')] - pc_[(c_, 'pre')] for c_ in ['simlogT', 'Tb', 'H', 'G', 'D']}).reset_index()
    TC = dict(n=int(np.isfinite(C.simlogT).sum()), rho_logT=rC, verdict_C1='HOLDS IN TRANSIENT' if rC >= 0.7 else ('PARTIAL' if rC >= 0.4 else 'FAILS'),
              rho_cont_logT={p: float(rho(C, p, 'simlogT')) for p in ['H', 'G', 'D']}, gap_logT=float(gC), ci=ciC, verdict_C2=rule(gC, ciC),
              rho_logdp=rCdp, gap_logdp=float(gCdp), rho_changes={p: float(rho(Cc, p, 'simlogT')) for p in ['Tb', 'H', 'G', 'D']})
    Sm = dict(used=used, A=TA, B=TB, C=TC)
    st_ = os.path.join(FIG, 'perc6_summary'); k = 1
    while os.path.exists(st_ + '.json'): st_ = os.path.join(FIG, f'perc6_summary_{k}'); k += 1
    json.dump(Sm, open(st_ + '.json', 'w'), indent=1, default=float); A.to_csv(st_ + '_rowsAB.csv', index=False); C.to_csv(st_ + '_rowsC.csv', index=False)
    print(json.dumps({k: v for k, v in Sm.items() if k != 'used'}, indent=1, default=float)); print('written', st_)


if __name__ == '__main__':
    main()
