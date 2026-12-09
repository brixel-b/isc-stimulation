"""PERC7b (diagnostic, user-approved 9 Dec 2026 02:48; pre-registered before any run): identical to PERC7 except that the POST state
keeps the PRE storage multipliers (only transmissivity changes), to test whether INV1 storage changes masked the signature.
Interpretation rule (added): if S1 or S2 rises to >= 0.3 here while NONE in PERC7 -> STORAGE MASKING; if both stay < 0.3 -> NOT STORAGE
(the element-wide T changes are the cause). Also reported: fraction of t_sep at the first time step (PERC7: 50 % source, 92 % cross-hole).
Original PERC7 docstring follows.
PERC7: do the invasion-percolation behaviours leave a distinguishable pressure signature? (user-approved 9 Dec 2026 02:41;
pre-registered before any run). Model only (14 INV1 networks, PRE/POST, 10 injection intervals = 140 cases); no field data.
Simulation: constant-rate injection at the interval, same nominal rate PRE and POST (100 ml/min equivalent, as the gallery), t = 1..1e4 s
(decade grid, 12 per decade), INV1 forward (LinearTransient, drained tunnel). Pressures recorded at the source and at every other
interval of the main cluster (cross-hole observations).
Signature: Bourdet derivative d = d(dp/Q)/d ln t (np.gradient on ln t). Delta_d(t) = log10 d_POST - log10 d_PRE where both > 0.
  t_sep = first time with |Delta_d| > 0.1 for 3 consecutive grid points; if never -> censored at 2e4 s (ranked last).
Constriction distance r_b* (from frozen PERC4 rows, R = 25 m): same binding segment -> r_b; relocated -> min(r_b PRE, r_b POST);
  floored at 0.5 m. Hypothesis: if the radial critical path controls the response, the derivative change appears when the pressure
  front reaches the changed constriction, so t_sep increases with r_b* (t ~ r^2/4D).
Rules (Spearman over cases, network-block bootstrap 95 % CI, 2000 resamples):
  S1 single-hole: rho(log t_sep at the source, log r_b*) >= 0.5 -> SINGLE-HOLE SIGNATURE; 0.3-0.5 -> WEAK; < 0.3 -> NONE.
  S2 cross-hole: rho(log t_sep at each observation interval, log r_b*) over (case, observation) pairs, same thresholds ->
     CROSS-HOLE SIGNATURE / WEAK / NONE. Secondary (reported): the same restricted to observations within 15 m.
  S3 descriptive: fraction of cases where the sign of the late-time source change (Delta log(dp/Q) at 1e4 s) equals the sign of
     -Delta T*(25 m); t_sep by behaviour category (medians; Kruskal-Wallis p).
Declared expectation: S1 plausible, S2 doubtful (PERC6 C1: cross-hole Theis T not bottleneck-controlled).
  python perc7_signature.py -> figures_out/perc7_summary[_k].json + _rows*.csv"""
import os, sys, json, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from scipy.stats import spearmanr, kruskal
TCENS = 2.0e4


def tsep(t, p0, p1):
    lt = np.log(t); d0 = np.gradient(p0, lt); d1 = np.gradient(p1, lt); ok = (d0 > 0) & (d1 > 0)
    dd = np.full(len(t), np.nan); dd[ok] = np.log10(d1[ok]) - np.log10(d0[ok]); big = np.abs(np.nan_to_num(dd)) > 0.1
    for i in range(len(t) - 2):
        if big[i] and big[i + 1] and big[i + 2]: return float(t[i])
    return TCENS


def main():
    import inv1_core as I; I.configure()
    import adjoint_loc_v1 as J
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    FIG = os.path.join(HERE, 'figures_out')
    D = pd.read_csv(os.path.join(FIG, 'perc4_summary_rows.csv')); D = D[D.R == 25]
    P = D.pivot_table(index=['seed', 'k'], columns='st', values=['bseg', 'rb', 'PC']); P.columns = ['_'.join(c) for c in P.columns]; P = P.reset_index()
    used = sorted(P.seed.unique()); rows, orow = [], []
    for seed in used:
        fw = I.Forward(int(seed)); net = fw.m.net; X = np.asarray(net.nodes); si, sj, n = np.asarray(net.seg_i), np.asarray(net.seg_j), len(X)
        lab = connected_components(coo_matrix((np.ones(len(si)), (si, sj)), shape=(n, n)), directed=False)[1]
        W0 = {k: int(v) for k, v in net.wells.items()}; main_ = np.bincount(lab[list(W0.values())]).argmax()
        wells = [k for k, v in W0.items() if lab[v] == main_]
        x1, x2 = J.load_state(int(seed)); ne = I.NE; tt = np.asarray(fw.grid(1.0, 1.0e4, 12)); Qv = fw.PD.FAC * 100.0 * fw.PD.MLMIN / fw.cc.H; sim = {}
        for st in ('pre', 'post'):
            mT = x1[:ne] + (x2[:ne] if st == 'post' else 0); mS = x1[ne:2 * ne]   # PERC7b: storage held at PRE
            b, sto = fw.properties(mT, mS, x1[2 * ne]); sol = fw.LT(fw.m, b=b, s=sto)
            for r in P[P.seed == seed].itertuples():
                obs = [o for o in wells if o != r.k]
                out = fw.fxh(fw.m, r.k, obs, Qv, tt, sol); t_ = np.asarray(out['t']); m_ = t_ > 0
                sim[(r.k, st)] = (t_[m_], np.asarray(out['dp_well'])[m_] / 1e3 / 100.0, {o: np.asarray(out['dp_obs'][o])[m_] / 1e3 / 100.0 for o in obs})
        for r in P[P.seed == seed].itertuples():
            same = r.bseg_pre == r.bseg_post; rb = max(r.rb_pre if same else min(r.rb_pre, r.rb_post), 0.5)
            t_, s0, o0 = sim[(r.k, 'pre')]; _, s1, o1 = sim[(r.k, 'post')]
            dT = r.PC_post - r.PC_pre
            rows.append(dict(seed=seed, k=r.k, rb_star=rb, same=bool(same), dr=r.rb_post - r.rb_pre, dT=dT, tsep_src=tsep(t_, s0, s1),
                             dlate=float(np.log10(s1[-1] / s0[-1])) if s0[-1] > 0 and s1[-1] > 0 else np.nan))
            for o in o0:
                dist = float(np.hypot(*(X[W0[o]] - X[W0[r.k]])))
                if o0[o][-1] <= 1e-9 or o1[o][-1] <= 1e-9: continue
                orow.append(dict(seed=seed, k=r.k, obs=o, dist=dist, rb_star=rb, tsep_obs=tsep(t_, o0[o], o1[o])))
        print(seed, 'done', flush=True)
    R = pd.DataFrame(rows); O = pd.DataFrame(orow)
    R['cat'] = np.select([R.same & (R.dT > 0.05), R.same & (R.dT < -0.05), R.same, ~R.same & (R.dr > 0.5), ~R.same & (R.dr < -0.5)],
                         ['opened in place', 'tightened in place', 'unchanged', 'moved outward', 'moved inward'], 'moved, similar distance')
    rng = np.random.default_rng(42); seeds = np.array(used)
    def rho(df, x, y): return spearmanr(np.log10(df[x]), np.log10(df[y]))[0]
    def boot(df, f):
        v = [f(pd.concat([df[df.seed == s] for s in rng.choice(seeds, len(seeds), replace=True)])) for _ in range(2000)]
        return np.nanpercentile(v, [2.5, 97.5]).tolist()
    def verdict(r, name): return f'{name} SIGNATURE' if r >= 0.5 else ('WEAK' if r >= 0.3 else 'NONE')
    r1 = float(rho(R, 'rb_star', 'tsep_src')); c1 = boot(R, lambda d: rho(d, 'rb_star', 'tsep_src'))
    r2 = float(rho(O, 'rb_star', 'tsep_obs')); c2 = boot(O, lambda d: rho(d, 'rb_star', 'tsep_obs'))
    O15 = O[O.dist <= 15]; r2b = float(rho(O15, 'rb_star', 'tsep_obs')); r2d = float(rho(O, 'dist', 'tsep_obs'))
    st = np.sign(R.dlate) == np.sign(-R.dT); s3 = float(np.mean(st[R.dT.abs() > 0.05]))
    g = [R[R.cat == c].tsep_src.values for c in R.cat.unique()]
    Sm = dict(diagnostic=('STORAGE MASKING' if max(r1, r2) >= 0.3 else 'NOT STORAGE'), n_cases=len(R), n_pairs=len(O),
              S1=dict(rho=r1, ci=c1, verdict=verdict(r1, 'SINGLE-HOLE'), frac_censored=float(np.mean(R.tsep_src >= TCENS))),
              S2=dict(rho=r2, ci=c2, verdict=verdict(r2, 'CROSS-HOLE'), rho_within15m=r2b, rho_tsep_vs_obs_distance=r2d, frac_censored=float(np.mean(O.tsep_obs >= TCENS))),
              S3=dict(frac_first_step_src=float(np.mean(R.tsep_src <= 1.0 + 1e-9)), frac_first_step_obs=float(np.mean(O.tsep_obs <= 1.0 + 1e-9)), frac_late_sign_agree=s3, tsep_src_median_by_cat=R.groupby('cat').tsep_src.median().to_dict(), kruskal_p=float(kruskal(*g).pvalue)))
    st_ = os.path.join(FIG, 'perc7b_summary'); k = 1
    while os.path.exists(st_ + '.json'): st_ = os.path.join(FIG, f'perc7b_summary_{k}'); k += 1
    json.dump(Sm, open(st_ + '.json', 'w'), indent=1, default=float); R.to_csv(st_ + '_rows.csv', index=False); O.to_csv(st_ + '_rowsobs.csv', index=False)
    print(json.dumps(Sm, indent=1, default=float)); print('written', st_)


if __name__ == '__main__':
    main()
