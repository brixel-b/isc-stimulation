"""PERC4: tie the radial critical path (PERC3) to (1) continuum radial upscaling (Sanchez-Vila 1997; Desbarats 1992) and
(2) invasion percolation from a point source (Wilkinson & Willemsen 1983). User-approved 9 Dec 2026 00:43; pre-registered before any run.
Inputs: the 14 INV1 networks, PRE/POST transmissivities, the 10 injection intervals; radial conductance G(R) and T*_rad(R) are read
from the FROZEN PERC3 summary (figures_out/perc3_summary.json); nothing in PERC3 is recomputed except where stated.

TEST 1 (continuum vs critical path)
  Apparent radial transmissivity (Thiem form, the quantity Sanchez-Vila models): T_app(R) = G(R) ln(R/r0) / (2 pi), r0 = 0.5 m.
  (r0 only shifts log T_app by a constant at fixed R, so rank statistics at fixed R do not depend on it.)
  Predictors from the segments of the source's connected cluster whose midpoint lies within R of the source (length weights l_i):
    P_H  length-weighted harmonic mean of T (Sanchez-Vila 1997: near-well limit of apparent effective T);
    P_G  length-weighted geometric mean of T (far-field limit);
    P_D  Desbarats-type weighted log-mean, weights l_i / max(r_i, 0.5 m)^2 (log-T fluctuations weighted by 1/r^2);
    P_C  critical-path bottleneck T*_rad(R) (PERC3).
  Statistic: Spearman rho of each predictor with log T_app(R) over all (network, interval, state), for each R; and for the
  changes (POST - PRE) over (network, interval). Bootstrap over networks (2000 resamples) of rho_C - max(rho_H, rho_G, rho_D).
  Rule T1 (primary R = 20 m, levels): rho_C - best continuum rho >= 0.10 AND bootstrap 95 % CI lower bound > 0 -> CRITICAL PATH BETTER;
     best continuum - rho_C >= 0.10 AND CI upper bound < 0 -> CONTINUUM BETTER; else COMPARABLE. Same rule reported for the changes (secondary).
TEST 2 (invasion percolation)
  IP from each interval: start at the source node, repeatedly invade the most transmissive segment on the cluster's perimeter (Prim order).
  Rule T2a (equivalence): T*_IP(R) = min invaded log T up to the first invaded node at distance >= R must equal PERC3 T*_rad(R) for all
     cases (|diff| < 1e-9) -> EQUIVALENT; otherwise NOT EQUIVALENT (and report the cases).
  Descriptive T2b: binding constriction for R = 25 m = the invaded segment with the minimum T before the cluster reaches 25 m; its midpoint
     distance r_b from the source, PRE and POST; fraction with r_b <= 5 m; fraction of cases where the binding segment differs PRE vs POST
     (relocation), and by the structure of the interval.
  Descriptive T2c: invaded-cluster radius vs invasion level (log T) curves, saved for the figure.
  python perc4_radial_theory.py -> figures_out/perc4_summary[_k].json + out/perc4/perc4_r{seed}.npz"""
import os, sys, json, heapq, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.stats import spearmanr
RAD = [5, 10, 15, 20, 25]; R0 = 20; r0 = 0.5
STRUCT = dict(inj1p1='S1.2', inj1p2='S1.1', inj1p3='S3.2', inj1p4='S3.1', inj1p5='S1.0', inj2p1='S1.3', inj2p2='S1.1', inj2p3='S3.2',
              inj2p4='none', inj2p5='S3.1')


def invasion_from(n, ptr, a_to, a_w, a_seg, s, d):
    inv = np.zeros(n, bool); inv[s] = True; h = []
    for k in range(ptr[s], ptr[s + 1]): heapq.heappush(h, (-a_w[k], a_seg[k], a_to[k]))
    Tseq, rseq, segseq = [], [], []; rmax = 0.0
    while h:
        w, sg, u = heapq.heappop(h)
        if inv[u]: continue
        inv[u] = True; rmax = max(rmax, d[u]); Tseq.append(-w); rseq.append(rmax); segseq.append(sg)
        for k in range(ptr[u], ptr[u + 1]):
            if not inv[a_to[k]]: heapq.heappush(h, (-a_w[k], a_seg[k], a_to[k]))
        if rmax >= max(RAD): break
    return np.array(Tseq), np.array(rseq), np.array(segseq, int)


def main():
    import inv1_core as I; I.configure()
    import adjoint_loc_v1 as J
    FIG = os.path.join(HERE, 'figures_out'); OUTD = os.path.join(HERE, 'out', 'perc4'); os.makedirs(OUTD, exist_ok=True)
    P3 = json.load(open(os.path.join(FIG, 'perc3_summary.json'))); used = P3['used']; PR = P3['per_realisation']
    rows = []; ip = {}
    for seed in used:
        fw = I.Forward(seed); net = fw.m.net; X = np.asarray(net.nodes)
        si, sj, ln, n = np.asarray(net.seg_i), np.asarray(net.seg_j), np.asarray(net.seg_len, float), len(net.nodes)
        lab = connected_components(coo_matrix((np.ones(len(si)), (si, sj)), shape=(n, n)), directed=False)[1]
        mid = 0.5 * (X[si] + X[sj]); x1, x2 = J.load_state(seed); ne = I.NE
        o = np.argsort(np.r_[si, sj], kind='stable'); a_from = np.r_[si, sj][o]; a_to = np.r_[sj, si][o]
        a_seg = np.r_[np.arange(len(si)), np.arange(len(si))][o]; ptr = np.r_[0, np.cumsum(np.bincount(a_from, minlength=n))]
        store = {}
        for st in ('pre', 'post'):
            mT = x1[:ne] + (x2[:ne] if st == 'post' else 0); mS = x1[ne:2 * ne] + (x2[ne:2 * ne] if st == 'post' else 0)
            b, _ = fw.properties(mT, mS, x1[2 * ne]); Tlog = np.log10(fw.m.fluid.rho_g * b ** 3 / (12 * fw.m.fluid.mu)); a_w = Tlog[a_seg]
            for k in PR[str(seed)][st]:
                s = int(net.wells[k]); d = np.hypot(*(X - X[s]).T); rs = np.hypot(*(mid - X[s]).T); comp = lab[si] == lab[s]
                Tseq, rseq, sseq = invasion_from(n, ptr, a_to, a_w, a_seg, s, d)
                Tip = []
                for R in RAD:
                    j = np.flatnonzero(rseq >= R)
                    Tip.append(float(Tseq[:j[0] + 1].min()) if j.size else np.nan)
                jR = np.flatnonzero(rseq >= max(RAD)); jj = int(np.argmin(Tseq[:jR[0] + 1])) if jR.size else -1
                bseg = int(sseq[jj]) if jj >= 0 else -1; rb = float(rs[bseg]) if bseg >= 0 else np.nan
                store[(st, k)] = dict(T=Tseq, r=rseq)
                for i, R in enumerate(RAD):
                    m = comp & (rs < R); w = ln[m]; t = 10 ** Tlog[m]
                    PH = float(np.log10(w.sum() / np.sum(w / t))); PG = float(np.sum(w * Tlog[m]) / w.sum())
                    wd = w / np.maximum(rs[m], 0.5) ** 2; PD = float(np.sum(wd * Tlog[m]) / wd.sum())
                    lG = PR[str(seed)][st][k]['logG'][i]
                    rows.append(dict(seed=seed, st=st, k=k, R=R, logTapp=(lG + np.log10(np.log(R / r0) / (2 * np.pi))) if lG is not None else np.nan,
                                     PH=PH, PG=PG, PD=PD, PC=PR[str(seed)][st][k]['Tstar'][i], Tip=Tip[i], rb=rb, bseg=bseg))
        np.savez(os.path.join(OUTD, f'perc4_r{seed}.npz'), **{f'{st}|{k}|{q}': v[q] for (st, k), v in store.items() for q in ('T', 'r')})
        print(seed, 'done', flush=True)
    import pandas as pd
    D = pd.DataFrame(rows)
    # ---- T2a equivalence
    diff = (D.Tip - D.PC).abs(); T2a = dict(max_abs_diff=float(diff.max()), n=int(len(D)), n_bad=int((diff > 1e-9).sum()),
                                           verdict='EQUIVALENT' if (diff <= 1e-9).all() else 'NOT EQUIVALENT')
    # ---- T1
    def rhos(df, ycol='logTapp'):
        ok = np.isfinite(df[ycol])
        return {p: float(spearmanr(df.loc[ok, p], df.loc[ok, ycol])[0]) for p in ('PH', 'PG', 'PD', 'PC')}
    T1 = {}
    for R in RAD:
        DR = D[D.R == R]; lv = rhos(DR)
        piv = DR.pivot_table(index=['seed', 'k'], columns='st', values=['logTapp', 'PH', 'PG', 'PD', 'PC'])
        ch = pd.DataFrame({c: piv[(c, 'post')] - piv[(c, 'pre')] for c in ('logTapp', 'PH', 'PG', 'PD', 'PC')}).reset_index()
        cv = rhos(ch)
        T1[str(R)] = dict(levels=lv, changes=cv)
    rng = np.random.default_rng(42); DR = D[D.R == R0]
    piv = DR.pivot_table(index=['seed', 'k'], columns='st', values=['logTapp', 'PH', 'PG', 'PD', 'PC'])
    CH = pd.DataFrame({c: piv[(c, 'post')] - piv[(c, 'pre')] for c in ('logTapp', 'PH', 'PG', 'PD', 'PC')}).reset_index()
    def gap(df):
        r = rhos(df); return r['PC'] - max(r['PH'], r['PG'], r['PD'])
    bl, bc = [], []
    for _ in range(2000):
        ss = rng.choice(used, len(used), replace=True)
        bl.append(gap(pd.concat([DR[DR.seed == s] for s in ss]))); bc.append(gap(pd.concat([CH[CH.seed == s] for s in ss])))
    def rule(g, lo, hi):
        if g >= 0.10 and lo > 0: return 'CRITICAL PATH BETTER'
        if g <= -0.10 and hi < 0: return 'CONTINUUM BETTER'
        return 'COMPARABLE'
    gl, gc = gap(DR), gap(CH); cl = np.percentile(bl, [2.5, 97.5]); cc = np.percentile(bc, [2.5, 97.5])
    T1_rule = dict(levels=dict(gap=gl, ci=cl.tolist(), verdict=rule(gl, *cl)), changes=dict(gap=gc, ci=cc.tolist(), verdict=rule(gc, *cc)))
    # ---- T2b
    B = D[D.R == 25].pivot_table(index=['seed', 'k'], columns='st', values=['rb', 'bseg']).reset_index()
    rbp, rbq = B[('rb', 'pre')].values, B[('rb', 'post')].values
    reloc = B[('bseg', 'pre')].values != B[('bseg', 'post')].values
    by_struct = {}
    for sname in sorted(set(STRUCT.values())):
        m = B[('k', '')].map(STRUCT).values == sname
        if m.any(): by_struct[sname] = dict(n=int(m.sum()), frac_reloc=float(reloc[m].mean()), median_rb_pre=float(np.nanmedian(rbp[m])), median_rb_post=float(np.nanmedian(rbq[m])))
    T2b = dict(median_rb_pre=float(np.nanmedian(rbp)), median_rb_post=float(np.nanmedian(rbq)), frac_rb_le5_pre=float(np.nanmean(rbp <= 5)),
               frac_rb_le5_post=float(np.nanmean(rbq <= 5)), frac_relocated=float(reloc.mean()), by_structure=by_struct)
    Sm = dict(used=used, T1_by_R=T1, T1_rule_R20=T1_rule, T2a=T2a, T2b=T2b)
    st_ = os.path.join(FIG, 'perc4_summary'); k = 1
    while os.path.exists(st_ + '.json'): st_ = os.path.join(FIG, f'perc4_summary_{k}'); k += 1
    json.dump(Sm, open(st_ + '.json', 'w'), indent=1, default=float); D.to_csv(st_ + '_rows.csv', index=False)
    print(json.dumps({k: v for k, v in Sm.items() if k != 'used'}, indent=1, default=float)); print('written', st_)


if __name__ == '__main__':
    main()
