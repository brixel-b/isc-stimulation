"""FL1/FL2: link the radial critical-path results to HELD-OUT field data (user-approved 9 Dec 2026 01:29; pre-registered before any run).
Circularity check (Docs log 01:30): INV1 fitted only the 36 cross-hole pairs (no source pressures, MATCH_SRC_DP = 0); intervals were conditioned
to the PRE single-hole permeability only (logk0). The POST single-hole values (logk1, dlogk; data/aperture_all_intervals.csv) are held out.
Declared prior knowledge: PERC3 median Delta T*_rad(20 m) at injection intervals was -0.17..+0.16, so the model is expected to UNDERESTIMATE
the field magnitudes (dlogk +0.8..+2.3 at the stimulated intervals); only rank, sign and discrimination are tested.

FL1 (single-hole): intervals with field dlogk (16; inj2p4 has none). Per network (14 INV1) and interval in the main cluster:
   primary   Delta T*_rad(5 m) = widest-path bottleneck to distance 5 m, POST - PRE (log10 T);
   secondary Delta log G(5 m) = radial steady conductance to the 5 m circle, POST - PRE.
   Model value per interval = median over networks. Field = dlogk.
   Rule FL1a: Spearman over intervals: rho >= 0.5 -> CONSISTENT; 0 <= rho < 0.5 -> WEAK; rho < 0 -> INCONSISTENT.
   Rule FL1b: one-sided Mann-Whitney, model change stimulated (6) > not stimulated: p < 0.05 -> DISCRIMINATES; else DOES NOT DISCRIMINATE.
   Both rules on the primary; the secondary is reported with the same thresholds (no separate verdict).
   Descriptive: magnitudes (model median vs field), sign agreement for the stimulated intervals.
FL2 (tunnel): intervals inj1p1, inj1p4, inj2p4 (field capture from TQ1: all rose). Model: widest-path bottleneck from the interval to any drained
   tunnel node, POST - PRE, median over networks. Rule: sign agreement (model Delta > 0) in 3/3 -> CONSISTENT; else n/3 reported -> NOT CONSISTENT.
  python fl12_field_link.py -> figures_out/fl12_summary[_k].json"""
import os, sys, json, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.stats import spearmanr, mannwhitneyu
from perc3_radial import widest, radial_G


def main():
    import inv1_core as I; I.configure()
    import adjoint_loc_v1 as J
    FIG = os.path.join(HERE, 'figures_out'); used = json.load(open(os.path.join(FIG, 'perc3_summary.json')))['used']
    A = pd.read_csv(os.path.join(HERE, '..', '..', 'data', 'aperture_all_intervals.csv'), index_col=0)
    rows = []; tun = []
    for seed in used:
        fw = I.Forward(seed); net = fw.m.net; X = np.asarray(net.nodes)
        si, sj, ln, n = np.asarray(net.seg_i), np.asarray(net.seg_j), np.asarray(net.seg_len, float), len(net.nodes)
        lab = connected_components(coo_matrix((np.ones(len(si)), (si, sj)), shape=(n, n)), directed=False)[1]
        W0 = {k: int(v) for k, v in net.wells.items()}; main_ = np.bincount(lab[list(W0.values())]).argmax()
        o = np.argsort(np.r_[si, sj], kind='stable'); a_from = np.r_[si, sj][o]; a_to = np.r_[sj, si][o]
        a_seg = np.r_[np.arange(len(si)), np.arange(len(si))][o]; ptr = np.r_[0, np.cumsum(np.bincount(a_from, minlength=n))]
        drained = np.array([int(k) for k in net.outer_nodes]); x1, x2 = J.load_state(seed); ne = I.NE; res = {}
        for st in ('pre', 'post'):
            mT = x1[:ne] + (x2[:ne] if st == 'post' else 0); mS = x1[ne:2 * ne] + (x2[ne:2 * ne] if st == 'post' else 0)
            b, _ = fw.properties(mT, mS, x1[2 * ne]); Tl = np.log10(fw.m.fluid.rho_g * b ** 3 / (12 * fw.m.fluid.mu))
            for k, s in W0.items():
                if lab[s] != main_: continue
                bb = widest(n, ptr, a_to, Tl[a_seg], s); d = np.hypot(*(X - X[s]).T)
                g = radial_G(n, si, sj, ln, 10 ** Tl, s, d >= 5.0)
                res[(k, st)] = dict(T5=float(bb[d >= 5.0].max()), G5=float(np.log10(g)) if g and g > 0 else np.nan, Ttun=float(bb[drained].max()))
        for k in W0:
            if (k, 'pre') in res:
                rows.append(dict(seed=seed, k=k, dT5=res[(k, 'post')]['T5'] - res[(k, 'pre')]['T5'], dG5=res[(k, 'post')]['G5'] - res[(k, 'pre')]['G5'],
                                 dTtun=res[(k, 'post')]['Ttun'] - res[(k, 'pre')]['Ttun']))
        print(seed, 'done', flush=True)
    D = pd.DataFrame(rows); M = D.groupby('k')[['dT5', 'dG5', 'dTtun']].median(); M['n_networks'] = D.groupby('k').size()
    ks = [k for k in A.index if k in M.index]; fld = A.loc[ks, 'dlogk']; stim = A.loc[ks, 'stimulated'].astype(bool)
    def fl1(col):
        r = float(spearmanr(M.loc[ks, col], fld)[0]); p = float(mannwhitneyu(M.loc[ks, col][stim], M.loc[ks, col][~stim], alternative='greater').pvalue)
        return dict(rho=r, verdict_rank='CONSISTENT' if r >= 0.5 else ('WEAK' if r >= 0 else 'INCONSISTENT'), mw_p=p,
                    verdict_discr='DISCRIMINATES' if p < 0.05 else 'DOES NOT DISCRIMINATE',
                    median_stim=float(M.loc[ks, col][stim].median()), median_nonstim=float(M.loc[ks, col][~stim].median()),
                    sign_agree_stim=int((M.loc[ks, col][stim] > 0).sum()))
    FL1 = dict(n=len(ks), intervals=ks, primary_dT5=fl1('dT5'), secondary_dG5=fl1('dG5'),
               field_dlogk={k: float(fld[k]) for k in ks}, model_dT5={k: float(M.loc[k, 'dT5']) for k in ks}, model_dG5={k: float(M.loc[k, 'dG5']) for k in ks},
               stimulated={k: bool(stim[k]) for k in ks}, field_median_stim=float(fld[stim].median()), field_median_nonstim=float(fld[~stim].median()))
    TQ = ['inj1p1', 'inj1p4', 'inj2p4']; tv = {k: float(M.loc[k, 'dTtun']) for k in TQ if k in M.index}; agree = sum(v > 0 for v in tv.values())
    FL2 = dict(model_dTtun=tv, field='capture rose at all three (TQ1)', agree=agree, verdict='CONSISTENT' if agree == 3 else f'NOT CONSISTENT ({agree}/3)')
    Sm = dict(used=used, FL1=FL1, FL2=FL2)
    st_ = os.path.join(FIG, 'fl12_summary'); k = 1
    while os.path.exists(st_ + '.json'): st_ = os.path.join(FIG, f'fl12_summary_{k}'); k += 1
    json.dump(Sm, open(st_ + '.json', 'w'), indent=1, default=float); D.to_csv(st_ + '_rows.csv', index=False)
    print(json.dumps({k: v for k, v in Sm.items() if k != 'used'}, indent=1, default=float)); print('written', st_)


if __name__ == '__main__':
    main()
