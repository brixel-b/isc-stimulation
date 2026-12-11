"""SENS1: do the pair-scale results depend on INJ1.P1? Implements the Docs-log pre-registration of 11 Dec 2026
(approved by Bernard 13:57). Variants: V0 as reported (B4 set, 23 pairs); V1 INJ1.P1-source pairs excluded; V2 INJ1.P1 post responses
corrected for a -0.15 log rate artefact in dp/Q (applied analytically: dlogT -0.15, dlogS -0.15, dlogD unchanged), after verification
by refitting INJ1.P1->INJ2.P3 (post test inj1p1_d) with the protocol v1.3 fitter on dp scaled by 10^0.15.
Readings exactly as pre-registered. Bootstrap and B4 rules reused from b4_split.py (copied, unchanged).
  python sens1_inj1p1.py -> figures_out/sens1_summary.json"""
import os, sys, json, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE)
OUT = 'figures_out/sens1_summary.json'
NB = 10000; CORR = 0.15

def stats(x):
    D, T, S = x.dlogD_theis.values, x.dlogT_theis.values, x.dlogS_theis.values
    return dict(mean_dlogD=D.mean(), mean_dlogT=T.mean(), mean_dlogS=S.mean(), share_S=(-S.mean()) / D.mean() if D.mean() != 0 else np.nan,
                frac_pairs_S_down=float(np.mean(S < 0)), frac_pairs_T_up=float(np.mean(T > 0)), n_T_up=int(np.sum(T > 0)), n_S_down=int(np.sum(S < 0)))

def boot(x, cluster=False, seed=1):
    rng = np.random.default_rng(seed); out = []
    if cluster: groups = [g for _, g in x.groupby('source')]
    for _ in range(NB):
        if cluster: xb = pd.concat([groups[i] for i in rng.integers(0, len(groups), len(groups))])
        else: xb = x.iloc[rng.integers(0, len(x), len(x))]
        out.append(stats(xb))
    B = pd.DataFrame(out)
    return {k: [float(np.nanpercentile(B[k], 2.5)), float(np.nanpercentile(B[k], 97.5))] for k in ('mean_dlogD', 'mean_dlogT', 'mean_dlogS', 'share_S')}

def b4_reading(s, ci):
    if s['share_S'] > 0.5 and ci['share_S'][0] > 0.5: return 'STORAGE-DOMINATED'
    if s['share_S'] < 0.5 and ci['share_S'][1] < 0.5: return 'TRANSMISSIVITY-DOMINATED'
    return 'MIXED'

def verify():
    sys.path.insert(0, '/home/claude/rawcri'); import derivfit_v12 as F
    L = pd.read_csv('../../data/cri_paired_D_v12.csv'); row = L[(L.source == 'inj1p1') & (L.obs == 'inj2p3')].iloc[0]
    t, dp = F.series('post', 'inj1p1_d', 'inj2p3')
    res = {}
    for k, fac in (('orig', 1.0), ('scaled', 10 ** CORR)):
        tb, pb = F.logbin(t, dp * fac, row.ts_post, row.te_post)
        f = F.fit_curve(tb, pb, row.ts_post, row.te_post, row.r, False, Q_mlmin=row.Qpost); res[k] = f
    dT = np.log10(res['scaled']['T'] / res['orig']['T']); dS = np.log10(res['scaled']['S'] / res['orig']['S']); dD = res['scaled']['logD'] - res['orig']['logD']
    ok = abs(dT + CORR) <= 0.03 and abs(dS + CORR) <= 0.03 and abs(dD) <= 0.03
    return dict(shift_logT=float(dT), shift_logS=float(dS), shift_logD=float(dD), PASS=bool(ok))

if __name__ == '__main__':
    assert not os.path.exists(OUT)
    V = verify(); print('verification', V)
    if not V['PASS']: raise SystemExit('V2 verification failed: per pre-registration, refit all 5 INJ1.P1 pairs (not implemented here; report and stop)')
    d = pd.read_csv('../../data/cri_paired_D_v12.csv'); d = d[d.usable.astype(bool)].reset_index(drop=True); assert len(d) == 23
    v0 = d; v1 = d[d.source != 'inj1p1']
    v2 = d.copy(); m = v2.source == 'inj1p1'; v2.loc[m, 'dlogT_theis'] -= CORR; v2.loc[m, 'dlogS_theis'] -= CORR
    R = dict(verification=V, n_inj1p1_pairs=int(m.sum()))
    for name, x in (('V0', v0), ('V1', v1), ('V2', v2)):
        s = {k: (float(v) if not isinstance(v, int) else v) for k, v in stats(x).items()}; ci = boot(x)
        R[name] = dict(n=int(len(x)), sources=sorted(x.source.unique()), **s, ci=ci, ci_cluster_by_source=boot(x, cluster=True) if x.source.nunique() >= 3 else None,
                       b4_reading=b4_reading(s, ci))
    m0, m1, c1 = R['V0']['mean_dlogD'], R['V1']['mean_dlogD'], R['V1']['ci']['mean_dlogD']
    if c1[0] <= 0 <= c1[1]: c = 'NOT ROBUST'
    elif abs(m1 - m0) <= 0.10: c = 'ROBUST'
    else: c = 'DEPENDENT ON INJ1.P1, but still positive'
    R['C1_pair_gain_reading'] = c
    R['B4_wording'] = 'MIXED' if all(R[v]['b4_reading'] == 'MIXED' for v in ('V0', 'V1', 'V2')) else 'MIXED, sensitive to INJ1.P1'
    json.dump(R, open(OUT, 'w'), indent=1); print(json.dumps(R, indent=1))
