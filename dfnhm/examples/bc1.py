"""BC1: tunnel boundary test for the v13 model (pre-registered 12 Dec 2026 before any BC1 output; Bernard approved 16:25).

Why: the v13 calibrated model flattens (derivative falls) in the INJ2.P4 long-test pairs from ~1e3-1e4 s, earlier than the field, and
has no late-arrival group (field arrivals >= 1e3 s); the drained-tunnel boundary is the suspected cause (v13 figures, 12 Dec).
Code change (sitesec_v13.py): TUN_SKIN = log10 T multiplier on non-borehole sub-cells in a band of width SKIN_W = 0.5 m outside the drained
buffer (distance to tunnel trace in (TUN_BUF, TUN_BUF + 0.5]); applied on sub-cells before series averaging -> mesh-independent.
Default 0 = unchanged.
Variants (v13 numerics: sitesec_v13, M14_EPS_LAMBDA 0.5, SITE_DX 0.25, TIME_SCHEME trbdf2, FEAT_GRID fixed; H 5 m, point source):
  B0 base: BC tunnel, TUN_BUF 1.5, skin 0      B1 TUN_BUF 0.5      B2 TUN_BUF 3.0
  B3 skin -1      B4 skin -2      B5 skin -3      B6 BC edge (p0 on the 80 m section edge, tunnels not drained)
  each at M14_SHIFT 3.0, 3.5, 4.0; realisations 3-8 (126 runs).
Metrics:
  score  = calibration objective (calib_v9 formula, medians over realisations); each variant evaluated at its best shift of the three.
  M1     = median over realisations and the field INJ2.P4 pairs (cri_paired_D_v12) of log10(t_dec model / t_dec field);
           t_dec = first time after the running maximum of the Bourdet derivative (20 bins/decade, L 0.2, t >= 10 s, d > 0) at which
           d < 0.5 x running max; censored at the record end (field) / window end (model) if it never happens.
  M2     = share of the 36 pairs with arrival >= 1e3 s, model (pooled realisations; non-responders not late) minus field (ts_pre).
Decision (pre-registered): admissible = best score <= B0 best score + 0.10. Choose the admissible variant with the smallest |M1|; adopt it
for the refits only if |M1| is at least 0.2 log smaller than B0's; otherwise keep B0. M2 reported, not used in the decision.
  python bc1.py run   -> out/bc1/{V}_{shift}_r{seed}.pkl        python bc1.py  -> figures_out/bc1_summary.json"""
import os, sys, json, glob, pickle, itertools, numpy as np, pandas as pd
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '..'))
OUT, SUM = 'out/bc1', 'figures_out/bc1_summary.json'
V = dict(B0_base={}, B1_buf05=dict(TUN_BUF='0.5'), B2_buf30=dict(TUN_BUF='3.0'), B3_skin1=dict(TUN_SKIN='-1'), B4_skin2=dict(TUN_SKIN='-2'),
         B5_skin3=dict(TUN_SKIN='-3'), B6_edge=dict(BC='edge'))
SHIFTS, SEEDS, H, LINE = (3.0, 3.5, 4.0), range(3, 9), 5.0, 0
RAW = '/home/claude/raw/precri/preCri/01_raw files'


def one(a):
    v, sh, sd = a; fn = f'{OUT}/{v}_{sh:+.1f}_r{sd}.pkl'
    if os.path.exists(fn): return
    os.environ.update({**dict(SITE_DX='0.25', M14_EPS_LAMBDA='0.5', TIME_SCHEME='trbdf2', FEAT_GRID='fixed', PROTO_DOMAIN='proto_domain_v13',
        SUB='1', BC='tunnel', TUN_BUF='1.5', TUN_SKIN='0', SITE_L='80', R_INT='0.5', SS_M='1e-7', RATE_FAC=str(20 / H), OPEN_MODE='patch',
        FIT_WINDOWS='1', LINE=str(LINE), OMP_NUM_THREADS='1', FIT_PROTO='v13', TAPER_R='0', SEG_RULES='1', MATCH_SRC_DP='0', TSTRUCT='m14',
        M14_SHIFT=str(sh), SAVE_CURVES='1'), **V[v]})
    import importlib, sitesec_v13 as Z; importlib.reload(Z)
    _, o, _ = Z.job(sd, full=False)
    F = pd.read_csv('../../data/cri_paired_D_v12.csv'); L = o['links0']; r, t, s = [], [], []
    for x in F.itertuples():
        q = L[(x.source, x.obs)]; r.append(q[0])
        if x.usable and q[0] and q[3] > 0: t.append(np.log10(q[3] * H / x.T0)); s.append(np.log10(q[2] * H / x.S0))
    dp = [np.log10(val / Z.SRCDP[k][0]) for k, val in o['dpw']['pre'].items()]
    pickle.dump(dict(v=v, shift=sh, seed=sd, resp=np.mean(r), dlogT=np.median(t) if t else np.nan, dlogS=np.median(s) if s else np.nan,
                     logdp=np.median(dp), curves=o['curves']['pre'], n_drained=o['drained']), open(fn, 'wb'))


def tdec(t, dp, tmax):
    from dfnhm import derivfit as DF
    m = (t >= 1) & (t <= tmax) & np.isfinite(dp)
    tb, pb = DF.logbin(t[m], dp[m], 1.0, tmax); k = pb > 0
    if k.sum() < 8: return np.nan
    td, d = DF.bourdet(tb[k], pb[k]); s = (td >= 10) & (d > 0); td, d = td[s], d[s]
    if len(d) < 5: return np.nan
    rm = np.maximum.accumulate(d)
    for i in range(1, len(d)):
        if d[i] < 0.5 * rm[i] and rm[i] > rm[0]: return float(td[i])
    return float(tmax)


def summary():
    assert not os.path.exists(SUM)
    from dfnhm import derivfit as DF
    from scipy.interpolate import PchipInterpolator
    P = pd.read_csv('../../data/cri_paired_D_v12.csv'); W = pd.read_csv('../../data/cri_paired_D.csv'); SG = pd.read_csv('../../data/field_sigma_v13.csv')
    win = {(r.source, r.obs): float(r.window_s) for r in W.itertuples()}; sig = {(r.source, r.obs): float(r.sigma) for r in SG[SG.campaign == 'pre'].itertuples()}
    d = pd.read_csv(f'{RAW}/inj2p4/cri_inj2p4_mon_bu.txt', sep='\t'); d2 = pd.read_csv(f'{RAW}/inj2p4/cri_inj2p4_inj_bu.txt', sep='\t')
    fc = {c.replace('_', ''): (d.e_time.values.astype(float), d[c].values.astype(float)) for c in d.columns[1:]}
    fc.update({c.replace('_', ''): (d2.e_time.values.astype(float), d2[c].values.astype(float)) for c in d2.columns[1:]})
    obs24 = [o for o in P[P.source == 'inj2p4'].obs if o in fc]
    tf = {o: tdec(*fc[o], fc[o][0].max()) for o in obs24}
    field_late = float(np.mean(P.ts_pre.values >= 1e3))
    R = [pickle.load(open(f, 'rb')) for f in glob.glob(f'{OUT}/*.pkl')]; D = pd.DataFrame([{k: r[k] for k in ('v', 'shift', 'seed', 'resp', 'dlogT', 'dlogS', 'logdp')} for r in R])
    g = D.groupby(['v', 'shift'])[['resp', 'dlogT', 'dlogS', 'logdp']].median(); g['score'] = g.dlogT ** 2 + g.dlogS ** 2 + g.logdp ** 2 + 4 * (1 - g.resp) ** 2; g = g.reset_index()
    out = dict(field=dict(tdec_inj2p4={o: tf[o] for o in obs24}, late_share=field_late), variants={})
    for v in V:
        gv = g[g.v == v]; b = gv.loc[gv.score.idxmin()]; sh = float(b['shift']); M1, late = [], []
        for r in R:
            if r['v'] != v or r['shift'] != sh: continue
            t, ob = r['curves']['inj2p4']; t = np.asarray(t)
            for o in obs24:
                if o in ob and np.isfinite(tf[o]):
                    w = win.get(('inj2p4', o), t[-1]); tm = tdec(t, np.asarray(ob[o]) / 1e3, w)
                    if np.isfinite(tm): M1.append(np.log10(tm / tf[o]))
            for x in P.itertuples():
                tt, oo = r['curves'][x.source]; tt = np.asarray(tt); w = win.get((x.source, x.obs), tt[-1]); kk = (tt > 0) & (tt <= w * (1 + 1e-9))
                q = 10 ** ((np.arange(0, int(np.floor(np.log10(tt[kk][-1]) * DF.NBIN)) + 1) + 0.5) / DF.NBIN); q = q[(q >= 1) & (q <= tt[kk][-1])]
                gg = DF.diagnose(q, PchipInterpolator(np.log(tt[kk]), np.asarray(oo[x.obs])[kk])(np.log(q)) / 1e3, w, sigma=sig.get((x.source, x.obs), 0.03))
                late.append(bool(gg['ok'] and gg['ts'] >= 1e3))
        out['variants'][v] = dict(best_shift=sh, score=float(b.score), resp=float(b.resp), dlogT=float(b.dlogT), dlogS=float(b.dlogS), logdp=float(b.logdp),
                                  M1=float(np.median(M1)) if M1 else None, n_M1=len(M1), M2=float(np.mean(late) - field_late),
                                  scores_by_shift={f'{s:+.1f}': float(x) for s, x in zip(gv['shift'], gv.score)})
    b0 = out['variants']['B0_base']; adm = {v: x for v, x in out['variants'].items() if x['score'] <= b0['score'] + 0.10 and x['M1'] is not None}
    best = min(adm, key=lambda v: abs(adm[v]['M1'])); adopt = best if abs(adm[best]['M1']) <= abs(b0['M1']) - 0.2 else 'B0_base'
    out['decision'] = dict(admissible=sorted(adm), best_admissible=best, ADOPT=adopt)
    json.dump(out, open(SUM, 'w'), indent=1); print(json.dumps(out, indent=1))


if __name__ == '__main__':
    if sys.argv[1:] and sys.argv[1] == 'run':
        os.makedirs(OUT, exist_ok=True)
        with Pool(2) as p: p.map(one, list(itertools.product(V, SHIFTS, SEEDS)), chunksize=1)
    else: summary()
