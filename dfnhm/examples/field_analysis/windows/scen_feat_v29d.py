"""scen_feat_v29d (29 Dec 2026, wsens_prereg.md): the per-pair features of scen_v28 recomputed with the 160 m domain edge drained (dp = 0 at
every edge node), for the states of out/scen_gk9_v28 (read from seg_<seed>.npz: apertures and storage unchanged). The feature code (run())
is copied from scen_v28.py unchanged; the set-up lines are those of scen_v28.job. Output: out/scen_gk9_v29d/v16u8/r<seed>.json (same keys
as scen_v28: states, qc, plus 'edge': 'drained').
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B scen_feat_v29d.py <seeds>"""
import os, sys, json, numpy as np, pandas as pd
for k, v in dict(P2N_BC="noflow", OVR_SITESEC="sitesec_v16", IV_T0="refit_v2", SITE_DX="0.25", TIME_SCHEME="trbdf2", OMP_NUM_THREADS="1").items(): os.environ[k] = v
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); sys.path[:0] = [WD, EX, os.path.dirname(EX)]
OUT = os.path.join(EX, "out", "scen_gk9_v29d", "v16u8"); os.makedirs(OUT, exist_ok=True)
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"), encoding="utf-8"))
STATES = ('G2', 'K9o2', 'GK9o2m', 'GK9o2'); QC_SOURCES = ('inj1p1', 'inj1p4', 'inj2p4', 'prp1p2')
ON_K, ON_HOLD, ON_SMOOTH, ON_BASE = 3.0, 60, 60, 10
def _rmed(x, n): return pd.Series(x).rolling(n, center=True, min_periods=1).median().values
def on_onset(t, x, Q, theta, tstar):   # copied from scen_v28 (= field_analysis/onset/onset.py), unchanged
    m = t <= tstar; t, x = t[m], np.nan_to_num(x[m], nan=np.nanmedian(x[m])); s = _rmed(x, ON_SMOOTH)
    p = (s - np.median(s[t <= ON_BASE])) / Q; above = (p > theta).astype(int)
    if len(above) < ON_HOLD: return np.nan
    c = np.convolve(above, np.ones(ON_HOLD, int), "valid"); j = np.where(c == ON_HOLD)[0]
    return float(t[j[0]]) if len(j) else np.inf
def job(sd):
    fn = os.path.join(OUT, f'r{sd}.json'); assert not os.path.exists(fn)
    import p2n_core as C
    from dfnhm.qc import transient_qc, settings, gate
    from dfnhm.flow import L_MIN
    I = C.setup_env('v16u8', CAL, 160); M = C.Model(I, sd); fw = M.fw; net = fw.m.net
    X = np.asarray(net.nodes); lo, hi = X.min(0), X.max(0); edge = np.where((np.abs(X - lo) < 1e-6).any(1) | (np.abs(X - hi) < 1e-6).any(1))[0]
    type(net).outer_nodes = property(lambda self: edge)   # drained edge (the only change)
    P = C.P; WP = pd.read_csv(os.path.join(EX, 'out', 'windows', 'pairs.csv')).set_index(['source', 'obs'])
    sig_post = {(r.source, r.obs): float(r.post_sigma) for r in P.itertuples()}
    THETA = {(r.source, r.obs): ON_K * max(r.pre_sigma / r.Qpre, r.post_sigma / r.Qpost) for r in P.itertuples()}
    TSTAR = {(r.source, r.obs): float(r.tstar) for r in P.itertuples()}
    q_post = {s: float(x.Qpost.iloc[0]) for s, x in P.groupby('source')}
    Z = np.load(os.path.join(EX, 'out', 'scen_gk9_v28', 'v16u8', f'seg_{sd}.npz')); assert np.array_equal(np.asarray(net.seg_i), Z['seg_i'])
    res = dict(model='v16u8', seed=sd, edge='drained', n_edge_nodes=int(len(edge)), states_from='out/scen_gk9_v28 seg npz',
               qc=dict(settings=settings(), SITE_DX=os.environ.get('SITE_DX'), L_MIN=float(L_MIN), scheme=os.environ.get('TIME_SCHEME'),
                       time_grid=dict(t_min=1.0, per_decade=12, t_max='t* per source'), transient={}), states={})
    def run(state, bseg, sseg, post):   # copied from scen_v28.job.run, unchanged
        sol = fw.LT(fw.m, b=bseg, s=sseg); out = {}; qcs = []
        for src in sorted({p[0] for p in M.pairs}):
            q0, q1, dur = fw.src[src]; Q = fw.PD.FAC * (q1 if post else q0) * fw.PD.MLMIN / fw.cc.H; obs = [o for (s_, o) in M.pairs if s_ == src]
            t = np.asarray(fw.grid(1.0, dur, 12)); xh = fw.fxh(fw.m, src, obs, Q, t, sol)
            for o in obs: out[(src, o)] = (t, np.asarray(xh['dp_obs'][o]) / 1e3, dur)
            if src in QC_SOURCES:
                r = transient_qc(sol, t, {int(net.wells[src]): Q}); r.update(src=src, n_steps=int(len(t)), t_max=float(t[-1])); qcs.append(r)
        res['qc']['transient'][state] = gate(*qcs)
        feats = {}
        for p, (t, dp, dur) in out.items():
            q = q_post[p[0]] if post else M.q[p[0]]; sg = sig_post[p] if post else M.sig[p]
            t1 = np.arange(0.0, np.floor(dur) + 1.0); x1 = np.interp(t1, np.r_[0.0, t[t > 0]], np.r_[0.0, dp[t > 0]])
            R = M.WL.process(t1, x1, q, sg, dur); f = dict(resp=bool(np.isfinite(R['ton'])), log_ton=float(np.log10(R['ton'])) if np.isfinite(R['ton']) else None)
            th_on = THETA.get(p, np.nan); f['ton_on'] = on_onset(t1, x1, q, th_on, TSTAR.get(p, dur)) if np.isfinite(th_on) else None
            c = 'post' if post else 'pre'
            if p in WP.index and bool(WP.loc[p].get(f'usable_{c}', False)) and np.isfinite(WP.loc[p][f'ton_{c}']):
                ts, te = float(WP.loc[p][f'ton_{c}']), float(WP.loc[p][f'tend_{c}'])
                th = M.WL.fit(R['tb'], R['pb'], ts, te, M.r[p], False); g = M.WL.fit(R['tb'], R['pb'], ts, te, M.r[p], True)
                if th is not None and th['rms_p'] <= 0.1 and th['rms_d'] <= 0.2:
                    T = M.WL.QM3 / (4 * np.pi * th['C_kPa'] * 1000 / 9810.0); Sx = 4 * T * th['tc'] / M.r[p] ** 2; f.update(logT=float(np.log10(T)), logS=float(np.log10(Sx)))
                if g is not None and g['rms_p'] <= 0.1 and g['rms_d'] <= 0.2: f['n'] = float(g['n'])
            feats[f'{p[0]}>{p[1]}'] = f
        return feats
    res['states']['pre'] = run('pre', Z['b_pre'], Z['s_pre'], False)
    for k in STATES: res['states'][k] = run(k, Z[f'b_{k}'], Z[f's_{k}'], True)
    with open(fn, 'x', encoding='utf-8') as h: json.dump(res, h)
    print(sd, 'done; max mass err', max(q['rel_mass_error'] for v in res['qc']['transient'].values() for q in v), flush=True)
if __name__ == '__main__':
    for s in [int(v) for v in sys.argv[1].split(',')]: job(s)
