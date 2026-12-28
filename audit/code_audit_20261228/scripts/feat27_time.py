"""Audit (28 Dec 2026): time-step convergence of the DOWNSTREAM features (scen_v26 run(): windows_lib onset log_ton, ON-test onset ton_on,
Theis logT/logS in the field window, Barker n) for network 27, v16u8, closed edge, states pre'/GK9o from out/scen_v27_store.
Feature code copied from scen_v26.py lines 272-292 (unchanged); only the steps per decade of decade_grid vary.
usage: python3 -I feat27_time.py <state> <DT> <scheme be|trbdf2> <out.json>"""
import os, sys, json, numpy as np, pandas as pd
REPO = '/home/claude/audit_clone_20261228'; EX = os.path.join(REPO, 'dfnhm', 'examples'); WD = os.path.join(EX, 'field_analysis', 'windows')
st, DT, scheme, OUTF = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4]; assert not os.path.exists(OUTF)
os.environ['P2N_BC'] = 'noflow'; sys.path[:0] = [WD, EX, os.path.dirname(EX), os.path.join(EX, 'field_analysis')]
import p2n_core as C
CAL = json.load(open(os.path.join(EX, 'out', 'p2n', 'v16u8_L160_noflow', '2a_choice.json'), encoding='utf-8')); I = C.setup_env('v16u8', CAL, 160)
os.environ['TIME_SCHEME'] = scheme
sd = 27; M = C.Model(I, sd); fw = M.fw; net = fw.m.net
from dfnhm.model import decade_grid
Z = np.load(os.path.join(EX, 'out', 'scen_v27_store', 'v16u8', f'seg_{sd}.npz'))
P = C.P; WP = pd.read_csv(os.path.join(EX, 'out', 'windows', 'pairs.csv')).set_index(['source', 'obs'])
sig_post = {(r.source, r.obs): float(r.post_sigma) for r in P.itertuples()}
ON_K, ON_HOLD, ON_SMOOTH, ON_BASE = 3.0, 60, 60, 10
THETA = {(r.source, r.obs): ON_K * max(r.pre_sigma / r.Qpre, r.post_sigma / r.Qpost) for r in P.itertuples()}
TSTAR = {(r.source, r.obs): float(r.tstar) for r in P.itertuples()}
q_post = {s: float(x.Qpost.iloc[0]) for s, x in P.groupby('source')}
def _rmed(x, n): return pd.Series(x).rolling(n, center=True, min_periods=1).median().values
def on_onset(t, x, Q, theta, tstar):
    m = t <= tstar; t, x = t[m], np.nan_to_num(x[m], nan=np.nanmedian(x[m])); s = _rmed(x, ON_SMOOTH)
    p = (s - np.median(s[t <= ON_BASE])) / Q; above = (p > theta).astype(int)
    if len(above) < ON_HOLD: return np.nan
    c = np.convolve(above, np.ones(ON_HOLD, int), "valid"); j = np.where(c == ON_HOLD)[0]
    return float(t[j[0]]) if len(j) else np.inf
post = st != 'pre'; sol = fw.LT(fw.m, b=Z[f'b_{st}'], s=Z[f's_{st}']); out = {}; curves = {}
TCHK = np.array([10.0, 30.0, 100.0, 300.0, 1000.0, 3000.0])
for src in sorted({p[0] for p in M.pairs}):
    q0, q1, dur = fw.src[src]; Q = fw.PD.FAC * (q1 if post else q0) * fw.PD.MLMIN / fw.cc.H; obs = [o for (s_, o) in M.pairs if s_ == src]
    t = np.asarray(decade_grid(1.0, dur, DT)); xh = fw.fxh(fw.m, src, obs, Q, t, sol)
    for o in obs:
        out[(src, o)] = (t, np.asarray(xh['dp_obs'][o]) / 1e3, dur)
        tk = TCHK[TCHK <= t[-1]]; curves[f'{src}>{o}'] = dict(t=tk.tolist(), dp=np.interp(tk, t, np.asarray(xh['dp_obs'][o]) / 1e3).tolist(), on_grid=[bool(np.any(np.isclose(t, x))) for x in tk])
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
    f['log_dp_end'] = float(np.log10(max(dp[-1], 1e-300)))
    feats[f'{p[0]}>{p[1]}'] = f
json.dump(dict(state=st, DT=DT, scheme=scheme, feats=feats, curves=curves), open(OUTF, 'x', encoding='utf-8'), default=float)
print(st, DT, scheme, 'pairs', len(feats), 'done', flush=True)
