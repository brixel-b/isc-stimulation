"""DESCRIPTIVE (15 Dec 2026, Bernard 13:54): simulated pre/post constant-rate cross-hole tests from INJ1-1 and INJ2-4 on the best
network (36) of each model, with the field-equivalent stimulation increments after the full sequence (variants A and B), processed
like the field data (log-binning 20/decade, Bourdet L = 0.2) and the pre-registered boundary-time rule of boundary_prereg.md
(derivative maximum followed by a >= 30 % drop). Pre = pre rate; post = post rate (INJ1-1 50 -> 200 mL/min, INJ2-4 unchanged).
usage: python3 post_hoc/sim_boundary_best.py mb|v15 -> out/sim_boundary/<model>.npz"""
import os, sys, numpy as np
MODEL = sys.argv[1]; EX = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, EX); os.chdir(EX)
OUT = os.path.join(EX, 'out', 'sim_boundary'); os.makedirs(OUT, exist_ok=True); FN = os.path.join(OUT, f'{MODEL}.npz'); assert not os.path.exists(FN)
sys.argv = ['p3_model.py', MODEL, 'steps']
import p3_model as PMOD
from dfnhm import derivfit as DF
P3, PM = PMOD.P3, PMOD.PM
sd, nm, x = [m for m in P3.members(False) if int(m[0]) == 36][0]
fw = PM.forward(sd); MK = {v: P3.masks(fw, v) for v in ('A', 'B')}; D = dict(seed=int(sd))
SRC = ('inj1p1', 'inj2p4'); DROP = np.log10(1 / 0.7)
def tb_rule(td, d, ts):
    k = (td >= ts) & (d > 0); t, xx = td[k], np.log10(d[k])
    if len(t) < 3: return np.nan, False
    i = int(np.argmax(xx)); return (float(t[i]), True) if (i < len(xx) - 1 and np.min(xx[i + 1:]) <= xx[i] - DROP) else (float(t[-1]), False)
for st, inc in (('pre', np.zeros(len(fw.u['sid']))), ('A', P3.increment(fw, MK['A'], 'HS1')), ('B', P3.increment(fw, MK['B'], 'HS1'))):
    b, s, _ = P3.props(fw, x, inc); sol = fw.LT(fw.m, b=b, s=s)
    for src in SRC:
        if src not in fw.src: continue
        q0, q1, dur = fw.src[src]; post = st != 'pre'; Q = fw.PD.FAC * (q1 if post else q0) * fw.PD.MLMIN / fw.cc.H
        obs = [o for (s_, o) in fw.pairs if s_ == src]; t = np.asarray(fw.grid(1.0, dur, 40)); xh = fw.fxh(fw.m, src, obs, Q, t, sol)
        for o in obs:
            dp = np.asarray(xh['dp_obs'][o]) / 1e3; tb, pb = DF.logbin(t[1:], dp[1:], 1.0, dur); td, d = DF.bourdet(tb, pb)
            tbnd, ok = tb_rule(td, d, 10.0)
            D[f'{st}|{src}>{o}|td'], D[f'{st}|{src}>{o}|d'], D[f'{st}|{src}>{o}|tb'], D[f'{st}|{src}>{o}|ok'] = td, d, tbnd, ok
    print(MODEL, st, 'done', flush=True)
np.savez(FN, **D); print('saved', FN)
