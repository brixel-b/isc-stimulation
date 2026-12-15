"""DESCRIPTIVE (15 Dec 2026, Bernard 14:22): transient responses of the best network (36) of each model in the pre-stimulation state
with its best-fit Phase 2b parameters, for every source/pair of the calibration design (pre rates and durations), processed like the
field data (log-binning, Bourdet L = 0.2). usage: python3 post_hoc/sim_calib_best.py mb|v15 -> out/sim_calib/<model>.npz"""
import os, sys, numpy as np
MODEL = sys.argv[1]; EX = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, EX); os.chdir(EX)
OUT = os.path.join(EX, 'out', 'sim_calib'); os.makedirs(OUT, exist_ok=True); FN = os.path.join(OUT, f'{MODEL}.npz'); assert not os.path.exists(FN)
sys.argv = ['p3_model.py', MODEL, 'steps']
import p3_model as PMOD
from dfnhm import derivfit as DF
P3, PM = PMOD.P3, PMOD.PM
sd, nm, x = [m for m in P3.members(False) if int(m[0]) == 36][0]
fw = PM.forward(sd); b, s, _ = P3.props(fw, x, np.zeros(len(fw.u['sid']))); sol = fw.LT(fw.m, b=b, s=s); D = dict(seed=int(sd))
for src in sorted({p[0] for p in fw.pairs}):
    q0, q1, dur = fw.src[src]; Q = fw.PD.FAC * q0 * fw.PD.MLMIN / fw.cc.H
    obs = [o for (s_, o) in fw.pairs if s_ == src]; t = np.asarray(fw.grid(1.0, dur, 40)); xh = fw.fxh(fw.m, src, obs, Q, t, sol)
    for o in obs:
        dp = np.asarray(xh['dp_obs'][o]) / 1e3; tb, pb = DF.logbin(t[1:], dp[1:], 1.0, dur); td, d = DF.bourdet(tb, pb)
        D[f'{src}>{o}|tb'], D[f'{src}>{o}|pb'], D[f'{src}>{o}|td'], D[f'{src}>{o}|d'] = tb, pb, td, d
    print(MODEL, src, len(obs), flush=True)
np.savez(FN, **D); print('saved', FN)
