"""DFN pressure curves at the field observers for the field source tests, before and after the six stimulations (v6 main settings,
real event locations). Saves per network: t, dp_obs per (source, observer), pre and post. usage: python model_curves.py SEED"""
import os, sys, pickle, numpy as np
os.environ.update(SITE_L='80', SITE_DX='0.5', SUB='1', R_INT='0.5', SS_M='1e-7', RATE_FAC='2', FIT_WINDOWS='1', TAPER_R='0', DELTA='80e-6', EV_DIST='1.0',
                  F_CLOSE='0.35', OMP_NUM_THREADS='1', ALPHA='1e5', BG='1e3', LINE='1', SEG_RULES='1', BC='edge', MATCH_SRC_DP='0', OPEN_MODE='events', TAG='_curves')
import sitesec as Z, proto_domain as PD
from dfnhm.model import LinearTransient, decade_grid, fast_crosshole
sd = int(sys.argv[1]); PD.FAC = Z.FAC; S = Z.setup(sd); bz = S['bz']
for h in Z.ORDER: bz, _ = Z.stimulate(S, bz, h)
out = {}
for tag, z, post in (('pre', S['bz'], False), ('post', bz, True)):
    b, s = Z.insitu(S, z); sol = LinearTransient(S['model'], b=b, s=s)
    for src, (nm, q0, q1, dur) in Z.SRC.items():
        Q = PD.FAC * (q1 if post else q0) * PD.MLMIN / PD.cc.H; t = decade_grid(1.0, dur, 12); obs = [r for r in Z.IVS if r != src]
        xh = fast_crosshole(S['model'], src, obs, Q, t, sol)
        out[(tag, src)] = dict(t=np.asarray(t), dp={r: np.asarray(v) for r, v in xh['dp_obs'].items()})
os.makedirs('out/concept_campaign/model_curves', exist_ok=True); pickle.dump(out, open(f'out/concept_campaign/model_curves/{sd}.pkl', 'wb')); print(sd, 'done', flush=True)
