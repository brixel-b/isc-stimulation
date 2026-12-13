"""DESCRIPTIVE check (13 Dec 2026, Bernard 11:11 "ok"; not pre-registered, no refit): misfit to the PRE cross-hole data of the three
states of p3_diag_dechoke / p3_diag_shiftcond (best Phase 2 x; interval multiplier 0 in the two choke-free states), with the Phase 2
objective (floor 0.35, fitted = variant B kept pairs, held-out = PRP-observed pairs). Usage: python3 p3_diag_fitcheck.py SEED"""
import os, sys, json, glob, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import p2_baseline as PB   # sets the v13 environment
R, I = PB.R, PB.I; I.SIG_FLOOR_MODEL = PB.FLOOR
sd = int(sys.argv[1]); OUT = os.path.join(HERE, 'out', 'p3_diag_fitcheck'); fn = os.path.join(OUT, f'r{sd}.json'); assert not os.path.exists(fn), fn
x = np.array(min([json.load(open(f)) for f in glob.glob(os.path.join(PB.OUT, f'fit_r{sd}_*.json'))], key=lambda r: r['cost'])['x'])
O1 = R.field_obs(False); RF = R.rows_of(O1, R.KEEP); RH = R.rows_of(O1, lambda p: not R.KEEP(p))
def ev(f):
    o = dict(fitted=R.evaluate(f, O1, RF), heldout=R.evaluate(f, O1, RH))
    for k in ('logT', 'logS', 'logdp'):
        rr = [r for r in RF if r[1] == k]; o[f'fitted_{k}'] = R.evaluate(f, O1, rr)
    return o
res = {}
fw = R.fwd(sd); Z = fw.Z; res['cond'] = ev(R.model_feats(sd, 'pre', x))
xu = x.copy(); xu[I.ELEM.index('interval')] = 0.0; T0 = dict(Z.T0_IV)
for nm, upd in (('shiftcond', {k: v * 10 ** Z.M14_SHIFT for k, v in T0.items()}), ('dechoke', None)):
    Z.T0_IV.clear()
    if upd: Z.T0_IV.update(upd)
    try: R._FWS[sd] = I.Forward(sd)
    finally: Z.T0_IV.clear(); Z.T0_IV.update(T0)
    res[nm] = ev(R.model_feats(sd, 'pre', xu))
res['cond_interval0'] = None
R._FWS[sd] = I.Forward(sd); res['cond_interval0'] = ev(R.model_feats(sd, 'pre', xu))
os.makedirs(OUT, exist_ok=True); json.dump(dict(seed=sd, **res), open(fn, 'x'), indent=1)
print(sd, {k: (round(v['fitted']['rms_whitened'], 2), round(v['heldout']['rms_whitened'], 2)) for k, v in res.items()}, flush=True)
