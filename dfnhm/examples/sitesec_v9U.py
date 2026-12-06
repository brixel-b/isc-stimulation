"""Scenario v9-U (pre-registered 6 Dec 2026, log rev 318): v9 with ONE uniform zero-stress opening for all six stimulations.
MODE=a: per realisation, delta_U minimises the squared log10 errors of the six stimulated-interval T after HS1. MODE=b: delta_U = 81 um fixed.
Usage: LAMU=5 MODE=a TAG=_v9Ucal5 NP=2 python3 sitesec_v9U.py SEED0 NSEEDS. Never writes into a folder created with a different configuration."""
import os, sys, json, pickle, time, numpy as np
LAMU = os.environ.get('LAMU', '5'); MODE = os.environ.get('MODE', 'a')
os.environ.update(dict(SITE_L='80', SITE_DX='0.5', SUB='1', R_INT='0.5', SS_M='1e-7', FIT_WINDOWS='1', TAPER_R='0', SEG_RULES='1', BC='edge', MATCH_SRC_DP='0',
                       FIT_PROTO='v13', TSTRUCT='m14', DSCALE='1', HS1Z='', M14_SHIFT='4.0', RATE_FAC='4.0', LINE='1', LAM=LAMU, OPEN_MODE='patch', OMP_NUM_THREADS='1'))
ARGS = sys.argv[1:]; sys.argv = ['sitesec_v9U.py']
import sitesec as SS
from scipy.optimize import minimize_scalar
DFIX = 81e-6
def v9U_solve(S):
    fl = S['model'].fluid; it0 = SS.interval_T(S, S['bz']); A = SS.A; iv = {h: SS.INJ[h] for h in SS.ORDER if SS.INJ[h] in it0}
    tgt = {h: np.log10(SS.K.b_to_T(SS.K.T_to_b(it0[k], fl) + (A.loc[k, 'b1_um'] - A.loc[k, 'b0_um']) * 1e-6, fl)) for h, k in iv.items()}
    def err(d):
        it = SS.interval_T(S, SS.v8_apply(S, {h: d for h in SS.ORDER}, 'real')); return {h: np.log10(it[k]) - tgt[h] for h, k in iv.items()}
    if MODE == 'a':
        r = minimize_scalar(lambda d: sum(v ** 2 for v in err(d).values()), bounds=(0.0, 3e-3), method='bounded', options=dict(xatol=1e-7)); d = float(r.x)
    else: d = DFIX
    e = err(d)
    return {h: d for h in SS.ORDER}, dict(delta_um={h: round(d * 1e6, 2) for h in SS.ORDER}, mode=MODE, logT_err={h: round(float(v), 3) for h, v in e.items()}, target_logT={h: round(float(v), 3) for h, v in tgt.items()})
SS.v8_solve = v9U_solve
if __name__ == '__main__':
    from multiprocessing import Pool
    SIG = dict(scenario='v9U', LAM=float(LAMU), MODE=MODE, DFIX_um=DFIX * 1e6 if MODE == 'b' else None)
    if os.environ.get('TEST'):
        sd, out, dt = SS.job(int(os.environ['TEST'])); print('s', round(dt)); print(out['qc']['v8']); sys.exit()
    s0, ns = int(ARGS[0]), int(ARGS[1]); T0 = time.time()
    part = os.path.join(SS.cc.OUT, f"site{os.environ['TAG']}_parts"); assert 'v9U' in part, 'tag must contain v9U'; os.makedirs(part, exist_ok=True)
    sigf = os.path.join(part, 'CONFIG.json')
    if os.path.exists(sigf): assert json.load(open(sigf)) == SIG, f'{part} was created with another configuration: refusing to write'
    else: json.dump(SIG, open(sigf, 'w'))
    todo = [sd for sd in range(s0, s0 + ns) if not os.path.exists(os.path.join(part, f'patch_{sd}.pkl'))]
    with Pool(int(os.environ.get('NP', 2))) as pool:
        for sd, out, dt in pool.imap_unordered(SS.job, todo):
            out['params'].update(SIG); pickle.dump(out, open(os.path.join(part, f'patch_{sd}.pkl'), 'wb')); print(f'seed {sd} ({dt:.0f} s, total {(time.time()-T0)/60:.1f} min)', flush=True)
