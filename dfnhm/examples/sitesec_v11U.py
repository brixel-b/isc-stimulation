"""Scenario v11-U (protocol v11, approved 6 Dec 2026, log rev 334): the v9-U rule (ONE uniform zero-stress opening for all six stimulations)
on the v11 network: BC tunnel (TUN_BUF 1.5 m, no-flow edge) and the v11 stage-1 calibration (out/concept_campaign/v11_calibration.json).
MODE=a: per realisation, delta_U minimises the squared log10 errors of the six stimulated-interval T after HS1. MODE=b: delta_U = 81 um fixed (sensitivity).
Usage (run_v11.py does this): LAMU=5 MODE=a TAG=_v11Ucal5 NP=8 python sitesec_v11U.py SEED0 NSEEDS. Never writes into a folder created with another configuration."""
import os, sys, json, pickle, time, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
LAMU = os.environ.get('LAMU', '5'); MODE = os.environ.get('MODE', 'a')
CAL = json.load(open(os.path.join(HERE, 'out', 'concept_campaign', 'v11_calibration.json')))
os.environ.update(dict(SITE_L='80', SITE_DX='0.5', SUB='1', R_INT='0.5', SS_M='1e-7', FIT_WINDOWS='1', TAPER_R='0', SEG_RULES='1', BC='tunnel', TUN_BUF='1.5', MATCH_SRC_DP='0',
                       FIT_PROTO='v13', SAVE_CURVES='1', TSTRUCT='m14', DSCALE='1', HS1Z='', M14_SHIFT=str(CAL['M14_SHIFT']), RATE_FAC=str(20 / CAL['H']), LINE=str(CAL['LINE']),
                       LAM=LAMU, OPEN_MODE='patch', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1'))
ARGS = sys.argv[1:]; sys.argv = ['sitesec_v11U.py']
import sitesec as SS
from scipy.optimize import minimize_scalar
DFIX = 81e-6
def v11U_solve(S):
    fl = S['model'].fluid; it0 = SS.interval_T(S, S['bz']); A = SS.A; iv = {h: SS.INJ[h] for h in SS.ORDER if SS.INJ[h] in it0}
    tgt = {h: np.log10(SS.K.b_to_T(SS.K.T_to_b(it0[k], fl) + (A.loc[k, 'b1_um'] - A.loc[k, 'b0_um']) * 1e-6, fl)) for h, k in iv.items()}
    def err(d):
        it = SS.interval_T(S, SS.v8_apply(S, {h: d for h in SS.ORDER}, 'real')); return {h: np.log10(it[k]) - tgt[h] for h, k in iv.items()}
    if MODE == 'a':
        r = minimize_scalar(lambda d: sum(v ** 2 for v in err(d).values()), bounds=(0.0, 3e-3), method='bounded', options=dict(xatol=1e-7)); d = float(r.x)
    else: d = DFIX
    e = err(d)
    return {h: d for h in SS.ORDER}, dict(delta_um={h: round(d * 1e6, 2) for h in SS.ORDER}, mode=MODE, logT_err={h: round(float(v), 3) for h, v in e.items()}, target_logT={h: round(float(v), 3) for h, v in tgt.items()})
SS.v8_solve = v11U_solve
if __name__ == '__main__':
    from multiprocessing import Pool
    SIG = dict(scenario='v11U', LAM=float(LAMU), MODE=MODE, DFIX_um=DFIX * 1e6 if MODE == 'b' else None, BC='tunnel', TUN_BUF=1.5, calibration=CAL)
    s0, ns = int(ARGS[0]), int(ARGS[1]); T0 = time.time()
    part = os.path.join(SS.cc.OUT, f"site{os.environ['TAG']}_parts"); assert 'v11U' in part, 'tag must contain v11U'; os.makedirs(part, exist_ok=True)
    sigf = os.path.join(part, 'CONFIG.json')
    if os.path.exists(sigf): assert json.load(open(sigf)) == json.loads(json.dumps(SIG)), f'{part} was created with another configuration: refusing to write'
    else: json.dump(SIG, open(sigf, 'w'))
    todo = [sd for sd in range(s0, s0 + ns) if not os.path.exists(os.path.join(part, f'patch_{sd}.pkl'))]
    with Pool(int(os.environ.get('NP', 2))) as pool:
        for sd, out, dt in pool.imap_unordered(SS.job, todo):
            out['params'].update(SIG); pickle.dump(out, open(os.path.join(part, f'patch_{sd}.pkl'), 'wb')); print(f'seed {sd} ({dt:.0f} s, total {(time.time()-T0)/60:.1f} min)', flush=True)
