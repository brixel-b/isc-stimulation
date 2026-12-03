"""PROTOCOL v9 (rev 1, approved 3 Dec 2026): M14 network + v8 stimulation rule, lambda calibrated on bulk dlogD (calibration networks 3-26),
tested on held-out networks 27-50 against dlogT, dlogS, dn and the C1 control. Fully automatic, resumable. Usage: python run_v9.py --np 8
Stages: 1 calibration (pre-stimulation; shift x H x source) | 2 lambda grid 0..6 m on seeds 3-26 | 3 held-out v9 + C1 on seeds 27-50 |
4 sensitivities (trend without the ND tests; sigma 1.0; sigma 2.5): shift re-calibrated (H, source fixed), lambda grid on seeds 3-10, held-out 27-42.
Progress in run_v9.log ('ALL DONE' at the end). Selections are written to out/concept_campaign/v9_*.json."""
import os, sys, json, glob, re, pickle, subprocess, time, numpy as np
here = os.path.dirname(os.path.abspath(__file__)); os.chdir(here)
NP = int(sys.argv[sys.argv.index('--np') + 1]) if '--np' in sys.argv else max(2, (os.cpu_count() or 4) // 2)
OUT = 'out/concept_campaign'; LAMS = (0, 1, 2, 3, 4, 5, 6); FIELD_D = 0.427
BASE = dict(SITE_L='80', SITE_DX='0.5', SUB='1', R_INT='0.5', SS_M='1e-7', FIT_WINDOWS='1', TAPER_R='0', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1',
            SEG_RULES='1', BC='edge', MATCH_SRC_DP='0', FIT_PROTO='v13', SAVE_CURVES='1', TSTRUCT='m14', DSCALE='1', HS1Z='', NP=str(NP))
log = open('run_v9.log', 'a'); T0 = time.time()
def say(s): print(s, flush=True); log.write(s + '\n'); log.flush()
def sim(tag, s0, n, mode, env):
    e = {**os.environ, **BASE, **env, 'TAG': tag, 'OPEN_MODE': mode}
    p = subprocess.Popen([sys.executable, 'sitesec.py', str(s0), str(n)], env=e, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    for line in p.stdout:
        if any(k in line for k in ('seed', 'QC WARNING', 'Traceback', 'Error')): say(f'{tag} {mode}: {line.strip()}  [{(time.time() - T0) / 3600:.2f} h]')
    p.wait()
def netmean_D(tag, mode):
    import analyse_v7 as V
    R = {int(re.findall(r'_(\d+)\.pkl', f)[0]): pickle.load(open(f, 'rb')) for f in glob.glob(f'{OUT}/site{tag}_parts/{mode}_[0-9]*.pkl')}
    s = sorted(R); A = V.arr(R, s, 'HS1', 1); return float(np.nanmedian(np.nanmean(A[:, V.U], 1)))
def pipeline(name, extra, calib_fix=None, cal_seeds=(3, 24), test_seeds=(27, 24)):
    cdir = f'{OUT}/calib_{name}'
    if not os.path.exists(f'{cdir}_choice.json'):
        say(f'{name}: stage 1 calibration  [{(time.time() - T0) / 3600:.2f} h]')
        args = [sys.executable, 'calib_v9.py', cdir, '--np', str(NP)] + (['--fix', str(calib_fix[0]), str(calib_fix[1])] if calib_fix else []) + [f'{k}={v}' for k, v in extra.items()]
        subprocess.run(args, check=True)
    ch = json.load(open(f'{cdir}_choice.json')); say(f'{name}: calibration choice {ch}')
    env = {**extra, 'M14_SHIFT': str(ch['M14_SHIFT']), 'RATE_FAC': str(20 / ch['H']), 'LINE': str(ch['LINE'])}
    res = {}
    for lam in LAMS:
        tag = f'_{name}_cal_lam{lam}'; sim(tag, cal_seeds[0], cal_seeds[1], 'patch', {**env, 'LAM': str(lam)}); res[lam] = netmean_D(tag, 'patch')
    lam = min(LAMS, key=lambda l: abs(res[l] - FIELD_D)); json.dump(dict(calibration=ch, lam_grid=res, lam=lam), open(f'{OUT}/v9_{name}_choice.json', 'w'))
    say(f'{name}: lambda grid {res} -> lambda = {lam} m')
    sim(f'_{name}_test', test_seeds[0], test_seeds[1], 'patch', {**env, 'LAM': str(lam)}); sim(f'_{name}_testC1', test_seeds[0], test_seeds[1], 'patch_mis', {**env, 'LAM': str(lam)})
    return ch
say(f'start {time.ctime()}  NP={NP}')
main = pipeline('v9', {})
for name, extra in (('v9s_noND', dict(M14_A='-8.86', M14_B='-1.35', M14_SIG='1.6')), ('v9s_sig10', dict(M14_SIG='1.0')), ('v9s_sig25', dict(M14_SIG='2.5'))):
    pipeline(name, extra, calib_fix=(main['H'], main['LINE']), cal_seeds=(3, 8), test_seeds=(27, 16))
say('ALL DONE')
