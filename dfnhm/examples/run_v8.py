"""PROTOCOL v8 rev 1/1a (approved 3 Dec 2026, option 1 = v7 base network, run size B). Cross-platform, resumable (finished seeds are skipped).
Usage (from this folder):  python run_v8.py --np 8
Ensembles: v8a (patch only), C1 (misplaced zone), C2 (hydraulic proximity) with 48 networks (seeds 3-50);
sensitivities with 16 networks (seeds 3-18): decay length 1, 2, 4 m; halved pulse-test gain; HS1 patch on S1.2.
Progress: one line per finished network in run_v8.log; 'ALL DONE' at the end."""
import os, sys, subprocess, time
here = os.path.dirname(os.path.abspath(__file__)); os.chdir(here)
NP = int(sys.argv[sys.argv.index('--np') + 1]) if '--np' in sys.argv else max(2, (os.cpu_count() or 4) // 2)
BASE = dict(SITE_L='80', SITE_DX='0.5', SUB='1', R_INT='0.5', SS_M='1e-7', FIT_WINDOWS='1', TAPER_R='0', DELTA='80e-6', EV_DIST='1.0', F_CLOSE='0.35',
            OMP_NUM_THREADS='1', MKL_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', SEG_RULES='1', BC='edge', MATCH_SRC_DP='0', FIT_PROTO='v13', SAVE_CURVES='1',
            ALPHA='1e5', BG='1e4', LINE='1', RATE_FAC='4', LAM='0', DSCALE='1', HS1Z='', NP=str(NP))
JOBS = [('_v8a', 3, 48, 'patch', {}), ('_v8_C1', 3, 48, 'patch_mis', {}), ('_v8_C2', 3, 48, 'patch_prox', {}),
        ('_v8_lam1', 3, 16, 'patch', dict(LAM='1')), ('_v8_lam2', 3, 16, 'patch', dict(LAM='2')), ('_v8_lam4', 3, 16, 'patch', dict(LAM='4')),
        ('_v8_half', 3, 16, 'patch', dict(DSCALE='0.5')), ('_v8_hs1z', 3, 16, 'patch', dict(HS1Z='S1.2'))]
log = open('run_v8.log', 'a'); T0 = time.time()
def say(s): print(s, flush=True); log.write(s + '\n'); log.flush()
say(f'start {time.ctime()}  NP={NP}')
for tag, s0, n, mode, extra in JOBS:
    env = {**os.environ, **BASE, **extra, 'TAG': tag, 'OPEN_MODE': mode}
    p = subprocess.Popen([sys.executable, 'sitesec.py', str(s0), str(n)], env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    for line in p.stdout:
        if any(k in line for k in ('seed', 'QC WARNING', 'Traceback', 'Error')): say(f'{tag} {mode}: {line.strip()}  [{(time.time() - T0) / 3600:.2f} h]')
    p.wait()
say('ALL DONE')
