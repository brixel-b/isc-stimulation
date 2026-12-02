"""PROTOCOL v7 steps 3-4, cross-platform twin of run_v7_sens.sh (Windows/conda, WSL or Linux). Resumable: finished seeds are skipped.
Usage (from this folder):  python run_v7_sens.py            (NP = number of physical cores, default: os.cpu_count() // 2, at least 2)
                           python run_v7_sens.py --np 8
Runs: extension of the top-ranked setting to seeds 19-50, then the 14 sensitivity ensembles (see run_v7_sens.sh for the rationale).
Progress: one line per finished network in run_v7_sens.log; 'ALL DONE' at the end."""
import os, sys, json, subprocess, time
here = os.path.dirname(os.path.abspath(__file__)); os.chdir(here)
NP = int(sys.argv[sys.argv.index('--np') + 1]) if '--np' in sys.argv else max(2, (os.cpu_count() or 4) // 2)
BASE = dict(SITE_L='80', SITE_DX='0.5', SUB='1', R_INT='0.5', SS_M='1e-7', FIT_WINDOWS='1', TAPER_R='0', DELTA='80e-6', EV_DIST='1.0', F_CLOSE='0.35',
            OMP_NUM_THREADS='1', MKL_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', SEG_RULES='1', BC='edge', MATCH_SRC_DP='0', FIT_PROTO='v13', SAVE_CURVES='1',
            ALPHA='1e5', BG='1e4', LINE='1', RATE_FAC='4', NP=str(NP))
C = json.load(open('out/concept_campaign/calib_net_v7_choice.json'))
def var(v, **kw): return dict(ALPHA=C[v]['ALPHA'], BG=C[v]['BG'], RATE_FAC='2', **kw)
E = 'events', 'events_rot'
JOBS = [('_v7_main', 19, 32, E, {}), ('_v7_L120', 3, 16, E, dict(SITE_L='120')), ('_v7_d61', 3, 16, E, dict(DELTA='61e-6')), ('_v7_d110', 3, 16, E, dict(DELTA='110e-6')),
        ('_v7_ev2', 3, 16, E, dict(EV_DIST='2.0')), ('_v7_noflow', 3, 16, E, dict(BC='noflow')), ('_v7_match', 3, 16, E, dict(MATCH_SRC_DP='1')),
        ('_v7_A', 3, 16, ('events_host', 'events_host_rot'), {}), ('_v7_B', 3, 16, ('pressure',), {}),
        ('_v7_sparse', 3, 16, E, var('sparse', BG_P21='0.4')), ('_v7_dense', 3, 16, E, var('dense', BG_P21='1.2')), ('_v7_long', 3, 16, E, var('long', BG_ALPHA='2.0')),
        ('_v7_short', 3, 16, E, var('short', BG_ALPHA='3.0')), ('_v7_semicorr', 3, 16, E, var('semicorr', BG_SEMICORR='1')),
        ('_v7_above', 3, 16, E, dict(BG_P21='1.2', ALPHA='1e5', BG='1e4', RATE_FAC='2'))]
log = open('run_v7_sens.log', 'a'); T0 = time.time()
def say(s): print(s, flush=True); log.write(s + '\n'); log.flush()
say(f'start {time.ctime()}  NP={NP}')
for tag, s0, n, modes, extra in JOBS:
    for mode in modes:
        env = {**os.environ, **BASE, **extra, 'TAG': tag, 'OPEN_MODE': mode}   # later keys override earlier ones
        p = subprocess.Popen([sys.executable, 'sitesec.py', str(s0), str(n)], env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        for line in p.stdout:
            if any(k in line for k in ('seed', 'QC WARNING', 'Traceback', 'Error')): say(f'{tag} {mode}: {line.strip()}  [{(time.time() - T0) / 3600:.2f} h]')
        p.wait()
say('ALL DONE')
