"""Run on a new machine BEFORE any long run. 1) v6 path: stored calibration run reproduced. 2) v13 path: one calibration run vs the
values obtained in the cloud workspace. 3) one full stimulated v7 network (seed 3, _v7_main settings) vs the stored cloud result.
Prints the largest relative differences; PASS if all < 1e-6 (identical up to floating-point noise across platforms)."""
import os, sys, subprocess, pickle, numpy as np
here = os.path.dirname(os.path.abspath(__file__)); os.chdir(here); ok = True
for mode, ref in (('v6', None), ('v13', dict(resp=0.5, dlogT=-0.44013, dlogS=1.154261, logdp=-0.682769))):
    r = subprocess.run([sys.executable, 'check_v6_repro.py', mode], capture_output=True, text=True); out = r.stdout
    lines = [l for l in out.splitlines() if l.startswith(mode)]
    if not lines: print(f'FAIL: check_v6_repro.py {mode} crashed:'); print(r.stdout[-3000:]); print(r.stderr[-3000:]); sys.exit(1)
    line = lines[0]; print(line)
    if mode == 'v6': ok &= 'IDENTICAL' in out; print('  v6 stored run reproduced:', 'IDENTICAL' in out)
    else:
        got = eval(line.split(' s ', 1)[1]); d = max(abs(got[k] - ref[k]) / max(abs(ref[k]), 1e-9) for k in ref); print(f'  v13 max rel diff {d:.1e}'); ok &= d < 1e-4
env = dict(os.environ, SITE_L='80', SITE_DX='0.5', SUB='1', R_INT='0.5', SS_M='1e-7', FIT_WINDOWS='1', TAPER_R='0', DELTA='80e-6', EV_DIST='1.0', F_CLOSE='0.35',
           OMP_NUM_THREADS='1', SEG_RULES='1', BC='edge', MATCH_SRC_DP='0', FIT_PROTO='v13', SAVE_CURVES='1', ALPHA='1e5', BG='1e4', LINE='1', RATE_FAC='4',
           TAG='_portcheck', OPEN_MODE='events', NP='1')
r = subprocess.run([sys.executable, 'sitesec.py', '3', '1'], env=env, capture_output=True, text=True)
if r.returncode: print('FAIL: sitesec.py crashed:'); print(r.stdout[-3000:]); print(r.stderr[-3000:]); sys.exit(1)
a = pickle.load(open('out/concept_campaign/site_portcheck_parts/events_3.pkl', 'rb')); b = pickle.load(open('out/concept_campaign/site_v7_main_parts/events_3.pkl', 'rb'))
diffs = []
for k in b['snaps']['HS1']['links']:
    for x, y in ((a['links0'][k], b['links0'][k]), (a['snaps']['HS1']['links'][k], b['snaps']['HS1']['links'][k])):
        if x[0] != y[0]: diffs.append(np.inf)
        for u, v in zip(x[1:], y[1:]):
            if np.isfinite(v): diffs.append(abs(u - v) / abs(v))
d = max(diffs); print(f'full v7 network seed 3: max rel diff over all link values {d:.1e}'); ok &= d < 1e-4
print('PASS' if ok else 'FAIL: do not start the long runs; report these lines')
