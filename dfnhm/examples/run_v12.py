"""PROTOCOL v12 (pre-registered 7 Dec 2026, Docs log). v11 network (BC tunnel, shift +3.0, H 10 m, point source; out/concept_campaign/v11_calibration.json),
local patch (delta fitted to the pulse-test gain, LAM 0) + response-weighted path openings (sitesec_v12.py). Resumable; never overwrites (every tag contains 'v12').

  python run_v12.py --check            portability check (~1-3 min), PASS/FAIL. Tolerance = the Windows platform tolerance accepted on 6 Dec (log rev 338):
                                       same detections, max relative difference in D < 1e-3.
  python run_v12.py --np 6             all stages (progress in run_v12.log, 'ALL DONE' at the end)

Stages
 1  DPATH grid 10/25/50/100/200 um on realisations 3-26; DPATH = closest median usable-pair mean dlog D to the field 0.427.
    If the choice is on a grid edge: extend by x2 (upper) or /2 (lower), up to 3 times, and choose again (pre-registered).
 2  held-out realisations 27-50: v12 (_v12_test), random-target control (_v12_ctrl), no-path control (_v12_nopath, DPATH 0)."""
import os, sys, json, glob, re, pickle, subprocess, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE)
NP = int(sys.argv[sys.argv.index('--np') + 1]) if '--np' in sys.argv else max(2, (os.cpu_count() or 4) - 2)
OUT = os.path.join('out', 'concept_campaign'); FIELD_D = 0.427
LOG = open('run_v12.log', 'a'); T0 = time.time()
def say(s): print(s, flush=True); LOG.write(s + '\n'); LOG.flush()
def stamp(): return f'[{(time.time() - T0) / 3600:.2f} h]'
def run(args, env, tag):
    e = {**os.environ, **env, 'PYTHONPATH': HERE + os.pathsep + os.environ.get('PYTHONPATH', ''), 'OMP_NUM_THREADS': '1', 'MKL_NUM_THREADS': '1', 'OPENBLAS_NUM_THREADS': '1'}
    p = subprocess.Popen([sys.executable] + args, env=e, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    for line in p.stdout:
        if any(k in line for k in ('seed', 'QC WARNING', 'Traceback', 'Error')): say(f'{tag}: {line.rstrip()}  {stamp()}')
    if p.wait() != 0: say(f'{tag}: FAILED (exit {p.returncode}) - stop and report'); sys.exit(1)
def netmean_D(tag):
    import analyse_v7 as V
    R = {int(re.findall(r'_(\d+)\.pkl', f)[0]): pickle.load(open(f, 'rb')) for f in glob.glob(os.path.join(OUT, f'site{tag}_parts', 'patch_[0-9]*.pkl'))}
    s = sorted(R); A = V.arr(R, s, 'HS1', 1); return float(np.nanmedian(np.nanmean(A[:, V.U], 1)))
def sim(tag, s0, n, dp, ctrl=0):
    assert 'v12' in tag; run(['sitesec_v12.py', str(s0), str(n)], {'NP': str(NP), 'DPATH_UM': f'{dp:g}', 'CTRL': str(ctrl), 'TAG': tag}, tag)
def check():
    code = ("import os, json, sys, pickle, numpy as np; C = json.load(open('v9_best_config.json')); os.environ.update({**C['network_env'], **C['stimulation_env'], 'TAG': '_chk'}); "
            "sys.argv = ['x']; import sitesec as Z; _, o, _ = Z.job(27, full=False); R = pickle.load(open(os.path.join('out', 'concept_campaign', 'check_v9_patch_27.pkl'), 'rb')); "
            "a, b = o['links0'], R['links0']; d = max(abs(a[k][1] - b[k][1]) / b[k][1] for k in b if b[k][0] and b[k][1] > 0 and a[k][0] and a[k][1] > 0); "
            "same = all(bool(a[k][0]) == bool(b[k][0]) for k in b); print('max rel diff D', d, 'same detection', same); print('PASS' if same and d < 1e-3 else 'FAIL: do not start the runs; report these lines')")
    subprocess.run([sys.executable, '-c', code], check=True, env={**os.environ, 'OMP_NUM_THREADS': '1', 'PYTHONPATH': HERE})
if __name__ == '__main__':
    if '--check' in sys.argv: check(); sys.exit()
    say(f'start {time.ctime()}  NP={NP}  python {sys.version.split()[0]}  calibration {json.load(open(os.path.join(OUT, "v11_calibration.json")))}')
    grid = [10, 25, 50, 100, 200]; res = {}; ext = []
    for _ in range(4):
        for dp in grid:
            if dp not in res: sim(f'_v12cal{dp:g}', 3, 24, dp); res[dp] = netmean_D(f'_v12cal{dp:g}'); say(f'DPATH {dp:g} um: median mean dlog D {res[dp]:.3f}  {stamp()}')
        ch = min(res, key=lambda d: abs(res[d] - FIELD_D))
        if ch == max(grid) and len(ext) < 3: grid.append(ch * 2); ext.append(ch * 2); say(f'choice {ch:g} on the upper grid edge -> extending to {ch * 2:g}')
        elif ch == min(grid) and len(ext) < 3: grid.append(ch / 2); ext.append(ch / 2); say(f'choice {ch:g} on the lower grid edge -> extending to {ch / 2:g}')
        else: break
    say(f'DPATH grid {res} -> DPATH = {ch:g} um (extensions {ext}, edge {ch in (max(grid), min(grid))})  {stamp()}')
    sim('_v12_test', 27, 24, ch); sim('_v12_ctrl', 27, 24, ch, ctrl=1); sim('_v12_nopath', 27, 24, 0)
    json.dump(dict(dpath_grid=res, dpath_um=ch, extensions=ext, edge=bool(ch in (max(grid), min(grid)))), open(os.path.join(OUT, 'v12_choices.json'), 'w'), indent=1)
    say(f'ALL DONE {stamp()}')
