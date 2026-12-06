"""PROTOCOL v11 (approved 6 Dec 2026, Docs log rev 332-334). v9 with ONE change: BC tunnel (GTS tunnels drained, TUN_BUF 1.5 m; no-flow section edge).
Fully automatic, resumable, never overwrites (every tag contains 'v11'; finished realisations are skipped).

  python run_v11.py --check            portability check (~1-3 min): rebuilds v9 realisation 27 (pre-stimulation) and compares it with the archived run -> PASS/FAIL
  python run_v11.py --np 10            all stages (progress in run_v11.log, 'ALL DONE' at the end)

Stages
 1  pre-stimulation calibration (calib_v9.py, same objective, realisations 3-8): M14_SHIFT -0.5..4.0 (0.5), H 5/10/20/40 m, line/point source, with BC tunnel.
    If the choice is on a grid edge, the grid is extended by 0.5 on that side (up to 4 times) and the choice re-made (pre-registered rule).
 2  v11 (v9 opening rule: delta per stimulation fitted to the pulse-test gains, patch tail lambda): lambda grid 0..6 m on realisations 3-26,
    lambda = closest median usable-pair mean dlog D to the field 0.427; held-out realisations 27-50 + C1 control (misplaced patches).
 3  v11-U (one uniform delta fitted, v9-U(a) rule): lambda grid 3/5/7/9 m on realisations 3-14 (as v9-U), same selection;
    held-out 27-50 with MODE a, and MODE b (delta = 81 um, sensitivity only).
Decision rule and analysis: analyse_v11.py (run in the claude.ai session on the returned results)."""
import os, sys, json, glob, re, pickle, subprocess, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE)
NP = int(sys.argv[sys.argv.index('--np') + 1]) if '--np' in sys.argv else max(2, (os.cpu_count() or 4) - 2)
OUT = os.path.join('out', 'concept_campaign'); os.makedirs(OUT, exist_ok=True); FIELD_D = 0.427
CFG = json.load(open('v9_best_config.json'))
BASE = {**CFG['network_env'], 'DSCALE': '1', 'HS1Z': '', 'BC': 'tunnel', 'TUN_BUF': '1.5', 'SAVE_CURVES': '1',
        'OMP_NUM_THREADS': '1', 'MKL_NUM_THREADS': '1', 'OPENBLAS_NUM_THREADS': '1', 'NP': str(NP)}
LOG = open('run_v11.log', 'a'); T0 = time.time()
def say(s): print(s, flush=True); LOG.write(s + '\n'); LOG.flush()
def stamp(): return f'[{(time.time() - T0) / 3600:.2f} h]'
def run(args, env, tag):
    e = {**os.environ, **env, 'PYTHONPATH': HERE + os.pathsep + os.environ.get('PYTHONPATH', '')}
    p = subprocess.Popen([sys.executable] + args, env=e, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    for line in p.stdout:
        if any(k in line for k in ('seed', 'QC WARNING', 'Traceback', 'Error', 'choice')): say(f'{tag}: {line.rstrip()}  {stamp()}')
    if p.wait() != 0: say(f'{tag}: FAILED (exit {p.returncode}) - stop and report'); sys.exit(1)
def netmean_D(tag, mode):
    import analyse_v7 as V
    R = {int(re.findall(r'_(\d+)\.pkl', f)[0]): pickle.load(open(f, 'rb')) for f in glob.glob(os.path.join(OUT, f'site{tag}_parts', f'{mode}_[0-9]*.pkl'))}
    s = sorted(R); A = V.arr(R, s, 'HS1', 1); return float(np.nanmedian(np.nanmean(A[:, V.U], 1)))
def sim(tag, s0, n, mode, env):
    assert 'v11' in tag; run(['sitesec.py', str(s0), str(n)], {**BASE, **env, 'TAG': tag, 'OPEN_MODE': mode}, f'{tag} {mode}')
def simU(tag, s0, n, lam, m):
    assert 'v11U' in tag; run(['sitesec_v11U.py', str(s0), str(n)], {'NP': str(NP), 'LAMU': str(lam), 'MODE': m, 'TAG': tag}, f'{tag}')

def check():
    """v9 settings (BC edge) for realisation 27, pre-stimulation tests only, against the archived links of out/concept_campaign/site_v9_test_parts/patch_27.pkl."""
    code = ("import os, json, sys, pickle, numpy as np; C = json.load(open('v9_best_config.json')); os.environ.update({**C['network_env'], **C['stimulation_env'], 'TAG': '_chk'}); "
            "sys.argv = ['x']; import sitesec as Z; _, o, _ = Z.job(27, full=False); R = pickle.load(open(os.path.join('out', 'concept_campaign', 'check_v9_patch_27.pkl'), 'rb')); "
            "a, b = o['links0'], R['links0']; d = max(abs(a[k][1] - b[k][1]) / b[k][1] for k in b if b[k][0] and b[k][1] > 0 and a[k][0] and a[k][1] > 0); "
            "same = all(bool(a[k][0]) == bool(b[k][0]) for k in b); print('max rel diff D', d, 'same detection', same); print('PASS' if same and d < 1e-4 else 'FAIL: do not start the runs; report these lines')")
    subprocess.run([sys.executable, '-c', code], check=True, env={**os.environ, 'OMP_NUM_THREADS': '1', 'PYTHONPATH': HERE})

if __name__ == '__main__':
    if '--check' in sys.argv: check(); sys.exit()
    say(f'start {time.ctime()}  NP={NP}  python {sys.version.split()[0]}')
    # ---- stage 1
    cdir = os.path.join(OUT, 'calib_v11'); cal_f = os.path.join(OUT, 'v11_calibration.json')
    if not os.path.exists(cal_f):
        say(f'stage 1: calibration with BC tunnel  {stamp()}'); ext = []
        run(['calib_v9.py', cdir, '--np', str(NP), 'BC=tunnel', 'TUN_BUF=1.5'], {}, 'calib')
        grid = [-0.5, 0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0]
        for _ in range(4):
            ch = json.load(open(f'{cdir}_choice.json'))
            if ch['M14_SHIFT'] >= max(grid): new = max(grid) + 0.5
            elif ch['M14_SHIFT'] <= min(grid): new = min(grid) - 0.5
            else: break
            grid.append(new); ext.append(new); say(f'calibration choice {ch} on the grid edge -> extending to shift {new:+.1f}  {stamp()}')
            run(['calib_v9.py', cdir, '--np', str(NP), '--shifts', f'{new}', 'BC=tunnel', 'TUN_BUF=1.5'], {}, 'calib')
        ch = json.load(open(f'{cdir}_choice.json')); ch.update(grid_extensions=ext, edge=bool(ch['M14_SHIFT'] in (max(grid), min(grid))))
        json.dump(ch, open(cal_f, 'w'))
    CAL = json.load(open(cal_f)); say(f'stage 1 choice: {CAL}')
    env = {'M14_SHIFT': str(CAL['M14_SHIFT']), 'RATE_FAC': str(20 / CAL['H']), 'LINE': str(CAL['LINE'])}
    # ---- stage 2: v11 (v9 rule)
    res = {}
    for lam in (0, 1, 2, 3, 4, 5, 6):
        tag = f'_v11_cal_lam{lam}'; sim(tag, 3, 24, 'patch', {**env, 'LAM': str(lam)}); res[lam] = netmean_D(tag, 'patch')
    lam = min(res, key=lambda l: abs(res[l] - FIELD_D)); say(f'v11 lambda grid {res} -> lambda = {lam} m  {stamp()}')
    sim('_v11_test', 27, 24, 'patch', {**env, 'LAM': str(lam)}); sim('_v11_testC1', 27, 24, 'patch_mis', {**env, 'LAM': str(lam)})
    # ---- stage 3: v11-U
    resU = {}
    for L in (3, 5, 7, 9):
        tag = f'_v11Ucal{L}'; simU(tag, 3, 12, L, 'a'); resU[L] = netmean_D(tag, 'patch')
    lamU = min(resU, key=lambda l: abs(resU[l] - FIELD_D)); say(f'v11-U lambda grid {resU} -> lambda = {lamU} m  {stamp()}')
    simU('_v11Ua', 27, 24, lamU, 'a'); simU('_v11Ub', 27, 24, lamU, 'b')
    json.dump(dict(calibration=CAL, v11_lam_grid=res, v11_lam=lam, v11U_lam_grid=resU, v11U_lam=lamU), open(os.path.join(OUT, 'v11_choices.json'), 'w'), indent=1)
    say(f'ALL DONE {stamp()}')
