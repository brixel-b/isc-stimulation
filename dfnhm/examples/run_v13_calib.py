"""v13 stage 1: pre-stimulation recalibration on the mesh-independent field (pre-registered 12 Dec 2026, before any v13 calibration output;
Bernard approved 14:05).

Identical to v11 stage 1 (run_v11.py, protocol approved 6 Dec): calib_v9 objective (median over realisations 3-8 of
dlogT^2 + dlogS^2 + logdp^2 + 4 (1 - resp)^2), grid M14_SHIFT -0.5..4.0 (0.5) x H 5/10/20/40 m x line/point source, BC tunnel (TUN_BUF 1.5);
if the choice is on a shift-grid edge, extend by 0.5 on that side (up to 4 times) and re-choose.
Only change: the v13 model and numerics (calib_v13.py): sitesec_v13 with M14_EPS_LAMBDA 0.5, SITE_DX 0.25, TIME_SCHEME trbdf2,
FEAT_GRID fixed (proto_domain_v13). NUM1b/c/d establish these settings.
Checks before tagging (12 Dec): calib_v13 with the legacy settings reproduces today's frozen calib_v9 exactly for (+3.0, 10, point, 3);
both differ from the archived v11 pickle (6 Dec, other machine) by <= 0.002 in dlogS and 3e-4 in dlogT (environment drift, noted).
Output: out/concept_campaign/calib_v13/, calib_v13_choice.json, calib_v13_summary.csv; out/concept_campaign/v13_calibration.json."""
import os, sys, json, subprocess
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE)
NP = int(sys.argv[sys.argv.index('--np') + 1]) if '--np' in sys.argv else 2
OUT = os.path.join('out', 'concept_campaign'); cdir = os.path.join(OUT, 'calib_v13'); cal_f = os.path.join(OUT, 'v13_calibration.json')
assert not os.path.exists(cal_f), cal_f
run = lambda extra: subprocess.run([sys.executable, 'calib_v13.py', cdir, '--np', str(NP), 'BC=tunnel', 'TUN_BUF=1.5'] + extra, check=True)
run([]); grid = [-0.5, 0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0]; ext = []
for _ in range(4):
    ch = json.load(open(f'{cdir}_choice.json'))
    if ch['M14_SHIFT'] >= max(grid): new = max(grid) + 0.5
    elif ch['M14_SHIFT'] <= min(grid): new = min(grid) - 0.5
    else: break
    grid.append(new); ext.append(new); print('edge -> extend to', new, flush=True); run(['--shifts', f'{new}'])
ch = json.load(open(f'{cdir}_choice.json')); json.dump({**ch, 'grid_extensions': ext, 'edge': ch['M14_SHIFT'] in (min(grid), max(grid))}, open(cal_f, 'w'))
print('v13 calibration', ch, flush=True)
