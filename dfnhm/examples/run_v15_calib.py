"""Phase 2a (v15_prereg.md section 3, tag v15-prereg-20261213): global calibration of the v15 model, then the pre-registered sensitivities
(section 6) calibrated with the same protocol. Protocol = run_v13_calib.py: calib objective (median over realisations 3-8 of
dlogT^2 + dlogS^2 + logdp^2 + 4 (1 - resp)^2), grid 2D scaling factor -0.5..4.0 (0.5) x H 5/10/20/40 m x line/point source, BC tunnel
(TUN_BUF 1.5); if the choice is on a scaling-factor grid edge, extend by 0.5 on that side (up to 4 times) and re-choose.
Model: calib_v15.py (sitesec_v15, R_INT 2 m). Never overwrites finished runs. Usage: python3 run_v15_calib.py [--np N] [--part main|sens|gate]
  gate : portability gate, one point (+3.5, 5 m, point, seed 3) vs out/v15_checks reference (computed in the development workspace).
Sensitivities (descriptive, no verdicts): S-a no truncation correction; S-b length exponents -0.3; S-c +0.3; S-d sealed fractures conducting."""
import os, sys, json, pickle, subprocess, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE)
NP = int(sys.argv[sys.argv.index('--np') + 1]) if '--np' in sys.argv else 2; PART = sys.argv[sys.argv.index('--part') + 1] if '--part' in sys.argv else 'main'
OUT = os.path.join('out', 'concept_campaign')
# truncation factors (l0 0.15 m): bg (0.15/1)^(a-2), dz (0.15/0.5)^(a-2); open in-section intensities from field_analysis/gen_v15/out/dz_fit.json
BG_OPEN, A1, A3, SB, S1S, S3S = 0.818, 1.723, 2.757, 0.32, 0.09, 0.02
def tot(fb, fd): return dict(V15_BG_P21=f'{BG_OPEN * fb / (1 - SB):.4f}', V15_DZ_PEAK_S1=f'{A1 * fd / (1 - S1S):.4f}', V15_DZ_PEAK_S3=f'{A3 * fd / (1 - S3S):.4f}')
SENS = {'S-a': tot(1.0, 1.0), 'S-b': dict(tot(1.0, (0.15 / 0.5) ** 0.2), BG_ALPHA='2.0', DZ_ALPHA='2.2'),
        'S-c': dict(tot((0.15) ** 0.6, (0.15 / 0.5) ** 0.8), BG_ALPHA='2.6', DZ_ALPHA='2.8'), 'S-d': dict(SEALED_IMP='0')}
def calibrate(name, extra):
    cdir = os.path.join(OUT, name); cal_f = os.path.join(OUT, f'{name}_calibration.json')
    if os.path.exists(cal_f): print(name, 'done:', json.load(open(cal_f)), flush=True); return
    ex = [f'{k}={v}' for k, v in extra.items()]
    run = lambda more: subprocess.run([sys.executable, 'calib_v15.py', cdir, '--np', str(NP), 'BC=tunnel', 'TUN_BUF=1.5'] + ex + more, check=True)
    run([]); grid = [-0.5, 0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0]; ext = []
    for _ in range(4):
        ch = json.load(open(f'{cdir}_choice.json'))
        if ch['M14_SHIFT'] >= max(grid): new = max(grid) + 0.5
        elif ch['M14_SHIFT'] <= min(grid): new = min(grid) - 0.5
        else: break
        grid.append(new); ext.append(new); print(name, 'edge -> extend to', new, flush=True); run(['--shifts', f'{new}'])
    ch = json.load(open(f'{cdir}_choice.json'))
    json.dump({**ch, 'grid_extensions': ext, 'edge': ch['M14_SHIFT'] in (min(grid), max(grid)), 'extra': extra}, open(cal_f, 'w')); print(name, 'calibration', ch, flush=True)
def main():
  if PART == 'gate':
      import calib_v15 as C, tempfile
      d = tempfile.mkdtemp(); C.run((d, dict(BC='tunnel', TUN_BUF='1.5'), 3.5, 5, 0, 3))
      a = pickle.load(open(os.path.join(d, '+3.5_5_0_3.pkl'), 'rb')); r = json.load(open(os.path.join(HERE, 'v15_gate_reference.json')))
      worst = max(abs(float(a[k]) - r[k]) for k in r); print('max diff', worst); print('PASS' if worst < 1e-6 else 'FAIL: do not start; send gate.log')
  elif PART == 'main': calibrate('calib_v15', {})
  elif PART == 'sens':
    for k, v in SENS.items(): calibrate(f'calib_v15_{k}', v)
if __name__ == '__main__':
    main()
