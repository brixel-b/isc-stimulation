"""Amendment A2 (tag v15-A2-prereg-20261213): Phase 2a for M-B (corrected v13) = calib_v15 with GEN=v13, SEALED_IMP=0, IV_COND=shifted,
IV_NEAREST=1 (R_INT 2 m). Protocol as Phase 2a: objective unchanged, seeds 3-8, BC tunnel, TUN_BUF 1.5, line and point source,
scaling-factor grid -0.5..4.0 (0.5) with the pre-registered edge extension (up to 4 x 0.5), H grid 5/10/20/40/60/80/120 m (A1 grid).
Usage: python3 run_mb_calib.py [--np N] [--part gate|main]. Never overwrites finished runs."""
import os, sys, json, pickle, subprocess, tempfile
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE)
NP = int(sys.argv[sys.argv.index('--np') + 1]) if '--np' in sys.argv else 2; PART = sys.argv[sys.argv.index('--part') + 1] if '--part' in sys.argv else 'main'
MB = dict(GEN='v13', SEALED_IMP='0', IV_COND='shifted', IV_NEAREST='1'); D = os.path.join('out', 'concept_campaign', 'calib_mb')
HS = (5, 10, 20, 40, 60, 80, 120); LINES = (0, 1)
def main():
    if PART == 'gate':
        import calib_v15 as C
        d = tempfile.mkdtemp(); C.run((d, dict(BC='tunnel', TUN_BUF='1.5', **MB), 3.5, 5, 0, 3))
        a = pickle.load(open(os.path.join(d, '+3.5_5_0_3.pkl'), 'rb')); r = json.load(open('mb_gate_reference.json'))
        w = max(abs(float(a[k]) - r[k]) for k in r); print('max diff', w); print('PASS' if w < 1e-6 else 'FAIL'); return
    ex = ['BC=tunnel', 'TUN_BUF=1.5'] + [f'{k}={v}' for k, v in MB.items()]
    def grid(shifts):
        for H in HS:
            for L in LINES:
                subprocess.run([sys.executable, 'calib_v15.py', D, '--np', str(NP), '--fix', str(H), str(L), '--shifts', ','.join(f'{s:g}' for s in shifts)] + ex, check=True)
    sh = [-0.5, 0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0]; grid(sh); ext = []
    import calib_v15 as C
    for _ in range(4):
        ch, g = C.summarise(D)
        if ch['M14_SHIFT'] >= max(sh): new = max(sh) + 0.5
        elif ch['M14_SHIFT'] <= min(sh): new = min(sh) - 0.5
        else: break
        sh.append(new); ext.append(new); print('edge -> extend to', new, flush=True); grid([new])
    ch, g = C.summarise(D); Hedge = ch['H'] in (min(HS), max(HS))
    json.dump({**ch, 'grid_extensions': ext, 'H_edge': bool(Hedge), 'model': 'M-B corrected v13', 'env': MB}, open(D + '_calibration.json', 'w'))
    print('M-B calibration', ch, 'H_edge', Hedge); print(g.head(8).round(2).to_string(index=False))
if __name__ == '__main__':
    main()
