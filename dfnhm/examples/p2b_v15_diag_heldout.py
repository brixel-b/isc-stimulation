"""DESCRIPTIVE diagnostic (14 Dec 2026, after the Phase 2b M-B results): which held-out data drive the median held-out whitened RMS
(A2 criterion c) for v15 (M-A)? Re-runs the forward model at each admissible network's best fit (lowest cost, as in the summary) and
writes the whitened residual of every held-out row. Does not change any result or rule. Output: out/p2_mb_diag/heldout_rows.json"""
import os, sys, json, glob, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import p2_v15 as p2_mb  # sets the v15 environment exactly as the Phase 2b run
R, I = p2_mb.R, p2_mb.I
I.SIG_FLOOR_MODEL = p2_mb.FLOOR  # as set in p2_mb.main(); as in p2b_mb_diag_heldout.py
OUT = os.path.join(HERE, 'out', 'p2_v15_diag'); os.makedirs(OUT, exist_ok=True); FN = os.path.join(OUT, 'heldout_rows.json'); assert not os.path.exists(FN)
if __name__ == '__main__':
    from multiprocessing import Pool
    O1 = R.field_obs(False); R1 = R.rows_of(O1, R.KEEP); H1 = R.rows_of(O1, lambda p: not R.KEEP(p))
    adm = json.load(open(os.path.join(p2_mb.OUT, 'select.json')))['admissible']; res = {}
    with Pool(2) as pool:
        for sd in adm:
            b = min([json.load(open(f)) for f in glob.glob(os.path.join(p2_mb.OUT, f'fit_r{sd}_*.json'))], key=lambda r: r['cost'])
            f = pool.map(R._job, [(sd, 'pre', np.array(b['x']))])[0]
            rh = I.residuals(f, O1, H1); rf = I.residuals(f, O1, R1)
            chk = float(np.sqrt(np.mean(rh ** 2)))
            res[str(sd)] = dict(start=b['start'], heldout_rms_check=chk, heldout_rms_stored=b['heldout']['rms_whitened'],
                                heldout=[dict(pair=f'{p[0]}>{p[1]}', feat=k, r=float(v)) for (p, k, _), v in zip(H1, rh)],
                                fitted=[dict(pair=f'{p[0]}>{p[1]}', feat=k, r=float(v)) for (p, k, _), v in zip(R1, rf)])
            print(sd, b['start'], 'heldout rms', round(chk, 3), 'stored', round(b['heldout']['rms_whitened'], 3), flush=True)
    json.dump(res, open(FN, 'w'), indent=1); print('saved', FN)
