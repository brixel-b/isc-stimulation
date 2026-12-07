"""Re-run of one INV1 stage-1 inversion (realisation 35, start s0) with every objective evaluation recorded (descriptive; same settings as the laptop run)."""
import os, sys, json, time, numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import run_inv1_field as RF, inv1_core as I
from scipy.optimize import least_squares
OUTF = sys.argv[1]; sd = 35
O1 = RF.field_obs(False); R1 = RF.rows_of(O1, RF.KEEP); n = len(I.NAMES1); resid = RF.std_resid(O1, R1, np.zeros(n), I.PRIOR_SD)
H = []; t0 = time.time()
with Pool(2) as pool:
    jobs = lambda x: (sd, 'pre', x, None)
    def fun(x):
        r = resid(pool.map(RF._job, [jobs(x)])[0], x); nd = len(R1)
        H.append(dict(kind='f', t=time.time() - t0, cost=float(np.sum(r ** 2)), data=float(np.sum(r[:nd] ** 2)), prior=float(np.sum(r[nd:] ** 2)), x=list(map(float, x))))
        json.dump(H, open(OUTF, 'w')); return r
    def jac(x):
        X = [np.array(x, float)] + [np.array(x, float) + RF.H_FD * np.eye(n)[i] for i in range(n)]
        R = [resid(f, xx) for f, xx in zip(pool.map(RF._job, [jobs(xx) for xx in X], chunksize=1), X)]
        H.append(dict(kind='J', t=time.time() - t0)); json.dump(H, open(OUTF, 'w'))
        return np.column_stack([(R[i + 1] - R[0]) / RF.H_FD for i in range(n)])
    s = least_squares(fun, np.zeros(n), jac=jac, bounds=(-RF.BOUND, RF.BOUND), method='trf', x_scale=1.0, max_nfev=RF.MAX_NFEV, ftol=1e-4, xtol=1e-3, gtol=1e-6)
    H.append(dict(kind='end', t=time.time() - t0, cost=float(2 * s.cost), status=int(s.status), nfev=int(s.nfev))); json.dump(H, open(OUTF, 'w'))
print('done', 2 * s.cost, s.status, s.nfev)
