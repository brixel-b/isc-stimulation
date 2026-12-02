import sys, glob, pickle, numpy as np, analyse_v4 as A
from scipy.stats import wilcoxon
for tag in sys.argv[1:]:
    E, R = A.load(tag, 'events'), A.load(tag, 'events_rot'); s = sorted(set(E) & set(R))
    if len(s) < 4: print(tag, 'not ready', len(s)); continue
    a, b = A.arr(E, s, 'HS1', 1), A.arr(R, s, 'HS1', 1); x, y = np.nanmean(a, 1), np.nanmean(b, 1); ok = np.isfinite(x) & np.isfinite(y)
    qc = max(max(v['mb'], v['res']) for X in (E, R) for k in s for kq, st in X[k]['qc'].items() if kq != 'cond' for v in st.values())
    cond = max(max(X[k]['qc']['cond'].values()) for X in (E, R) for k in s)
    r, _ = A.analyse(tag, nboot=1000)
    print(f"{tag}: n={len(s)} dlogD {np.nanmean(a):+.2f}/{np.nanmean(b):+.2f} dlogS {np.nanmean(A.arr(E, s, 'HS1', 2)):+.2f} dlogT {np.nanmean(A.arr(E, s, 'HS1', 3)):+.2f} real>rot {int((x[ok] > y[ok]).sum())}/{ok.sum()} p {wilcoxon(x[ok], y[ok])[1]:.3f} rho {r['real_rhoD']:+.2f}/{r['rot_rhoD']:+.2f} swap p {r['swap_p']:.2f} slope {r['real_slope']:+.2f} resp_pre {r['real_resp_pre']:.2f} QC {qc:.1e} cond {cond:.0e}")
