"""Audit P3 (2026-12-02): effect of the first-decade off-by-one in decade_grid on the fitted link D, S, T (one network, pre and post)."""
import os, sys, time, numpy as np
os.environ.update(SITE_L='80', SITE_DX='0.5', SUB='1', R_INT='0.5', SS_M='1e-7', RATE_FAC='2', FIT_WINDOWS='1', TAPER_R='0', DELTA='80e-6', EV_DIST='1.0', F_CLOSE='0.35', OMP_NUM_THREADS='1', ALPHA='1e5', BG='1e3', LINE='1', SEG_RULES='1', BC='edge', MATCH_SRC_DP='0', OPEN_MODE='events', TAG='_grid')
sys.path.insert(0, '.'); sys.path.insert(0, '..'); import sitesec as Z, proto_domain as PD
from dfnhm.model import decade_grid as old
def fixed(t_min, t_max, per_decade=8):
    t, lo = [0.0], t_min
    while lo < t_max * (1 - 1e-12):
        hi = min(lo * 10, t_max); t += list(np.linspace(lo, hi, per_decade + 1)[(0 if len(t) == 1 else 1):]); lo = hi
    return np.unique(np.array(t))
def geom(t_min, t_max, per_decade=8):
    n = int(np.ceil(np.log10(t_max / t_min) * per_decade)); return np.r_[0.0, np.geomspace(t_min, t_max, n + 1)]
print('steps 1 s to 1e4 s:', len(old(1, 1e4, 12)) - 1, len(fixed(1, 1e4, 12)) - 1, len(geom(1, 1e4, 12)) - 1)
PD.FAC = Z.FAC; S = Z.setup(10); bz = S['bz']
for h in Z.ORDER: bz, _ = Z.stimulate(S, bz, h)
R = {}
F48 = lambda a, b, n=8: old(a, b, 48); G48 = lambda a, b, n=8: geom(a, b, 48)
for nm, g in (('current', old), ('fixed', fixed), ('geomspace', geom), ('linear48', F48), ('geom48', G48)):
    PD.decade_grid = g; t = time.time(); R[nm] = (Z.fieldlinks(Z.tests(S, S['bz'], False)), Z.fieldlinks(Z.tests(S, bz, True))); print(nm, '%.0fs' % (time.time() - t), flush=True)
import pickle; pickle.dump(R, open('out/concept_campaign/grid_check_seed10.pkl', 'wb'))
def dlog(nm):
    a, b = R[nm]; return {k: np.log10(b[k][1] / a[k][1]) for k in a if a[k][0] and b[k][0] and a[k][1] > 0 and b[k][1] > 0}
base = dlog('current')
for nm in R:
    d = dlog(nm); com = [k for k in d if k in base]
    print(f"{nm:10s} mean dlogD {np.mean(list(d.values())):+.3f} (n {len(d)}); vs current on common links: max |diff| {max(abs(d[k]-base[k]) for k in com):.3f}, rho {np.corrcoef([d[k] for k in com],[base[k] for k in com])[0,1]:.3f}")
