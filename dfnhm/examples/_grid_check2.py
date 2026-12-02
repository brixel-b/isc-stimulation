"""Audit P3: effect of the first-decade off-by-one in decade_grid on the fitted link D, S, T (one network, pre and post)."""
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
for nm, g in (('current', old), ('geomspace', geom), ('linear48', F48), ('geom48', G48)):
    PD.decade_grid = g; t = time.time(); R[nm] = (Z.fieldlinks(Z.tests(S, S['bz'], False)), Z.fieldlinks(Z.tests(S, bz, True))); print(nm, '%.0fs' % (time.time() - t), flush=True)
for ref in ('linear48', 'geom48'):
  for nm in ('current', 'geomspace', 'geom48' if ref == 'linear48' else 'linear48'):
    for st, i in (('pre', 0), ('post', 1)):
        a, b = R[ref][i], R[nm][i]; d = {q: [] for q in ('D', 'S', 'T')}; flip = 0
        for k in a:
            if a[k][0] != b[k][0]: flip += 1
            if a[k][0] and b[k][0]:
                for j, q in ((1, 'D'), (2, 'S'), (3, 'T')):
                    if a[k][j] > 0 and b[k][j] > 0: d[q].append(abs(np.log10(b[k][j] / a[k][j])))
        print(f'{nm} vs {ref}, {st}: max |dlog| D {max(d["D"]):.3f} S {max(d["S"]):.3f} T {max(d["T"]):.3f}; median D {np.median(d["D"]):.4f}; response flips {flip}/36')
