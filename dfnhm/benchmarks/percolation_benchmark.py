"""Percolation-threshold benchmark: our geometry/connectivity code vs the stick-percolation reference
(Li & Zhang 2009: N l^2 / L^2 = 5.637 for isotropic equal sticks, one-direction spanning), then the
model ingredients added one at a time. p is reported two ways:
  p_BD  = Bour & Davy parameter on clipped traces (what the DFN analyses use), and
  n_l2  = N <min(l,L)^2>/L^2 with stick centres in the domain (the stick-literature convention)."""
import sys, os, json, time, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from multiprocessing import Pool
from dfnhm.geometry import DFNSpec, generate, build_network, percolation_parameter
from dfnhm.percolation import spanning, fit_threshold
L = 80.0
BG_SETS = [(60, 3.6, 0.45), (140, 3.6, 0.35), (0, 0.0, 0.20)]      # concept-model background sets (+-15 deg)
CASES = {
    'A sticks l=4 m, one direction':          dict(lmin=4, lmax=4, alpha=2.0, sets=None, both=False),
    'A2 sticks l=2 m, one direction (L/l=40)': dict(lmin=2, lmax=2, alpha=2.0, sets=None, both=False),
    'B sticks l=4 m, either direction':       dict(lmin=4, lmax=4, alpha=2.0, sets=None, both=True),
    'C power law a=2.3, 1-40 m, either':      dict(lmin=1, lmax=40, alpha=2.3, sets=None, both=True),
    'C1 power law a=2.3, 1-40 m, one dir':    dict(lmin=1, lmax=40, alpha=2.3, sets=None, both=False),
    'D power law + background sets, either':  dict(lmin=1, lmax=40, alpha=2.3, sets=BG_SETS, both=True),
}
PGRID = np.linspace(2.5, 8.5, 25); NREAL = 200

def one(a):
    case, p, sd = a; c = CASES[case]
    fr = generate(DFNSpec(L=L, lmin=c['lmin'], lmax=c['lmax'], alpha=c['alpha'], p_target=p,
                          orientation_sets=c['sets'], aperture_mode='constant', seed=sd))
    net = build_network(fr); m = np.ones(len(net.seg_i), bool)
    s = spanning(net, m, ('left', 'right'))
    if c['both']: s = s or spanning(net, m, ('bottom', 'top'))
    return case, p, s, percolation_parameter(fr.length, L)

if __name__ == '__main__':
    T0 = time.time()
    jobs = [(k, p, 10000 * i + 100 * j + r) for i, k in enumerate(CASES) for j, p in enumerate(PGRID) for r in range(NREAL)]
    with Pool(2) as pool: out = pool.map(one, jobs, chunksize=20)
    res = {}
    for k in CASES:
        rows = [o for o in out if o[0] == k]
        P = np.array([np.mean([o[2] for o in rows if o[1] == p]) for p in PGRID])
        pbd = np.array([np.mean([o[3] for o in rows if o[1] == p]) for p in PGRID])
        pc_n, _ = fit_threshold(PGRID, P); pc_bd, _ = fit_threshold(pbd, P)
        res[k] = dict(pc_nl2=float(pc_n), pc_BD_clipped=float(pc_bd), P=P.tolist(), p_target=PGRID.tolist(), p_BD=pbd.tolist())
        print(f"{k:42s} p_c: N<l2>/L2 = {pc_n:.2f} | Bour-Davy on clipped traces = {pc_bd:.2f}")
    json.dump(res, open(os.path.join(os.path.dirname(__file__), 'percolation_benchmark.json'), 'w'), indent=1)
    print(f'{(time.time()-T0)/60:.1f} min')
