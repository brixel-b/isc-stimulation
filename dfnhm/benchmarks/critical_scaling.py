"""Connectivity as a phase transition: order parameter and effective permeability vs distance to threshold.
Every open fracture gets the same transmissivity (pure geometry). K_eff from steady left-right flow.
Cases: equal sticks at two domain sizes (exponents known: beta = 5/36, t ~ 1.30 in 2D, nu = 4/3) and the
power-law network used in the DFN (a = 2.3, 1-40 m)."""
import sys, os, json, time, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from multiprocessing import Pool
from scipy.sparse.linalg import spsolve
from dfnhm.geometry import DFNSpec, generate, build_network
from dfnhm.flow import laplacian, components
from dfnhm.percolation import fit_threshold
CASES = {'sticks L=80':  dict(L=80.0, lmin=4, lmax=4, alpha=2.0),
         'sticks L=160': dict(L=160.0, lmin=4, lmax=4, alpha=2.0),
         'power law a=2.3 L=80': dict(L=80.0, lmin=1, lmax=40, alpha=2.3)}
PGRID = np.round(np.r_[np.linspace(3.5, 8.0, 10), np.linspace(9, 18, 7)], 2); NREAL = 80

def one(a):
    case, p, sd = a; c = CASES[case]; L = c['L']
    fr = generate(DFNSpec(L=L, lmin=c['lmin'], lmax=c['lmax'], alpha=c['alpha'], p_target=p, aperture_mode='constant', seed=sd))
    net = build_network(fr); lab = components(net)
    left, right = net.side['left'], net.side['right']
    span = np.intersect1d(lab[left], lab[right])
    tot = net.seg_len.sum()
    if span.size == 0: return case, p, False, 0.0, 0.0
    on = np.isin(lab[net.seg_i], span); P = net.seg_len[on].sum() / tot
    nodes = np.unique(np.r_[net.seg_i[on], net.seg_j[on]]); idx = -np.ones(len(net.nodes), int); idx[nodes] = np.arange(nodes.size)
    A = laplacian(net, np.where(on, 1.0, 0.0)).tocsr()[nodes][:, nodes]
    h = np.full(nodes.size, np.nan); lset = np.isin(nodes, left); rset = np.isin(nodes, right); h[lset] = 1.0; h[rset] = 0.0
    free = ~(lset | rset); rhs = -A[free][:, ~free] @ h[~free]
    h[free] = spsolve(A[free][:, free].tocsc(), rhs)
    Q = (A @ h)[lset].sum()
    return case, p, True, P, float(Q)          # Q per unit head drop across an L x L block = effective conductance

def fit_exp(x, y, pc, lo=1.15, hi=2.5):
    m = (x > lo * pc) & (x < hi * pc) & (y > 0)
    return float(np.polyfit(np.log(x[m] - pc), np.log(y[m]), 1)[0]) if m.sum() >= 3 else np.nan

if __name__ == '__main__':
    T0 = time.time()
    jobs = [(k, p, 50000 * i + 100 * j + r) for i, k in enumerate(CASES) for j, p in enumerate(PGRID) for r in range(NREAL)]
    with Pool(2) as pool: out = pool.map(one, jobs, chunksize=10)
    res = {}
    for k in CASES:
        rows = [o for o in out if o[0] == k]
        S = np.array([np.mean([o[2] for o in rows if o[1] == p]) for p in PGRID])
        P = np.array([np.mean([o[3] for o in rows if o[1] == p]) for p in PGRID])
        K = np.array([np.mean([o[4] for o in rows if o[1] == p]) for p in PGRID])
        pc, w = fit_threshold(PGRID, S)
        res[k] = dict(p=PGRID.tolist(), span=S.tolist(), P=P.tolist(), K=K.tolist(), pc=float(pc), width=float(w),
                      beta=fit_exp(PGRID, P, pc), t=fit_exp(PGRID, K, pc))
        print(f"{k:24s} p_c {pc:.2f}  width {w:.2f} | beta {res[k]['beta']:.2f} (2D theory 0.14) | t {res[k]['t']:.2f} (2D theory 1.30)")
    json.dump(res, open(os.path.join(os.path.dirname(__file__), 'critical_scaling.json'), 'w'), indent=1)
    print(f'{(time.time()-T0)/60:.1f} min')
