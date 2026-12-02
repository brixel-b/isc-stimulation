"""Flow-based effective permeability vs Oda's (1985) geometric tensor, 2D.
For a block L x L with unit head drop across it, Oda predicts Q_x = (1/A) sum_i T_i l_i cos^2(theta_i) (all fractures, connectivity ignored).
Flow-based Q_x from a steady solve (constant head on left/right, no-flow top/bottom), same for y.
Exact check: regular grid of spanning fractures (flow = Oda = 0.25 to round-off).
Series: power-law networks (a = 2.3, 1-40 m, uniform orientation, constant T = 1), L = 80 m, p/p_c from 0.8 to 12, 20 networks each, both directions."""
import sys, os, json, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from multiprocessing import Pool
from scipy.sparse.linalg import spsolve
from dfnhm.geometry import DFNSpec, generate, build_network
from dfnhm.flow import laplacian
H = os.path.dirname(os.path.abspath(__file__)); PC = 6.78

def keff(net, T_seg, a, b):
    """flow per unit head drop between boundary sides a and b (0 if not spanning)."""
    A = laplacian(net, T_seg).tocsr(); n = A.shape[0]; ia, ib = net.side[a], net.side[b]
    fixed = np.zeros(n, bool); fixed[ia] = fixed[ib] = True; h = np.zeros(n); h[ia] = 1.0
    deg = np.asarray(abs(A).sum(1)).ravel(); live = (deg > 0)
    free = live & ~fixed
    # drop clusters with no fixed node (singular): keep nodes reachable from a fixed node
    from scipy.sparse.csgraph import connected_components
    nc, lab = connected_components(A, directed=False); good = np.isin(lab, np.unique(lab[fixed & live])); free &= good
    if free.sum() == 0: return 0.0
    h[free] = spsolve(A[free][:, free].tocsc(), -A[free][:, fixed] @ h[fixed])
    return float((A @ h)[ia].sum())

def oda(net, T_seg):
    t = net.tangent[net.seg_fid] if net.tangent.shape[0] == len(net.fr.length) else net.tangent
    A = net.L ** 2; w = T_seg * net.seg_len
    return float((w * t[:, 0] ** 2).sum() / A), float((w * t[:, 1] ** 2).sum() / A)

def one(a):
    r, sd = a
    fr = generate(DFNSpec(L=80.0, lmin=1, lmax=40, alpha=2.3, p_target=r * PC, aperture_mode='constant', seed=sd)); net = build_network(fr)
    T = np.ones(len(net.seg_len)); qx, qy = keff(net, T, 'left', 'right'), keff(net, T, 'bottom', 'top'); ox, oy = oda(net, T)
    return r, sd, qx / ox, qy / oy

if __name__ == '__main__':
    RS = [0.8, 1.0, 1.25, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0, 12.0]
    with Pool(2) as pool: out = pool.map(one, [(r, 1000 + 37 * i + j) for i, r in enumerate(RS) for j in range(20)])
    res = {'power_law': {}}
    for r in RS:
        v = np.array([[o[2], o[3]] for o in out if o[0] == r]).ravel()
        res['power_law'][str(r)] = dict(median=float(np.median(v)), p10=float(np.percentile(v, 10)), p90=float(np.percentile(v, 90)))
        print(f'p/p_c {r:4.2f}: K_flow / K_Oda = {np.median(v):.2f} [{np.percentile(v, 10):.2f}, {np.percentile(v, 90):.2f}]', flush=True)
    json.dump(res, open(f'{H}/oda_check.json', 'w'), indent=1)
