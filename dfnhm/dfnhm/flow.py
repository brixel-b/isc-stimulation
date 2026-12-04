"""
Flow on the fracture graph: steady and backward-Euler transient, with a
mass-conservative storage term so that aperture changes (elastic or
dilatant) are accounted for as stored fluid volume.

Units (unit out-of-plane thickness, 1 m):
    T  = b^3 / (12 mu)             [m^3 / (Pa s)]   per segment
    s  = 1/Kn + b c_w              [m / Pa]         storage per fracture area
    C  = sum(0.5 * l * s)          [m^3 / Pa]       nodal capacitance
    V  = sum(0.5 * l * b)          [m^3]            nodal fluid volume
    q                              [m^3 / s]        nodal source (+ = injection)
Field-unit conversions: T_field [m^2/s] = T * rho g,  S [-] = s * rho g.
"""
from dataclasses import dataclass
import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import splu, spsolve


@dataclass
class Fluid:
    mu: float = 1e-3
    rho: float = 1000.0
    g: float = 9.81
    c_w: float = 4.4e-10

    @property
    def rho_g(self):
        return self.rho * self.g


L_MIN = float(__import__('os').environ.get('DFN_LMIN', '0.01'))   # [m] (env DFN_LMIN; default 0.01 = v9) minimum effective segment length: near-coincident intersections otherwise give conductances ~1e7x the median (ill-conditioned)

def laplacian(net, T_seg):
    n = len(net.nodes)
    C = T_seg / np.maximum(net.seg_len, L_MIN)
    i, j = net.seg_i, net.seg_j
    return coo_matrix((np.concatenate([C, C, -C, -C]),
                       (np.concatenate([i, j, i, j]), np.concatenate([i, j, j, i]))),
                      shape=(n, n)).tocsr()


def nodal_sum(net, seg_values):
    n = len(net.nodes)
    h = 0.5 * seg_values
    return np.bincount(net.seg_i, h, n) + np.bincount(net.seg_j, h, n)


def components(net, mask=None):
    n = len(net.nodes)
    m = np.ones(len(net.seg_i), bool) if mask is None else mask
    adj = coo_matrix((np.ones(m.sum()), (net.seg_i[m], net.seg_j[m])), shape=(n, n))
    return connected_components(adj, directed=False)[1]


def solve(net, T_seg, dir_nodes, dir_vals, q=None, dt=np.inf, C=None,
          p_k=None, dV=None):
    """
    One linear solve.

    steady   (dt = inf):  A p = q
    transient          :  (A + C/dt) p = q + C/dt p_k - dV/dt
                          where dV = V(p_k) - V_old (Picard linearisation of
                          the stored volume about the current iterate p_k).
    Dirichlet nodes are eliminated symmetrically. In steady mode, clusters
    without a Dirichlet node are dropped (NaN) — they are singular.

    Returns p (NaN for dropped nodes) and the net flow from each Dirichlet
    node into the network [m^3/s] (zero elsewhere).
    """
    n = len(net.nodes)
    A = laplacian(net, T_seg)
    rhs = np.zeros(n) if q is None else q.astype(float).copy()
    if np.isfinite(dt):
        A = A + diags(C / dt)
        rhs += C / dt * p_k - dV / dt
        live = np.ones(n, bool)
    else:
        lab = components(net)
        live = np.isin(lab, np.unique(lab[dir_nodes]))
        if q is not None and np.any(q[~live] != 0):
            raise RuntimeError("Source in a cluster with no fixed-pressure node (steady state undefined).")
    is_dir = np.zeros(n, bool); is_dir[dir_nodes] = True
    free = np.flatnonzero(live & ~is_dir)
    p = np.full(n, np.nan)
    p[dir_nodes] = dir_vals
    if free.size:
        Aff = A[free][:, free].tocsc()
        b = rhs[free] - A[free][:, dir_nodes] @ p[dir_nodes]
        p[free] = splu(Aff).solve(b) if free.size > 2000 else spsolve(Aff, b)
    pf = np.where(np.isnan(p), 0.0, p)
    out = np.zeros(n)
    out[dir_nodes] = (A[dir_nodes] @ pf) - rhs[dir_nodes]
    return p, out
