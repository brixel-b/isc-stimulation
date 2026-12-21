"""Static stress transfer from stimulation slip (Krietsch et al. 2020, Table 1) onto mid-field interval fractures.
Full-space elastic point-dislocation summation over discretised circular patches with elliptical slip.
Sign: tension positive; Δσn > 0 = unclamping."""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from gts_faults import faults, plane
E, NU = 35e9, 0.25; MU = E/(2*(1 + NU)); LAM = 2*MU*NU/(1 - 2*NU)
C = 1/(16*np.pi*MU*(1 - NU)); A = 3 - 4*NU
def unit(az, plunge):  # azimuth from N clockwise, plunge down positive; returns (E, N, Up)
    a, p = np.radians(az), np.radians(plunge); return np.array([np.sin(a)*np.cos(p), np.cos(a)*np.cos(p), -np.sin(p)])
def disp(X, src, M):
    """u at points X (n,3) from point moment tensors M (m,3,3) at src (m,3)."""
    R = X[:, None, :] - src[None, :, :]; r = np.linalg.norm(R, axis=2); g = R/r[..., None]
    d = np.eye(3)
    # dG_ij/dx_k
    dG = C/r[..., None, None, None]**2*(-A*np.einsum("ij,abk->abijk", d, g) + np.einsum("ik,abj->abijk", d, g)
                                         + np.einsum("jk,abi->abijk", d, g) - 3*np.einsum("abi,abj,abk->abijk", g, g, g))
    return -np.einsum("bjk,abijk->ai", M, dG)
def stress(X, src, M, h=0.02):
    J = np.zeros((len(X), 3, 3))
    for k in range(3):
        e = np.zeros(3); e[k] = h; J[:, :, k] = (disp(X + e, src, M) - disp(X - e, src, M))/(2*h)
    eps = 0.5*(J + J.transpose(0, 2, 1)); tr = np.trace(eps, axis1=1, axis2=2)
    return LAM*tr[:, None, None]*np.eye(3) + 2*MU*eps
def patch(centre, n, dvec, s0, a, opening=0.0, ds=0.2):
    u1 = dvec/np.linalg.norm(dvec); u2 = np.cross(n, u1)
    g = np.arange(-a + ds/2, a, ds); P, W = [], []
    for x in g:
        for y in g:
            rr = np.hypot(x, y)
            if rr < a: P.append(centre + x*u1 + y*u2); W.append(np.sqrt(1 - rr**2/a**2))
    P, W = np.array(P), np.array(W); dA = ds*ds
    Ms = MU*s0*dA*(np.outer(n, u1) + np.outer(u1, n))
    Mo = opening*dA*(LAM*np.eye(3) + 2*MU*np.outer(n, n))
    return P, W[:, None, None]*(Ms + Mo)[None]
if __name__ == "__main__":
    # sign check: opening crack in z=0, point above centre should be compressed (σzz < 0)
    P, Mt = patch(np.zeros(3), np.array([0, 0, 1.]), np.array([1., 0, 0]), 0.0, 2.0, opening=1e-3, ds=0.1)
    print("check σzz above opening crack centre (MPa, expect <0):", stress(np.array([[0, 0, 1.0]]), P, Mt)[0, 2, 2]/1e6)
    P, Mt = patch(np.zeros(3), np.array([0, 0, 1.]), np.array([1., 0, 0]), 0.0, 2.0, opening=1e-3, ds=0.1)
    print("check σzz in plane beyond tip (expect >0):", stress(np.array([[2.6, 0, 0.0]]), P, Mt)[0, 2, 2]/1e6)
