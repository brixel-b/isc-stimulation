"""steady_refined_v2 (30 Dec 2026, logged 16:00 before use) = steady_refined_v1 plus symmetric diagonal (Jacobi) scaling of the
free-node matrix before LU; gate back at the original dfnhm.qc.TOL_STEADY (1e-8). v1: radial steady solve relative to p0 with iterative
refinement. Source node at +dp, outer nodes at 0; clusters without a fixed node are dropped (NaN), as
dfnhm.flow.solve. QC: dfnhm.qc.steady_qc componentwise residual <= TOL_CW (1e-6), max nodal imbalance <= TOL_IMB (1e-6) x Q,
Dirichlet balance <= dfnhm.qc.TOL_BAL."""
import numpy as np
from scipy.sparse.linalg import splu
from scipy.sparse import diags
from dfnhm.flow import laplacian, components, segment_flux
from dfnhm import qc as QC
TOL_CW, TOL_IMB, N_REFINE = QC.TOL_STEADY, 1e-6, 6
def radial(net, T, src_node, outer, dp=1e4):
    n = len(net.nodes); A = laplacian(net, T); lab = components(net); dn = np.append(np.asarray(outer), int(src_node))
    dv = np.r_[np.zeros(len(outer)), dp]; live = np.isin(lab, np.unique(lab[dn])); isd = np.zeros(n, bool); isd[dn] = True
    free = np.flatnonzero(live & ~isd); p = np.full(n, np.nan); p[dn] = dv
    Aff = A[free][:, free].tocsc(); rhs = -(A[free][:, dn] @ p[dn]); d = 1.0 / np.sqrt(Aff.diagonal()); D = diags(d)
    lu = splu((D @ Aff @ D).tocsc()); sol = lambda r: d * lu.solve(d * r); x = sol(rhs)
    for _ in range(N_REFINE): x = x + sol(rhs - Aff @ x)
    p[free] = x; pf = np.where(np.isnan(p), 0.0, p); out = A[dn] @ pf; Q = float(out[-1])
    q = segment_flux(net, T, p); div = np.bincount(net.seg_i, q, n) - np.bincount(net.seg_j, q, n)
    fr = ~np.isnan(p); fr[dn] = False
    c = QC.steady_qc(net, T, p, dn); imb = float(np.abs(div[fr]).max() / abs(Q)) if fr.any() and Q != 0 else 0.0
    c = dict(c, max_imbalance_over_Q=imb, tol_cw=TOL_CW, tol_imb=TOL_IMB, n_refine=N_REFINE, scaling="jacobi")
    c["ok"] = bool(c["rel_residual"] <= TOL_CW and imb <= TOL_IMB and c["dir_balance"] <= QC.TOL_BAL)
    live_seg = ~(np.isnan(p[net.seg_i]) | np.isnan(p[net.seg_j]))
    return p, q, Q, live_seg, c
