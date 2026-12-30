"""steady_refined_v3 (31 Dec 2026, fbg_structures_amend2.md / steady247_prereg.md) = steady_refined_v2 with the refinement replaced by
extended-precision residual refinement: start from the scaled-LU solve, residual in np.longdouble, up to 30 steps, keep the iterate with the
smallest max nodal imbalance (stop when it no longer decreases). Gate unchanged. v2 docstring: steady_refined_v2 (30 Dec 2026, logged 16:00 before use) = steady_refined_v1 plus symmetric diagonal (Jacobi) scaling of the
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
    lu = splu((D @ Aff @ D).tocsc()); sol = lambda r: d * lu.solve(d * r)
    AffL = Aff.tocsr().astype(np.longdouble); rhsL = rhs.astype(np.longdouble)
    def imb_of(xv):
        pp = p.copy(); pp[free] = np.asarray(xv, float); qq = segment_flux(net, T, pp); dv_ = np.bincount(net.seg_i, qq, n) - np.bincount(net.seg_j, qq, n)
        Qv = float((A[dn] @ np.where(np.isnan(pp), 0.0, pp))[-1]); fr_ = ~np.isnan(pp); fr_[dn] = False
        return float(np.abs(dv_[fr_]).max() / abs(Qv)) if fr_.any() and Qv != 0 else 0.0
    x = sol(rhs).astype(np.longdouble); best = imb_of(x); nref = 0
    for _ in range(30):
        xn = x + sol(np.asarray(rhsL - AffL @ x, float)).astype(np.longdouble); bn = imb_of(xn)
        if bn >= best: break
        x, best, nref = xn, bn, nref + 1
    x = np.asarray(x, float)
    p[free] = x; pf = np.where(np.isnan(p), 0.0, p); out = A[dn] @ pf; Q = float(out[-1])
    q = segment_flux(net, T, p); div = np.bincount(net.seg_i, q, n) - np.bincount(net.seg_j, q, n)
    fr = ~np.isnan(p); fr[dn] = False
    c = QC.steady_qc(net, T, p, dn); imb = float(np.abs(div[fr]).max() / abs(Q)) if fr.any() and Q != 0 else 0.0
    c = dict(c, max_imbalance_over_Q=imb, tol_cw=TOL_CW, tol_imb=TOL_IMB, n_refine=nref, scaling="jacobi+longdouble")
    c["ok"] = bool(c["rel_residual"] <= TOL_CW and imb <= TOL_IMB and c["dir_balance"] <= QC.TOL_BAL)
    live_seg = ~(np.isnan(p[net.seg_i]) | np.isnan(p[net.seg_j]))
    return p, q, Q, live_seg, c
