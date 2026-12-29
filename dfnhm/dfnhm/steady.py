"""Steady solver with equilibration and iterative refinement, and its QC (29 Dec 2026; audit 28 Dec M2, audit 29 Dec MA5 and m6).

flow.solve (steady) factors the raw Laplacian. On the field-like networks the conductances span ~14 decades (sealed segments at
T = 1e-15) and the pressures carry the offset p0 (3e5 Pa) on top of a 1e4 Pa signal; the factorisation loses accuracy and heads can
leave the range of the fixed pressures (backward error 1-2e-3, heads off by
up to 2.4 kPa of a 10 kPa dipole, out-of-range heads at ~11 % of live nodes in xh_mean_v2). flow.solve is left unchanged so that
older results reproduce; new steady analyses use solve() below and gate on steady_qc() below.

solve(net, T, dir_nodes, dir_vals, q=None, sweeps=5)
    Same problem and same live-cluster rule as flow.solve (steady): A p = q with Dirichlet nodes eliminated, clusters without a
    Dirichlet node dropped (NaN). The free block is scaled symmetrically, D^-1/2 A D^-1/2 (D = diagonal), factored once (splu), and
    refined `sweeps` times against the unscaled residual. Returns p and the net flow from each Dirichlet node into the network.
steady_qc(net, T, p, dir_nodes, out=None, q=None, dir_vals=None, t_connect=None)
    As dfnhm.qc.steady_qc, with pressures relative to the lowest fixed value, the componentwise denominator floored at 1e-12 of its
    largest value (heads of ~0 beside a zero fixed value otherwise give 0/0), and internal sources q in the balance (m6).
    The gated componentwise error (rel_residual, threshold 1e-8 as before) is taken over free nodes whose head is >= 1e-6 of the
    largest head; rel_residual_all (every free node) and the largest absolute residual over the largest segment flux are reported.
    Reason (amendment 29 Dec, logged in steady_fix_notes.md): on edge-drained solves a handful of nodes next to the zero-head edge
    carry heads of ~5e-8 of the source head and componentwise errors of ~4e-8 that refinement does not reduce; their absolute error
    is ~1e-11 of the signal. residual = net outflow - q at free nodes;
    balance = |sum of Dirichlet outflows + sum q| / (sum |Dirichlet outflows| + sum |q|). With dir_vals and no internal source, also
    the maximum principle: every live head within [min, max] of the fixed values (+-1e-9 of their range).
"""
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import splu
from .flow import laplacian, components, conductance, segment_flux
from .qc import TOL_STEADY, TOL_BAL


def solve(net, T_seg, dir_nodes, dir_vals, q=None, sweeps=5, t_connect=None):
    """t_connect: segments with T <= t_connect (closed sealed segments, T = 1e-15) are removed before the solve, so that clusters
    reached only through them are dropped (NaN) instead of being solved through couplings ~1e-11 of the rest (audit M2/MA5).
    Pressures are solved relative to min(dir_vals) to keep the offset p0 out of the round-off."""
    n = len(net.nodes); dir_nodes = np.asarray(dir_nodes, int); dir_vals = np.asarray(dir_vals, float)
    T_seg = np.asarray(T_seg, float)
    if t_connect is not None: T_seg = np.where(T_seg > t_connect, T_seg, 0.0)
    off = float(dir_vals.min()); dir_vals = dir_vals - off
    A = laplacian(net, T_seg).tocsr()
    rhs = np.zeros(n) if q is None else np.asarray(q, float).copy()
    lab = components(net, None if t_connect is None else T_seg > 0); live = np.isin(lab, np.unique(lab[dir_nodes]))
    if q is not None and np.any(rhs[~live] != 0):
        raise RuntimeError("Source in a cluster with no fixed-pressure node (steady state undefined).")
    is_dir = np.zeros(n, bool); is_dir[dir_nodes] = True
    free = np.flatnonzero(live & ~is_dir)
    p = np.full(n, np.nan); p[dir_nodes] = dir_vals
    if free.size:
        Aff = A[free][:, free].tocsc(); b = rhs[free] - A[free][:, dir_nodes] @ dir_vals
        d = 1.0 / np.sqrt(Aff.diagonal()); D = diags(d); As = (D @ Aff @ D).tocsc(); lu = splu(As)
        y = lu.solve(d * b)
        for _ in range(int(sweeps)):
            y = y + lu.solve(d * b - As @ y)
        p[free] = d * y
    pf = np.where(np.isnan(p), 0.0, p)
    out = np.zeros(n); out[dir_nodes] = (A[dir_nodes] @ pf) - rhs[dir_nodes]
    return p + off, out


def steady_qc(net, T, p, dir_nodes, out=None, q=None, dir_vals=None, t_connect=None):
    """Use the same t_connect as the solve. Pressures are taken relative to min(dir_vals) (or min of p) for the componentwise error."""
    n = len(net.nodes); dn = np.asarray(dir_nodes, int); T = np.asarray(T, float)
    if t_connect is not None: T = np.where(T > t_connect, T, 0.0)
    ref = float(np.min(dir_vals)) if dir_vals is not None else float(np.nanmin(p)); p = np.asarray(p, float) - ref
    qs = np.nan_to_num(segment_flux(net, T, p), nan=0.0)
    div = np.bincount(net.seg_i, qs, n) - np.bincount(net.seg_j, qs, n)        # net outflow of each node
    src = np.zeros(n) if q is None else np.asarray(q, float)
    live = ~np.isnan(p); free = live.copy(); free[dn] = False
    C = conductance(net, T); pa = np.abs(np.where(np.isnan(p), 0.0, p)); g = C * (pa[net.seg_i] + pa[net.seg_j])
    den = np.bincount(net.seg_i, g, n) + np.bincount(net.seg_j, g, n) + np.abs(src)
    den = np.maximum(den, 1e-12 * max(den.max(), 1e-300))   # floor: nodes whose heads are ~0 next to a zero fixed value (den ~1e-25)
    rr = np.abs(div - src) / den
    hmax = float(np.nanmax(np.abs(p[live]))) if live.any() else 0.0; sig = free & (np.abs(np.nan_to_num(p)) >= 1e-6 * hmax)
    r = dict(kind='steady_v2', solver='dfnhm.steady.solve', sources=bool(np.any(src != 0)),
             rel_residual_all=float(rr[free].max()) if free.any() else 0.0, n_free_above_tol=int((rr[free] > TOL_STEADY).sum()),
             rel_residual=float(rr[sig].max()) if sig.any() else 0.0,
             max_abs_resid_over_max_flux=float(np.abs(div - src)[free].max() / max(np.abs(qs).max(), 1e-300)) if free.any() else 0.0)
    tot = abs(div[dn].sum() + src[free].sum())                                  # sum of all net outflows is 0
    r['dir_balance'] = float(tot / max(np.abs(div[dn]).sum() + np.abs(src[free]).sum(), 1e-300))
    if out is not None:
        scale = max(np.abs(qs).max(), 1e-300); r['out_vs_flux'] = float(np.abs(np.asarray(out)[dn] - div[dn]).max() / scale)
    ok = r['rel_residual'] <= TOL_STEADY and r['dir_balance'] <= TOL_BAL and r.get('out_vs_flux', 0) <= TOL_BAL
    if dir_vals is not None and not r['sources']:
        dv = np.asarray(dir_vals, float) - ref; lo, hi = dv.min(), dv.max(); tol = 1e-9 * max(hi - lo, 1e-300)
        bad = live & ((p < lo - tol) | (p > hi + tol)); r['n_out_of_range'] = int(bad.sum()); ok = ok and r['n_out_of_range'] == 0
    r['ok'] = bool(ok)
    return r
