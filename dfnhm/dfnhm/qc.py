"""Forward-model QC gate (12 Dec 2026, audit follow-up).

Every run type calls one of these and writes the returned dict next to its outputs (key 'qc'); gate() raises if a hard check fails.

steady_qc(net, T, p, dir_nodes, out)        nodal conservation at free nodes, Dirichlet in/outflow balance
transient_qc(lt, times, q, x_all=None)      mass balance of a LinearTransient constant-rate run:
                                            injected volume = storage change + outflow to the drained (outer) nodes
settings()                                  numerical settings and library versions (L_MIN, DT_PER_DEC, SITE_DX, ...)
range_check(name, values, lo, hi)           physically bounded quantities (shares, fractions) must lie in [lo, hi]

Thresholds (hard): steady componentwise nodal backward error <= 1e-8 (measured 6e-10); inflow/outflow balance over fixed-pressure nodes <= 1e-4
(floating-point flux cancellation on floored segments, measured ~1e-5); transient relative mass-balance error <= 1e-5 (amended 12 Dec from 1e-6: the per-step linear residual of
LinearTransient stalls at ~1e-6 of the rhs on the site networks - float64 limit for conductance ratios ~4e6, not improved by
refinement even with extended-precision residuals);
range checks exact (tolerance 1e-9).
"""
import os, sys, numpy as np
from .flow import conductance, segment_flux, laplacian, L_MIN

TOL_STEADY, TOL_BAL, TOL_MASS, TOL_RANGE = 1e-8, 1e-4, 1e-5, 1e-9   # TOL_MASS 1e-6 -> 1e-5: NUM1 amendment 1 (12 Dec, approved)


def settings():
    import scipy
    return dict(L_MIN=L_MIN, DT_PER_DEC=os.environ.get('DT_PER_DEC', '12'), SITE_DX=os.environ.get('SITE_DX'),
                DFN_LMIN=os.environ.get('DFN_LMIN'), numpy=np.__version__, scipy=scipy.__version__, python=sys.version.split()[0])


def steady_qc(net, T, p, dir_nodes, out=None):
    """p from flow.solve (NaN = dropped cluster). Residual = net segment flux out of each free live node (should be 0)."""
    q = segment_flux(net, T, p); n = len(net.nodes)
    div = np.bincount(net.seg_i, q, n) - np.bincount(net.seg_j, q, n)      # net outflow of each node
    live = ~np.isnan(p); free = live.copy(); free[np.asarray(dir_nodes)] = False
    scale = max(np.abs(q).max(), 1e-300)
    # componentwise backward error: |net outflow| / sum over the node's segments of C (|p_i| + |p_j|)  (flux cancellation at
    # high-conductance nodes makes residual / max|q| meaningless: dp ~ eps*|p| times C up to ~4e6 x median)
    C = conductance(net, T); pa = np.abs(np.where(np.isnan(p), 0.0, p)); g = C * (pa[net.seg_i] + pa[net.seg_j])
    den = np.maximum(np.bincount(net.seg_i, g, n) + np.bincount(net.seg_j, g, n), 1e-300)
    r = dict(kind='steady', rel_residual=float((np.abs(div) / den)[free].max()) if free.any() else 0.0,
             dir_balance=float(abs(div[np.asarray(dir_nodes)].sum()) / max(np.abs(div[np.asarray(dir_nodes)]).sum(), 1e-300)))
    if out is not None:                                                        # solver's reported Dirichlet flows vs flux sums
        d = np.asarray(dir_nodes); r['out_vs_flux'] = float(np.abs(out[d] - div[d]).max() / scale)
    r['ok'] = bool(r['rel_residual'] <= TOL_STEADY and r['dir_balance'] <= TOL_BAL and r.get('out_vs_flux', 0) <= TOL_BAL)
    return r


def transient_qc(lt, times, q):
    """Re-runs a LinearTransient constant-rate test recording all free nodes. q: dict node -> rate [m^3/s per m]."""
    t, X = lt.run(times, q=q, record=list(lt.free))
    Qtot = sum(q.values()); Vin = Qtot * (t[-1] - t[0])
    stored = float(lt.Cf @ X[-1])
    # outflow to outer nodes: -sum over free rows of A_fo x_o is zero (x_o = 0); flux to outer = column sums of A_ff restricted
    colsum = np.asarray(lt.Aff.sum(axis=0)).ravel()                            # = -(sum of A_outer,j) = conductance to outer nodes
    flux_out = X @ colsum                                                      # [m^3/s per m] at each time
    out_vol = float(np.sum(0.5 * (flux_out[1:] + flux_out[:-1]) * np.diff(t))) # trapezoid (diagnostic)
    out_be = float(np.sum(flux_out[1:] * np.diff(t)))                          # backward Euler consistent
    err = abs(Vin - stored - out_be) / max(abs(Vin), 1e-300)
    return dict(kind='transient', V_in=Vin, V_stored=stored, V_out=out_be, V_out_trap=out_vol, rel_mass_error=float(err),
                ok=bool(err <= TOL_MASS))


def range_check(name, values, lo=0.0, hi=1.0):
    v = np.asarray(values, float); v = v[np.isfinite(v)]
    bad = int(((v < lo - TOL_RANGE) | (v > hi + TOL_RANGE)).sum())
    return dict(kind='range', name=name, lo=lo, hi=hi, n=int(v.size), n_bad=bad, vmin=float(v.min()) if v.size else None,
                vmax=float(v.max()) if v.size else None, ok=bad == 0)


def gate(*checks):
    """Raise RuntimeError if any check failed; returns the list for logging."""
    bad = [c for c in checks if not c['ok']]
    if bad: raise RuntimeError(f'QC gate failed: {bad}')
    return list(checks)
