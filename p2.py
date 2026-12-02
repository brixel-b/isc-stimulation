import sys, pickle, warnings, numpy as np
sys.path.insert(0, '/home/claude/dfn'); warnings.simplefilter('ignore')
import dfn_flow_solver as fs
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import splu
D = pickle.load(open('/home/claude/v4/probe/state3.pkl', 'rb'))
n, i, j, T, L, outer = D['n'], D['si'], D['sj'], D['T'], D['seg_len'], D['outer']
srcs = ['inj2p4', 'prp1p1', 'inj1p4', 'inj1p1', 'prp1p3', 'prp1p2', 'inj2p5']
obs_all = [k for k in D['wells']]
def lap(C):
    return coo_matrix((np.r_[C, C, -C, -C], (np.r_[i, j, i, j], np.r_[i, j, j, i])), shape=(n, n)).tocsr()
for lmin, tag in ((0.01, 'L_MIN = 1 cm (as used)'), (0.0, 'no floor (true lengths)')):
    C = T / np.maximum(L, lmin) if lmin > 0 else T / L
    A = lap(C)
    errs, rel = [], []
    for src in srcs:
        w = D['wells'][src]
        dirn = np.r_[outer, w]; vals = np.r_[np.zeros(len(outer)), 1.0]
        isd = np.zeros(n, bool); isd[dirn] = True
        xg = fs.solve_laplacian_gth(n, i, j, C, dirn, vals)
        live = ~np.isnan(xg); f = np.where(live & ~isd)[0]
        x = np.full(n, np.nan); x[dirn] = vals
        x[f] = splu(A[f][:, f].tocsc()).solve(-(A[f][:, dirn] @ vals))
        ob = [D['wells'][k] for k in obs_all if k != src and live[D['wells'][k]]]
        e = np.abs(x[ob] - xg[ob]); errs.append(e.max()); rel.append(np.max(e / np.maximum(xg[ob], 1e-300)))
    print(f'{tag}: contrast {C.max()/C.min():.1e}; steady LU vs exact at intervals: max abs err {max(errs):.1e} (source = 1), max rel err {max(rel):.1e}')
    if lmin > 0: xg_floor = {s: None for s in srcs}
# effect of the floor itself on interval responses (exact solver both ways)
out = []
for src in srcs:
    w = D['wells'][src]; dirn = np.r_[outer, w]; vals = np.r_[np.zeros(len(outer)), 1.0]
    a = fs.solve_laplacian_gth(n, i, j, T / np.maximum(L, 0.01), dirn, vals)
    b = fs.solve_laplacian_gth(n, i, j, T / L, dirn, vals)
    ob = [D['wells'][k] for k in obs_all if k != src and not np.isnan(a[D['wells'][k]])]
    out.append(np.max(np.abs(np.log10(np.maximum(a[ob], 1e-30) / np.maximum(b[ob], 1e-30)))[a[ob] > 1e-6]) if np.any(a[ob] > 1e-6) else 0)
print(f'effect of 1 cm floor on steady interval responses (exact solves, responses > 1e-6 of source): max |dlog10| = {max(out):.3f}')
# transient matrix: LU vs refined (edge-form residual) for dt from 1 s to 1e5 s
s = D['s']; Cnode = np.bincount(i, 0.5 * L * s, n) + np.bincount(j, 0.5 * L * s, n)
C = T / np.maximum(L, 0.01); A = lap(C); free = np.setdiff1d(np.arange(n), outer)
Aff = A[free][:, free]
w = np.searchsorted(free, D['wells']['inj2p4'])
for dt in (1.0, 1e2, 1e4, 1e6):
    M = (Aff + diags(Cnode[free] / dt)).tocsc(); rhs = np.zeros(len(free)); rhs[w] = 1e-9
    lu = splu(M); x = lu.solve(rhs); y = x.copy()
    ff = np.zeros(n)
    for _ in range(6):
        ff[:] = 0; ff[free] = y; q = C * (ff[i] - ff[j]); r = np.bincount(i, q, n) - np.bincount(j, q, n)
        r = r[free] + Cnode[free] / dt * y - rhs; y -= lu.solve(r)
    obi = [np.searchsorted(free, D['wells'][k]) for k in obs_all if D['wells'][k] in set(free)]
    print(f'transient dt={dt:8.0e} s: LU vs refined, max rel err at intervals {np.max(np.abs(x[obi]-y[obi])/np.maximum(np.abs(y[obi]),1e-300)):.1e} '
          f'(intervals with signal > 1e-6 of source: {np.max(np.abs(x[obi]-y[obi])[np.abs(y[obi])>1e-6*abs(y[w])]/np.abs(y[obi])[np.abs(y[obi])>1e-6*abs(y[w])]) if np.any(np.abs(y[obi])>1e-6*abs(y[w])) else 0:.1e})')
