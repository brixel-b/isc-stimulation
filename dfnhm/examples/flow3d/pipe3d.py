"""pipe3d - steady single-phase flow in a 3D network of planar disc fractures (DESCRIPTIVE prototype, 14 Dec 2026).

Method (a refinement of the classical pipe-network model, e.g. Cacas et al. 1990, Dershowitz & Fidelibus 1999):
  * each fracture = disc (centre c, unit normal n, radius r, transmissivity T), clipped to an axis-aligned box;
  * fracture/fracture intersection segments and fracture/box-face segments are discretised with nodes at spacing h;
    nodes on an intersection are SHARED by the two fractures (head continuity at the nodes);
  * each fracture's region (disc cap box, convex) is filled with rim + interior points and Delaunay-triangulated in its plane;
  * P1 finite elements on every fracture (edge conductance = T/2 * cot(opposite angle), summed over triangles) - so
    the 'pipes' are mesh edges, and a linear head field is reproduced exactly (the classical one-node-per-intersection
    pipe model is not exact when fractures are large relative to their spacing);
  * Dirichlet heads on box faces (others no-flow); components not connected to a Dirichlet node are dropped.
Head in m, T in m2/s, Q in m3/s."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl
from scipy.sparse.csgraph import connected_components
from scipy.spatial import Delaunay, cKDTree

def basis(n):
    a = np.array([1.0, 0, 0]) if abs(n[0]) < 0.9 else np.array([0, 1.0, 0])
    e1 = np.cross(n, a); e1 /= np.linalg.norm(e1); return e1, np.cross(n, e1)

def clip_line_disc(p0, u, c, r):                      # |p0 + t u - c| <= r, line in the disc plane, |u| = 1
    w = p0 - c; b = w @ u; q = w @ w - r * r; D = b * b - q
    if D <= 0: return None
    s = np.sqrt(D); return -b - s, -b + s

def clip_line_box(p0, u, box, t0, t1):               # slab clipping to [xmin,xmax]x[ymin,ymax]x[zmin,zmax]
    for k in range(3):
        lo, hi = box[2 * k], box[2 * k + 1]
        if abs(u[k]) < 1e-14:
            if p0[k] < lo - 1e-12 or p0[k] > hi + 1e-12: return None
            continue
        a, b = (lo - p0[k]) / u[k], (hi - p0[k]) / u[k]
        if a > b: a, b = b, a
        t0, t1 = max(t0, a), min(t1, b)
        if t0 >= t1: return None
    return t0, t1

def plane_plane(n1, d1, n2, d2):
    u = np.cross(n1, n2); nu = np.linalg.norm(u)
    if nu < 1e-9: return None
    u /= nu; p0 = np.linalg.solve(np.array([n1, n2, u]), np.array([d1, d2, 0.0])); return p0, u

class Network:
    def __init__(self, C, N, R, T, box, h):
        self.C, self.N, self.R, self.T = np.asarray(C, float), np.asarray(N, float), np.asarray(R, float), np.asarray(T, float)
        self.N /= np.linalg.norm(self.N, axis=1)[:, None]; self.box = np.asarray(box, float); self.h = float(h)
        self.P = []; self.face = []                     # global node coordinates, face id (-1 none, 0..5 = xmin,xmax,ymin,ymax,zmin,zmax)
        self.fnodes = [[] for _ in range(len(self.R))]  # global node ids per fracture (shared + own)
        self.nint = 0

    def _add_seg(self, a, b, fracs, face=-1):
        L = np.linalg.norm(b - a); m = max(1, int(np.ceil(L / self.h)))
        ids = []
        for s in np.linspace(0, 1, m + 1):
            self.P.append(a + s * (b - a)); self.face.append(face); ids.append(len(self.P) - 1)
        for f in fracs: self.fnodes[f].extend(ids)

    def build(self):
        C, N, R, box = self.C, self.N, self.R, self.box; nf = len(R); d = np.einsum('ij,ij->i', N, C)
        # candidate pairs by bounding spheres
        tree = cKDTree(C); pairs = tree.query_pairs(2 * R.max())
        for i, j in pairs:
            if np.linalg.norm(C[i] - C[j]) > R[i] + R[j]: continue
            pl = plane_plane(N[i], d[i], N[j], d[j])
            if pl is None: continue
            p0, u = pl; a = clip_line_disc(p0, u, C[i], R[i]); b = clip_line_disc(p0, u, C[j], R[j])
            if a is None or b is None: continue
            t = clip_line_box(p0, u, box, max(a[0], b[0]), min(a[1], b[1]))
            if t is None or t[1] - t[0] < 1e-6: continue
            self._add_seg(p0 + t[0] * u, p0 + t[1] * u, (i, j)); self.nint += 1
        # box faces
        for f in range(nf):
            for k in range(3):
                for side in (0, 1):
                    nk = np.zeros(3); nk[k] = 1.0; pl = plane_plane(N[f], d[f], nk, box[2 * k + side])
                    if pl is None: continue
                    p0, u = pl; a = clip_line_disc(p0, u, C[f], R[f])
                    if a is None: continue
                    t = clip_line_box(p0, u, box, *a)
                    if t is None or t[1] - t[0] < 1e-9: continue
                    self._add_seg(p0 + t[0] * u, p0 + t[1] * u, (f,), face=2 * k + side)
        # merge coincident segment nodes (crossing intersection lines, segment ends on box edges); keep smallest face id
        P = np.array(self.P); F = np.array(self.face); tol = 1e-6 * self.h
        grp = np.arange(len(P))
        for a, b in sorted(cKDTree(P).query_pairs(tol)):
            ra, rb = grp[a], grp[b]
            while grp[ra] != ra: ra = grp[ra]
            while grp[rb] != rb: rb = grp[rb]
            if ra != rb: grp[max(ra, rb)] = min(ra, rb)
        for k in range(len(grp)):
            r = k
            while grp[r] != r: r = grp[r]
            grp[k] = r
        for k in range(len(grp)):
            if F[k] >= 0 and (F[grp[k]] < 0 or F[k] < F[grp[k]]): F[grp[k]] = F[k]
        self.fnodes = [[int(grp[k]) for k in fl] for fl in self.fnodes]
        self.P = list(P); self.face = list(F)
        # rim + interior points, triangulate, assemble
        rows, cols, vals = [], [], []; self.tri = []
        for f in range(nf):
            e1, e2 = basis(N[f]); h = self.h
            nr = max(12, int(np.ceil(2 * np.pi * R[f] / h)))
            ang = np.linspace(0, 2 * np.pi, nr, endpoint=False)
            rim = C[f] + R[f] * (np.cos(ang)[:, None] * e1 + np.sin(ang)[:, None] * e2)
            g = np.arange(-R[f], R[f] + 1e-9, h); G = np.array([(x, y) for x in g for y in g if x * x + y * y < (R[f] - 0.5 * h) ** 2])
            inn = C[f] + G[:, 0:1] * e1 + G[:, 1:2] * e2 if len(G) else np.zeros((0, 3))
            own = np.r_[rim, inn]; inbox = np.all((own >= box[0::2] - 1e-9) & (own <= box[1::2] + 1e-9), axis=1); own = own[inbox]
            sh = np.array(sorted(set(self.fnodes[f])), int)
            if len(sh):                                  # drop own points too close to shared nodes
                dd, _ = cKDTree(np.array([self.P[k] for k in sh])).query(own) if len(own) else (np.zeros(0), None)
                own = own[dd > 0.45 * h] if len(own) else own
            ids = list(sh)
            for p in own: self.P.append(p); self.face.append(-1); ids.append(len(self.P) - 1)
            ids = np.array(ids, int)
            if len(ids) < 3: continue
            X = np.array([self.P[k] for k in ids]) - C[f]; uv = np.c_[X @ e1, X @ e2]
            # merge near-duplicate points (Delaunay robustness)
            _, keep = np.unique(np.round(uv / (1e-6 * h)).astype(np.int64), axis=0, return_index=True)
            if len(keep) < 3: continue
            try: tri = Delaunay(uv[keep])
            except Exception: continue
            gid = ids[keep]
            for s in tri.simplices:
                pa = uv[keep][s]; A2 = (pa[1, 0] - pa[0, 0]) * (pa[2, 1] - pa[0, 1]) - (pa[2, 0] - pa[0, 0]) * (pa[1, 1] - pa[0, 1])
                if abs(A2) < 1e-10 * h * h: continue
                for a_, b_, c_ in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
                    va, vb = pa[a_] - pa[c_], pa[b_] - pa[c_]; cot = (va @ vb) / abs(va[0] * vb[1] - va[1] * vb[0])
                    w = 0.5 * self.T[f] * cot; ia, ib = gid[s[a_]], gid[s[b_]]
                    rows += [ia, ib, ia, ib]; cols += [ib, ia, ia, ib]; vals += [-w, -w, w, w]
                self.tri.append((f, gid[s]))
        n = len(self.P); self.P = np.array(self.P); self.face = np.array(self.face)
        self.K = sp.csr_matrix((vals, (rows, cols)), shape=(n, n)); return self

    def solve(self, heads):                               # heads: {face_id: head}
        n = len(self.P); fixed = np.zeros(n, bool); hv = np.zeros(n)
        for fc, hh in heads.items(): m = self.face == fc; fixed[m] = True; hv[m] = hh
        nc, lab = connected_components(self.K != 0, directed=False)
        live = np.isin(lab, np.unique(lab[fixed]))         # components touching a Dirichlet node
        free = live & ~fixed; Kff = self.K[free][:, free]; rhs = -self.K[free][:, fixed] @ hv[fixed]
        h = hv.copy(); h[:] = np.nan; h[fixed] = hv[fixed]
        if free.any(): h[free] = spl.spsolve(Kff.tocsc(), rhs)
        hh = np.where(np.isnan(h), 0.0, h); r = self.K @ hh  # net outflow at each node (residual = boundary flux)
        Q = {fc: float(r[(self.face == fc)].sum()) for fc in heads}
        self.h = h; return h, Q
