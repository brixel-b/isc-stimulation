"""
Geometry: power-law DFN generation, clipping, intersections and the
node/segment graph, built for large domains (vectorized, grid-binned).

Fractures are straight segments in a square domain [0, L]^2.
Each fracture carries: zero-stress aperture b0, a 'sealed' flag
(mineral-filled, initially non-conductive, can be reactivated by shear
dilation) and an 'is_fault' flag for deterministic structures.

Wells (packed-off intervals in 2D) are inserted as exact nodes on the
fracture they intersect, so injection/observation points are not snapped
to arbitrary intersections.
"""
from dataclasses import dataclass, field
import numpy as np


# ---------------------------------------------------------------------------
# Generation
# ---------------------------------------------------------------------------

@dataclass
class DFNSpec:
    L: float = 100.0
    lmin: float = 1.0
    lmax: float = 100.0
    alpha: float = 2.5                    # n(l) ~ l^-alpha
    n_fractures: int | None = None
    p_target: float | None = None         # percolation parameter; overrides n_fractures
    orientation_sets: list | None = None  # [(mean_deg, kappa, weight), ...]; None = uniform
    aperture_mode: str = 'correlated'     # 'constant' | 'lognormal' | 'correlated'
    b_ref: float = 5e-5                   # aperture of an l = lmin fracture [m]
    sigma_log10_b: float = 0.3            # scatter for 'lognormal' (also added to 'correlated' if >0 and corr_scatter)
    gamma: float = 0.5                    # b ~ l^gamma for 'correlated'
    corr_scatter: bool = False            # add lognormal scatter on top of b ~ l^gamma
    sealed_fraction: float = 0.0          # fraction of fractures initially sealed
    b_sealed: float = 1e-7                # hydraulic aperture of sealed fractures [m]
    seed: int | None = None


def percolation_parameter(lengths, L):
    """
    Dimensionless 2D percolation parameter for a power-law network
    (Bour & Davy 1997; de Dreuzy et al. 2000, 2001):
        p = (1/L^2) [ sum_{l<L} l^2  +  sum_{l>=L} L l ]
    i.e. small fractures contribute their excluded area, fractures larger
    than the system contribute in proportion to their length.
    The numerical prefactor (pi^2/8 etc.) is omitted; the threshold p_c
    is meant to be calibrated numerically with this definition.
    """
    l = np.asarray(lengths, float)
    return (np.sum(l[l < L] ** 2) + np.sum(L * l[l >= L])) / L**2


def _sample_lengths(rng, n, lmin, lmax, alpha):
    u = rng.uniform(size=n)
    if abs(alpha - 1) < 1e-10:
        return lmin * np.exp(u * np.log(lmax / lmin))
    e = 1 - alpha
    return (u * (lmax**e - lmin**e) + lmin**e) ** (1 / e)


def _sample_orientations(rng, n, sets):
    if not sets:
        return rng.uniform(0, np.pi, n)
    w = np.array([s[2] for s in sets], float)
    k = rng.choice(len(sets), size=n, p=w / w.sum())
    theta = np.empty(n)
    for i, (mean, kappa, _) in enumerate(sets):
        m = k == i
        # axial data: sample doubled angle from von Mises
        theta[m] = rng.vonmises(2 * np.deg2rad(mean), kappa, m.sum()) / 2
    return np.mod(theta, np.pi)


@dataclass
class Fractures:
    xy: np.ndarray          # (nf, 4) clipped endpoints
    b0: np.ndarray          # zero-effective-stress aperture
    sealed: np.ndarray      # bool
    is_fault: np.ndarray    # bool
    L: float
    dip: np.ndarray = None       # dip angle [deg] (3D orientation in a horizontal section); default 90
    dip_side: np.ndarray = None  # +1: dip direction = strike + 90 deg, -1: strike - 90 deg
    b_latent: np.ndarray = None  # zero-stress aperture once a sealed segment breaks down (default b0)
    cohesion: np.ndarray = None  # [Pa]; NaN -> FractureMechanics defaults
    T0: np.ndarray = None        # tensile strength [Pa] (breakdown above sigma_n + T0)
    zone: np.ndarray = None      # integer label (-1 = background)

    def __post_init__(self):
        n = len(self.b0)
        if self.dip is None: self.dip = np.full(n, 90.0)
        if self.dip_side is None: self.dip_side = np.ones(n)
        if self.b_latent is None: self.b_latent = np.asarray(self.b0, float).copy()
        if self.cohesion is None: self.cohesion = np.full(n, np.nan)
        if self.T0 is None: self.T0 = np.zeros(n)
        if self.zone is None: self.zone = np.full(n, -1, int)

    FIELDS = ('xy', 'b0', 'sealed', 'is_fault', 'dip', 'dip_side', 'b_latent', 'cohesion', 'T0', 'zone')

    def subset(self, m):
        return Fractures(**{k: getattr(self, k)[m] for k in self.FIELDS}, L=self.L)

    def concat(self, other):
        return Fractures(**{k: np.concatenate([getattr(self, k), getattr(other, k)]) for k in self.FIELDS},
                         L=self.L)

    @property
    def length(self):
        return np.hypot(self.xy[:, 2] - self.xy[:, 0], self.xy[:, 3] - self.xy[:, 1])

    def __len__(self):
        return len(self.b0)


def generate(spec: DFNSpec) -> Fractures:
    rng = np.random.default_rng(spec.seed)
    L = spec.L
    if spec.p_target is not None:
        probe = _sample_lengths(np.random.default_rng(0), 200_000, spec.lmin, spec.lmax, spec.alpha)
        term = np.where(probe < L, probe**2 / L**2, probe / L)
        n = max(1, int(round(spec.p_target / term.mean())))
    else:
        n = int(spec.n_fractures)

    l = _sample_lengths(rng, n, spec.lmin, spec.lmax, spec.alpha)
    th = _sample_orientations(rng, n, spec.orientation_sets)
    cx, cy = rng.uniform(0, L, n), rng.uniform(0, L, n)
    hx, hy = 0.5 * l * np.cos(th), 0.5 * l * np.sin(th)

    if spec.aperture_mode == 'constant':
        b = np.full(n, spec.b_ref)
    elif spec.aperture_mode == 'lognormal':
        b = 10 ** rng.normal(np.log10(spec.b_ref), spec.sigma_log10_b, n)
    elif spec.aperture_mode == 'correlated':
        b = spec.b_ref * (l / spec.lmin) ** spec.gamma
        if spec.corr_scatter:
            b *= 10 ** rng.normal(0, spec.sigma_log10_b, n)
    else:
        raise ValueError(spec.aperture_mode)

    sealed = rng.uniform(size=n) < spec.sealed_fraction
    b = np.where(sealed, spec.b_sealed, b)

    xy, keep = clip_segments(cx - hx, cy - hy, cx + hx, cy + hy, L)
    return Fractures(xy[keep], b[keep], sealed[keep], np.zeros(keep.sum(), bool), L)


def clip_xy(xy, L, origin=(0.0, 0.0)):
    """Clip raw segments (n,4) to [origin, origin+L]^2 working in shifted coordinates."""
    o = np.r_[origin, origin]
    c, keep = clip_segments(*(xy - o).T, L)
    return c + o, keep


def add_faults(fr: Fractures, faults):
    """faults: iterable of (x1, y1, x2, y2, b0[, sealed]) deterministic structures."""
    f = np.atleast_2d(np.asarray(faults, float))
    xy, keep = clip_segments(f[:, 0], f[:, 1], f[:, 2], f[:, 3], fr.L)
    sealed = f[:, 5].astype(bool) if f.shape[1] > 5 else np.zeros(len(f), bool)
    new = Fractures(xy[keep], f[keep, 4], sealed[keep], np.ones(keep.sum(), bool), fr.L)
    return fr.concat(new)


def add_fault_zone(fr: Fractures, x1, y1, x2, y2, b_core, half_width=10.0,
                   n_damage=200, decay=1.5, d0=0.5, lmin=0.5, lmax=10.0, alpha=2.5,
                   spread_deg=15.0, oblique_fraction=0.4, oblique_deg=60.0,
                   b_damage=4e-5, b_decay=0.5, sigma_log10_b=0.3,
                   sealed_fraction=0.0, b_sealed=1e-7, seed=None):
    """
    Fault zone = core + damage zone (e.g. Grimsel S1/S3 shear zones).

    Damage fractures: centres uniform along the core trace, perpendicular
    offset d with density ~ (d + d0)^-decay up to half_width on either side;
    orientation = fault strike +- spread (normal), except a fraction
    `oblique_fraction` at +-oblique_deg (Riedel/antithetic-like set, gives the
    zone its internal connectivity), lengths
    power law [lmin, lmax]; apertures b = b_damage (1 + d/d0)^-b_decay
    x lognormal scatter. Returns (Fractures, index array of damage fractures,
    index of the core).
    """
    rng = np.random.default_rng(seed)
    P1, P2 = np.array([x1, y1], float), np.array([x2, y2], float)
    t_hat = (P2 - P1) / np.linalg.norm(P2 - P1)
    n_hat = np.array([-t_hat[1], t_hat[0]])
    # offset by inverse CDF of (d + d0)^-decay on [0, W]
    u = rng.uniform(size=n_damage)
    e = 1 - decay
    a0, a1 = d0**e, (half_width + d0)**e
    d = (u * (a1 - a0) + a0) ** (1 / e) - d0
    d *= rng.choice([-1, 1], n_damage)
    s = rng.uniform(0, 1, n_damage)
    c = P1 + s[:, None] * (P2 - P1) + d[:, None] * n_hat
    l = _sample_lengths(rng, n_damage, lmin, lmax, alpha)
    th = np.arctan2(t_hat[1], t_hat[0]) + np.deg2rad(spread_deg) * rng.standard_normal(n_damage)
    obl = rng.uniform(size=n_damage) < oblique_fraction
    th[obl] += np.deg2rad(oblique_deg) * rng.choice([-1, 1], obl.sum())
    h = 0.5 * l[:, None] * np.column_stack([np.cos(th), np.sin(th)])
    b = b_damage * (1 + np.abs(d) / d0) ** (-b_decay) * 10 ** rng.normal(0, sigma_log10_b, n_damage)
    sealed = rng.uniform(size=n_damage) < sealed_fraction
    b = np.where(sealed, b_sealed, b)
    xy, keep = clip_segments(c[:, 0] - h[:, 0], c[:, 1] - h[:, 1], c[:, 0] + h[:, 0], c[:, 1] + h[:, 1], fr.L)
    n0 = len(fr)
    dz = fr.concat(Fractures(xy[keep], b[keep], sealed[keep], np.zeros(keep.sum(), bool), fr.L))
    dmg_idx = n0 + np.arange(keep.sum())
    out = add_faults(dz, [(x1, y1, x2, y2, b_core)])
    return out, dmg_idx, len(out) - 1


def clip_segments(x1, y1, x2, y2, L):
    """Vectorized Liang-Barsky clipping to [0, L]^2. Returns (xy (n,4), keep)."""
    x1, y1, x2, y2 = (np.asarray(a, float) for a in (x1, y1, x2, y2))
    dx, dy = x2 - x1, y2 - y1
    t0, t1 = np.zeros_like(x1), np.ones_like(x1)
    keep = np.ones(x1.shape, bool)
    for p, q in ((-dx, x1), (dx, L - x1), (-dy, y1), (dy, L - y1)):
        par = np.abs(p) < 1e-15
        keep &= ~(par & (q < 0))
        with np.errstate(divide='ignore', invalid='ignore'):
            r = q / p
        t0 = np.where(~par & (p < 0), np.maximum(t0, r), t0)
        t1 = np.where(~par & (p > 0), np.minimum(t1, r), t1)
    keep &= t0 < t1 - 1e-12
    xy = np.column_stack([x1 + t0 * dx, y1 + t0 * dy, x1 + t1 * dx, y1 + t1 * dy])
    return xy, keep


# ---------------------------------------------------------------------------
# Intersections (uniform grid binning + vectorized segment tests)
# ---------------------------------------------------------------------------

def find_intersections(xy, L, chunk=2_000_000):
    """Return (fi, fj, ti, tj, px, py) for all intersecting fracture pairs."""
    nf = len(xy)
    empty = (np.zeros(0, int),) * 2 + (np.zeros(0),) * 4
    if nf < 2:
        return empty
    lens = np.hypot(xy[:, 2] - xy[:, 0], xy[:, 3] - xy[:, 1])
    ncell = int(np.clip(L / max(np.median(lens), 1e-12), 1, 400))
    h = L / ncell
    xmin = np.minimum(xy[:, 0], xy[:, 2]); xmax = np.maximum(xy[:, 0], xy[:, 2])
    ymin = np.minimum(xy[:, 1], xy[:, 3]); ymax = np.maximum(xy[:, 1], xy[:, 3])
    ix0 = np.clip((xmin / h).astype(int), 0, ncell - 1); ix1 = np.clip((xmax / h).astype(int), 0, ncell - 1)
    iy0 = np.clip((ymin / h).astype(int), 0, ncell - 1); iy1 = np.clip((ymax / h).astype(int), 0, ncell - 1)
    nxk = ix1 - ix0 + 1
    cnt = nxk * (iy1 - iy0 + 1)
    fid = np.repeat(np.arange(nf), cnt)
    loc = np.arange(cnt.sum()) - np.repeat(np.cumsum(cnt) - cnt, cnt)
    cell = (ix0[fid] + loc % nxk[fid]) * ncell + (iy0[fid] + loc // nxk[fid])

    order = np.argsort(cell, kind='stable')
    cell, fid = cell[order], fid[order]
    starts = np.flatnonzero(np.r_[True, cell[1:] != cell[:-1]])
    sizes = np.diff(np.r_[starts, len(cell)])
    pa, pb = [], []
    for s, k in zip(starts[sizes > 1], sizes[sizes > 1]):
        iu, ju = np.triu_indices(k, 1)
        g = fid[s:s + k]
        pa.append(g[iu]); pb.append(g[ju])
    if not pa:
        return empty
    a = np.concatenate(pa); b = np.concatenate(pb)
    lo, hi = np.minimum(a, b), np.maximum(a, b)
    key = np.unique(lo.astype(np.int64) * nf + hi)
    I, J = key // nf, key % nf

    out = [[] for _ in range(6)]
    for s in range(0, len(I), chunk):
        i, j = I[s:s + chunk], J[s:s + chunk]
        p1, d1 = xy[i, :2], xy[i, 2:] - xy[i, :2]
        p3, d2 = xy[j, :2], xy[j, 2:] - xy[j, :2]
        cr = d1[:, 0] * d2[:, 1] - d1[:, 1] * d2[:, 0]
        dp = p3 - p1
        with np.errstate(divide='ignore', invalid='ignore'):
            t = (dp[:, 0] * d2[:, 1] - dp[:, 1] * d2[:, 0]) / cr
            u = (dp[:, 0] * d1[:, 1] - dp[:, 1] * d1[:, 0]) / cr
        ok = (np.abs(cr) > 1e-14) & (t >= 0) & (t <= 1) & (u >= 0) & (u <= 1)
        pt = p1[ok] + t[ok, None] * d1[ok]
        for lst, v in zip(out, (i[ok], j[ok], t[ok], u[ok], pt[:, 0], pt[:, 1])):
            lst.append(v)
    return tuple(np.concatenate(v) for v in out)


# ---------------------------------------------------------------------------
# Network graph
# ---------------------------------------------------------------------------

@dataclass
class Network:
    L: float
    fr: Fractures
    nodes: np.ndarray
    seg_i: np.ndarray
    seg_j: np.ndarray
    seg_len: np.ndarray
    seg_fid: np.ndarray
    seg_tmid: np.ndarray
    ent_key: np.ndarray     # sorted (2*fid + t) of every node on every fracture
    ent_node: np.ndarray
    side: dict
    wells: dict = field(default_factory=dict)      # name -> node id
    well_fid: dict = field(default_factory=dict)   # name -> fracture id

    @property
    def tangent(self):
        d = self.fr.xy[:, 2:] - self.fr.xy[:, :2]
        return d / np.hypot(d[:, 0], d[:, 1])[:, None]

    @property
    def normal(self):
        t = self.tangent
        return np.column_stack([-t[:, 1], t[:, 0]])

    @property
    def outer_nodes(self):
        return np.unique(np.concatenate(list(self.side.values())))

    def interp_nodes(self, fids, t, values):
        """Linear interpolation of nodal values along fractures at (fid, t)."""
        key = 2.0 * fids + t
        hi = np.clip(np.searchsorted(self.ent_key, key), 1, len(self.ent_key) - 1)
        lo = hi - 1
        kl, kh = self.ent_key[lo], self.ent_key[hi]
        w = np.where(kh > kl, (key - kl) / np.maximum(kh - kl, 1e-300), 0.0)
        v = values[self.ent_node[lo]] * (1 - w) + values[self.ent_node[hi]] * w
        return v


def build_network(fr: Fractures, wells=None, well_min_length=0.0, sealed_ok=False,
                  refine=None, prune=False):
    """
    Build the node/segment graph.

    wells : dict name -> (x, y) or (x, y, fid). Each well is inserted as a
            node at its orthogonal projection onto the nearest eligible
            fracture (length >= well_min_length; open unless sealed_ok).
    refine : max spacing [m] of extra nodes inserted along every fracture.
            Needed for transient flow (storage is lumped at nodes); None for
            steady-only or connectivity work.
    prune : drop fracture clusters that touch neither the outer boundary nor a
            well (they can never carry or store flow from the wells). The
            returned network's `fr` is the pruned set; net.kept maps to input ids.
    """
    if prune:
        tmp = build_network(fr, wells, well_min_length, sealed_ok, refine=None, prune=False)
        from scipy.sparse import coo_matrix
        from scipy.sparse.csgraph import connected_components
        n = len(tmp.nodes)
        lab = connected_components(coo_matrix((np.ones(len(tmp.seg_i)), (tmp.seg_i, tmp.seg_j)),
                                              shape=(n, n)), directed=False)[1]
        good = np.unique(lab[np.r_[tmp.outer_nodes, np.array(list(tmp.wells.values()), int)]])
        keep_f = np.zeros(len(fr), bool)
        keep_f[np.unique(tmp.seg_fid[np.isin(lab[tmp.seg_i], good)])] = True
        keep_f[list(tmp.well_fid.values())] = True
        remap = -np.ones(len(fr), int); remap[keep_f] = np.arange(keep_f.sum())
        w2 = {}
        for k, v in (wells or {}).items():
            w2[k] = (*v[:2], remap[tmp.well_fid[k]])        # pin to the same fracture
        net = build_network(fr.subset(keep_f), w2, well_min_length, True, refine, prune=False)
        net.kept = np.flatnonzero(keep_f)
        return net
    L, xy, nf = fr.L, fr.xy, len(fr)
    lens = fr.length
    fi, fj, ti, tj, px, py = find_intersections(xy, L)
    nI = len(fi)

    # wells
    wells = wells or {}
    w_names, w_fid, w_t = [], [], []
    eligible = lens >= well_min_length
    if not sealed_ok:
        eligible &= ~fr.sealed
    for name, spec in wells.items():
        if len(spec) == 3:
            f = int(spec[2])
            P = np.array(spec[:2], float)
            d = xy[f, 2:] - xy[f, :2]
            t = np.clip(np.dot(P - xy[f, :2], d) / np.dot(d, d), 1e-6, 1 - 1e-6)
        else:
            P = np.array(spec, float)
            d = xy[:, 2:] - xy[:, :2]
            t = np.clip(np.einsum('ij,ij->i', P - xy[:, :2], d) / np.einsum('ij,ij->i', d, d), 1e-6, 1 - 1e-6)
            dist = np.hypot(*(xy[:, :2] + t[:, None] * d - P).T)
            dist[~eligible] = np.inf
            f = int(np.argmin(dist))
            t = t[f]
        w_names.append(name); w_fid.append(f); w_t.append(float(t))
    nW = len(w_names)

    # nodes: 2 per fracture end, then intersections, then wells
    node_xy = np.vstack([xy[:, :2], xy[:, 2:], np.column_stack([px, py])] +
                        ([np.array([xy[f, :2] + t * (xy[f, 2:] - xy[f, :2])
                                    for f, t in zip(w_fid, w_t)])] if nW else []))
    end0, end1 = np.arange(nf), nf + np.arange(nf)
    inode = 2 * nf + np.arange(nI)
    wnode = 2 * nf + nI + np.arange(nW)

    # refinement nodes
    if refine:
        cnt = np.maximum(np.ceil(lens / refine).astype(int) - 1, 0)
        r_fid = np.repeat(np.arange(nf), cnt)
        kk = np.arange(cnt.sum()) - np.repeat(np.cumsum(cnt) - cnt, cnt)
        r_t = (kk + 1) / (cnt[r_fid] + 1)
    else:
        r_fid, r_t = np.zeros(0, int), np.zeros(0)
    rnode = 2 * nf + nI + nW + np.arange(len(r_fid))
    node_xy = np.vstack([node_xy, xy[r_fid, :2] + r_t[:, None] * (xy[r_fid, 2:] - xy[r_fid, :2])])

    e_fid = np.concatenate([np.arange(nf), np.arange(nf), fi, fj, np.array(w_fid, int), r_fid])
    e_t = np.concatenate([np.zeros(nf), np.ones(nf), ti, tj, np.array(w_t), r_t])
    e_node = np.concatenate([end0, end1, inode, inode, wnode, rnode])
    order = np.lexsort((e_t, e_fid))
    e_fid, e_t, e_node = e_fid[order], e_t[order], e_node[order]

    same = e_fid[1:] == e_fid[:-1]
    seg_i, seg_j = e_node[:-1][same], e_node[1:][same]
    seg_fid = e_fid[:-1][same]
    seg_len = np.maximum((e_t[1:] - e_t[:-1])[same] * lens[seg_fid], 1e-9 * L)
    seg_tmid = 0.5 * (e_t[1:] + e_t[:-1])[same]

    tol = 1e-9 * L
    x, y = node_xy[:, 0], node_xy[:, 1]
    endpts = np.r_[end0, end1]
    side = {
        'left': endpts[np.abs(x[endpts]) < tol],
        'right': endpts[np.abs(x[endpts] - L) < tol],
        'bottom': endpts[np.abs(y[endpts]) < tol],
        'top': endpts[np.abs(y[endpts] - L) < tol],
    }
    return Network(L, fr, node_xy, seg_i, seg_j, seg_len, seg_fid, seg_tmid,
                   2.0 * e_fid + e_t, e_node, side,
                   dict(zip(w_names, wnode.tolist())), dict(zip(w_names, w_fid)))
