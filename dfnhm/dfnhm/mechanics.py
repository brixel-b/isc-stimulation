"""
Mechanics: stress resolution, Barton-Bandis normal behaviour (aperture and
tangent compliance -> storativity), and Coulomb slip either for isolated
cracks (fast) or with elastic stress interaction through 2D constant
displacement-discontinuity elements (Crouch & Starfield, 1983).

Sign conventions
----------------
* User-facing stresses and pore pressure: compression positive [Pa].
* Inside the DDM: tension positive (Crouch & Starfield), converted at the
  interface. Element frame: x' along the fracture tangent t, y' along the
  normal n = rot90(t). Shear displacement discontinuity Ds = u-(x') - u+(x').
"""
from dataclasses import dataclass
import numpy as np


@dataclass
class Stress2D:
    sxx: float
    syy: float
    sxy: float = 0.0

    @classmethod
    def from_principal(cls, s1, s3, s1_azimuth_deg):
        t = np.deg2rad(s1_azimuth_deg)
        c, s = np.cos(t), np.sin(t)
        return cls(s1 * c**2 + s3 * s**2, s1 * s**2 + s3 * c**2, (s1 - s3) * c * s)

    def resolve(self, t, n):
        """Normal stress (compression +) and signed shear t.sigma.n on planes."""
        tx = self.sxx * n[:, 0] + self.sxy * n[:, 1]
        ty = self.sxy * n[:, 0] + self.syy * n[:, 1]
        return tx * n[:, 0] + ty * n[:, 1], tx * t[:, 0] + ty * t[:, 1]


def _vec(trend, plunge):
    """Unit vector (N, E, Down) from trend/plunge in degrees (vectorized)."""
    t, p = np.radians(trend), np.radians(plunge)
    return np.stack([np.cos(p) * np.cos(t), np.cos(p) * np.sin(t), np.sin(p)], axis=-1)


def tensor_from_principal(mags, orients):
    """3x3 tensor (N, E, Down; compression +) from principal magnitudes and (trend, plunge)."""
    V = np.array([_vec(*o) for o in orients]).T
    U, _, Wt = np.linalg.svd(V)
    V = U @ Wt                      # nearest orthonormal frame
    return V @ np.diag(mags) @ V.T


def set_sigma3(S, s3):
    """Same principal directions, minimum principal stress replaced by s3."""
    w, V = np.linalg.eigh(S)
    w = w.copy(); w[0] = s3
    return V @ np.diag(w) @ V.T


class StressField3D:
    """
    3D total stress (compression +) varying in the horizontal model section
    (x = East, y = North): far-field tensor blended towards zone-specific
    near-field tensors with distance d to the nearest fault core,
        sigma(x) = far + exp(-d / decay) * (near[zone] - far).
    Fractures are resolved in 3D using their trace (strike), dip and dip side,
    so sigma_n and |tau| are those of the dipping plane. The signed shear
    returned for the 2D slip models is |tau| (shear='total', i.e. all shear
    drives in-plane strike-slip) or the strike-parallel component ('strike').
    """

    def __init__(self, far, near=None, cores=None, decay=5.0, shear='total'):
        self.far = np.asarray(far, float)
        self.near = near or {}
        self.cores = cores or []      # list of (x1, y1, x2, y2, label)
        self.decay, self.shear = decay, shear

    def labels(self, P):
        """Zone label of the nearest core for each point (None if no cores)."""
        P = np.atleast_2d(P)
        d = np.full((len(P), len(self.cores)), np.inf)
        for k, (x1, y1, x2, y2, lab) in enumerate(self.cores):
            a, b = np.array([x1, y1]), np.array([x2, y2])
            t = np.clip(((P - a) @ (b - a)) / np.dot(b - a, b - a), 0, 1)
            d[:, k] = np.hypot(*(a + t[:, None] * (b - a) - P).T)
        return np.array([self.cores[k][4] for k in np.argmin(d, axis=1)])

    def tensors(self, P):
        P = np.atleast_2d(P)
        S = np.broadcast_to(self.far, (len(P), 3, 3)).copy()
        if not self.cores:
            return S
        d = np.full((len(P), len(self.cores)), np.inf)
        for k, (x1, y1, x2, y2, lab) in enumerate(self.cores):
            a, b = np.array([x1, y1]), np.array([x2, y2])
            t = np.clip(((P - a) @ (b - a)) / np.dot(b - a, b - a), 0, 1)
            d[:, k] = np.hypot(*(a + t[:, None] * (b - a) - P).T)
        k = np.argmin(d, axis=1)
        w = np.exp(-d[np.arange(len(P)), k] / self.decay)
        for kk, (*_, lab) in enumerate(self.cores):
            m = k == kk
            if m.any() and lab in self.near:
                S[m] += w[m, None, None] * (self.near[lab] - self.far)
        return S

    def resolve_planes(self, P, t2, dip, side):
        t2 = np.atleast_2d(t2)
        S = self.tensors(P)
        tE, tN = t2[:, 0], t2[:, 1]
        strike = np.degrees(np.arctan2(tE, tN))
        ddir = strike + 90.0 * np.asarray(side)
        n3 = _vec(ddir + 180.0, 90.0 - np.asarray(dip))
        n2NE = np.column_stack([tE, -tN])                      # 2D normal rot90(t) in (N, E)
        flip = np.sign(np.einsum('ij,ij->i', n3[:, :2], n2NE))
        flip[flip == 0] = 1.0
        n3 *= flip[:, None]
        s3 = np.column_stack([tN, tE, np.zeros_like(tN)])
        T = np.einsum('nij,nj->ni', S, n3)
        sn = np.einsum('ni,ni->n', T, n3)
        tv = T - sn[:, None] * n3
        ts = np.einsum('ni,ni->n', tv, s3)
        tau = np.sign(ts) * np.linalg.norm(tv, axis=1) if self.shear == 'total' else ts
        return sn, tau


def resolve(stress, P, t2, dip=None, side=None):
    """sigma_n (compression +) and signed shear t.sigma.n on fracture planes."""
    t2 = np.atleast_2d(t2)
    if isinstance(stress, StressField3D):
        n = len(t2)
        dip = np.full(n, 90.0) if dip is None else dip
        side = np.ones(n) if side is None else side
        return stress.resolve_planes(P, t2, dip, side)
    return stress.resolve(t2, np.column_stack([-t2[:, 1], t2[:, 0]]))


def dd_influence(cr, tr, nr, ar, cs, ts, ns, as_, G, nu, h=np.inf):
    """
    Plane-strain constant shear-DD influence (Crouch & Starfield), with optional
    Olson height correction: shear and normal stress change (tension +) on
    receivers (centres cr, tangent tr, normal nr, half-length ar for the
    singularity cap) per unit shear DD on sources (cs, ts, ns, half-lengths as_).
    """
    k = 1.0 / (4 * np.pi * (1 - nu))
    d = cr[:, None, :] - cs[None, :, :]
    tj, nj = ts[None, :, :], ns[None, :, :]
    X = np.sum(d * tj, axis=2); Y = np.sum(d * nj, axis=2)
    a = as_[None, :]
    eps = (0.1 * np.minimum(ar[:, None], as_[None, :])) ** 2
    r1 = np.maximum((X - a) ** 2 + Y ** 2, eps); r2 = np.maximum((X + a) ** 2 + Y ** 2, eps)
    fyy = -k * ((X - a) / r1 - (X + a) / r2)
    fxy = k * (Y / r1 - Y / r2)
    fxyy = k * (((X - a) ** 2 - Y ** 2) / r1**2 - ((X + a) ** 2 - Y ** 2) / r2**2)
    fyyy = 2 * Y * k * ((X - a) / r1**2 - (X + a) / r2**2)
    sxx = 2 * G * (2 * fxy + Y * fxyy); syy = 2 * G * (-Y * fxyy); sxy = 2 * G * (fyy + Y * fyyy)
    ti, ni = tr[:, None, :], nr[:, None, :]
    it_jt = np.sum(ti * tj, 2); it_jn = np.sum(ti * nj, 2)
    in_jt = np.sum(ni * tj, 2); in_jn = np.sum(ni * nj, 2)
    Css = sxx * it_jt * in_jt + syy * it_jn * in_jn + sxy * (it_jt * in_jn + it_jn * in_jt)
    Cns = sxx * in_jt**2 + syy * in_jn**2 + 2 * sxy * in_jt * in_jn
    if np.isfinite(h):
        dd = np.hypot(d[..., 0], d[..., 1])
        Gf = 1 - dd**2.3 / (dd**2 + h**2) ** 1.15
        Css *= Gf; Cns *= Gf
    return Css, Cns


class SegmentStressTransfer:
    """
    One-way elastic stress transfer for interaction='local': every slipping flow
    segment is a constant shear-DD source (slip sign relieves its own shear);
    returns compression-positive normal-stress change and signed shear change
    on all segments. Influence columns are computed lazily (only for segments
    that have slipped) and cached in float32.
    """

    def __init__(self, net, mech, chunk=400, cap=5e6):
        self.c = 0.5 * (net.nodes[net.seg_i] + net.nodes[net.seg_j])
        self.t = net.tangent[net.seg_fid]; self.n = net.normal[net.seg_fid]
        self.a = np.maximum(0.5 * net.seg_len, 1e-3)
        self.mech, self.chunk, self.cap = mech, chunk, cap
        N = len(self.a)
        self.Pn = np.zeros((N, N), np.float32); self.Ps = np.zeros((N, N), np.float32)
        self.done = np.zeros(N, bool)

    def _ensure(self, js):
        need = js[~self.done[js]]
        for s in range(0, len(need), self.chunk):
            j = need[s:s + self.chunk]
            Css, Cns = dd_influence(self.c, self.t, self.n, self.a, self.c[j], self.t[j], self.n[j],
                                    self.a[j], self.mech.G, self.mech.nu, self.mech.height)
            self.Pn[:, j] = -Cns; self.Ps[:, j] = -Css
            self.done[j] = True

    def changes(self, u_seg, tau_seg):
        act = np.flatnonzero(u_seg > 0)
        if act.size == 0:
            return 0.0, 0.0
        self._ensure(act)
        Ds = np.sign(tau_seg[act]) * u_seg[act]
        # near-field singularities at intersections: cap the transferred stress change
        dsn = np.clip(np.nan_to_num(self.Pn[:, act] @ Ds), -self.cap, self.cap)
        dtau = np.clip(np.nan_to_num(self.Ps[:, act] @ Ds), -self.cap, self.cap)
        return dsn, dtau


def eff_half_len(a, h):
    """Effective half-length for slip/opening of a blade crack of height h (calibrated vs Olson DDM)."""
    if not np.isfinite(h):
        return a
    return (np.asarray(a, float)**-3.0 + (1.3 * h)**-3.0) ** (-1 / 3)


def bb_invert(b_insitu, s_eff, mech):
    """Zero-stress aperture b0 such that Barton-Bandis gives b_insitu at effective stress s_eff."""
    s = np.maximum(s_eff, 0.0)
    K, f = mech.Kni, mech.Vm_frac
    A = f * K
    B = (1 - f) * s - f * K * b_insitu
    C = -b_insitu * s
    return (-B + np.sqrt(B**2 - 4 * A * C)) / (2 * A)


@dataclass
class FractureMechanics:
    Kni: float = 20e9            # initial normal stiffness [Pa/m]
    Vm_frac: float = 0.9         # maximum closure / b0
    friction: float = 0.6
    cohesion: float = 0.0        # open fractures [Pa]
    cohesion_sealed: float = 0.0 # sealed (cemented) fractures [Pa]
    dilation_deg: float = 5.0
    slip_sat: float = np.inf     # dilation saturates beyond this slip [m]
    G: float = 20e9
    nu: float = 0.25
    jacking: bool = True         # elastic opening when p > sigma_n
    height: float = np.inf       # out-of-plane fracture height [m] (finite-height correction)
    db_max: float = np.inf       # maximum shear-induced aperture increase (asperity height) [m]


def barton_bandis(b0, s_eff, mech, half_len=None):
    """
    Returns aperture and tangent normal compliance 1/Kn [m/Pa].
        dv = Vm s / (Kni Vm + s),   Kn = Kni / (1 - dv/Vm)^2      (s_eff >= 0)
    Hydraulic jacking (p > sigma_n, s_eff < 0): elastic opening of a
    pressurized plane-strain crack of half-length a, mean opening
        db = pi (1 - nu) |s_eff| a / (2 G)   ->  K_jack = 2G / (pi (1-nu) a)
    (reversible). If half_len is None or mech.jacking is False, b is capped at b0.
    """
    s = np.maximum(s_eff, 0.0)
    Vm = mech.Vm_frac * b0
    dv = Vm * s / (mech.Kni * Vm + s)
    comp = (1 - dv / Vm) ** 2 / mech.Kni
    b = b0 - dv
    if half_len is not None and mech.jacking:
        neg = s_eff < 0
        kj = 2 * mech.G / (np.pi * (1 - mech.nu) * half_len)
        b = np.where(neg, b0 + (-s_eff) / kj, b)
        comp = np.where(neg, 1.0 / kj, comp)
    return b, comp


def isolated_slip(half_len, sn, tau, p, cohesion, mech):
    """
    Mean slip of an isolated plane-strain mode-II crack under Coulomb stress drop.
    With a finite height h, slip is controlled by the smaller dimension;
    effective half-length a_eff = (a^-3 + (1.3 h)^-3)^(-1/3), calibrated
    against the Olson-corrected DDM for a single crack (h = 5-50 m, +-15 %).
    """
    s_eff = np.maximum(sn - p, 0.0)
    dtau = np.maximum(np.abs(tau) - (cohesion + mech.friction * s_eff), 0.0)
    a = eff_half_len(half_len, mech.height)
    return np.pi * (1 - mech.nu) * dtau * a / (2 * mech.G), dtau > 0


# ---------------------------------------------------------------------------
# Displacement discontinuity method
# ---------------------------------------------------------------------------

class DDM:
    """
    Constant shear-DD elements on a subset of fractures (the 'candidates').

    Parameters
    ----------
    net        : geometry.Network
    stress     : Stress2D (far field)
    mech       : FractureMechanics
    fids       : fracture ids to discretize
    h          : target element length [m]
    max_per_frac : cap on elements per fracture
    """

    def __init__(self, net, stress, mech, fids, h, max_per_frac=60):
        self.mech = mech
        fids = np.asarray(fids, int)
        lens = net.fr.length[fids]
        n_el = np.clip(np.round(lens / h).astype(int), 1, max_per_frac)
        self.el_fid = np.repeat(fids, n_el)
        k = np.arange(n_el.sum()) - np.repeat(np.cumsum(n_el) - n_el, n_el)
        ne = np.repeat(n_el, n_el)
        self.t0, self.t1 = k / ne, (k + 1) / ne
        self.tc = 0.5 * (self.t0 + self.t1)
        xy = net.fr.xy[self.el_fid]
        self.c = xy[:, :2] + self.tc[:, None] * (xy[:, 2:] - xy[:, :2])
        self.a = 0.5 * net.fr.length[self.el_fid] / ne
        self.t = net.tangent[self.el_fid]
        self.n = net.normal[self.el_fid]
        self.N = len(self.el_fid)
        coh_def = np.where(net.fr.sealed, mech.cohesion_sealed, mech.cohesion)
        coh_f = np.where(np.isnan(net.fr.cohesion), coh_def, net.fr.cohesion)
        self.coh = coh_f[self.el_fid]

        sn0, tau0 = resolve(stress, self.c, self.t, net.fr.dip[self.el_fid], net.fr.dip_side[self.el_fid])
        self.sn0 = sn0                    # compression +
        self.tau0 = -tau0                 # tension-positive signed shear
        self.Css, self.Cns = self._influence()
        self.diag_sign = np.sign(np.diag(self.Css))
        self.key_lo = 2.0 * self.el_fid + self.t0     # sorted by construction

    def _influence(self, cr=None, tr=None, nr=None, ar=None):
        """Shear- and normal-stress change (tension +) on receivers (centres cr, frame tr/nr)
        per unit shear DD on every source element. Defaults: receivers = elements."""
        if cr is None:
            cr, tr, nr, ar = self.c, self.t, self.n, self.a
        G, nu = self.mech.G, self.mech.nu
        k = 1.0 / (4 * np.pi * (1 - nu))
        d = cr[:, None, :] - self.c[None, :, :]               # receiver i, source j
        tj, nj = self.t[None, :, :], self.n[None, :, :]
        X = np.sum(d * tj, axis=2)
        Y = np.sum(d * nj, axis=2)
        a = self.a[None, :]
        eps = (0.1 * np.minimum(ar[:, None], self.a[None, :])) ** 2
        r1 = np.maximum((X - a) ** 2 + Y ** 2, eps)
        r2 = np.maximum((X + a) ** 2 + Y ** 2, eps)
        fxx = k * ((X - a) / r1 - (X + a) / r2)
        fyy = -fxx
        fxy = k * (Y / r1 - Y / r2)
        fxyy = k * (((X - a) ** 2 - Y ** 2) / r1**2 - ((X + a) ** 2 - Y ** 2) / r2**2)
        fyyy = 2 * Y * k * ((X - a) / r1**2 - (X + a) / r2**2)
        del r1, r2, fxx
        sxx = 2 * G * (2 * fxy + Y * fxyy)       # stresses in source frame, unit Ds
        syy = 2 * G * (-Y * fxyy)
        sxy = 2 * G * (fyy + Y * fyyy)
        del fxy, fxyy, fyyy, fyy, X, Y
        ti, ni = tr[:, None, :], nr[:, None, :]
        it_jt = np.sum(ti * tj, 2); it_jn = np.sum(ti * nj, 2)
        in_jt = np.sum(ni * tj, 2); in_jn = np.sum(ni * nj, 2)
        Css = sxx * it_jt * in_jt + syy * it_jn * in_jn + sxy * (it_jt * in_jn + it_jn * in_jt)
        Cns = sxx * in_jt**2 + syy * in_jn**2 + 2 * sxy * in_jt * in_jn   # tension +
        h = self.mech.height
        if np.isfinite(h):
            # Olson (2004) 3D height correction of 2D DD influence coefficients:
            # G_ij = 1 - d^beta / (d^2 + (h/alpha)^2)^(beta/2), alpha = 1, beta = 2.3
            dd = np.hypot(d[..., 0], d[..., 1])
            Gf = 1 - dd**2.3 / (dd**2 + h**2) ** 1.15
            Css *= Gf
            Cns *= Gf
        return Css, Cns

    def segment_influence(self, net):
        """Influence matrices from elements onto every flow segment (midpoint, own plane).
        Stored as compression-positive changes per unit Ds: dsigma_n = Pn @ Ds,
        dtau (signed, t.sigma.n convention) = Ps @ Ds."""
        mid = 0.5 * (net.nodes[net.seg_i] + net.nodes[net.seg_j])
        t = net.tangent[net.seg_fid]; n = net.normal[net.seg_fid]
        a = np.maximum(0.5 * net.seg_len, 1e-3)
        Css, Cns = self._influence(mid, t, n, a)
        self.Pn, self.Ps = -Cns, -Css
        return self.Pn, self.Ps

    def element_segments(self, net):
        """Index of the flow segment containing each element centre."""
        key_s = 2.0 * net.seg_fid + net.seg_tmid
        key_e = 2.0 * self.el_fid + self.tc
        j = np.clip(np.searchsorted(key_s, key_e), 1, len(key_s) - 1)
        pick = np.where(np.abs(key_s[j] - key_e) < np.abs(key_s[j - 1] - key_e), j, j - 1)
        self.el_seg = pick
        return pick

    def element_of(self, fids, t):
        """Element index containing (fid, t), or -1 if that fracture has no elements."""
        key = 2.0 * fids + t
        idx = np.searchsorted(self.key_lo, key, side='right') - 1
        idx = np.clip(idx, 0, self.N - 1)
        ok = (self.el_fid[idx] == fids)
        return np.where(ok, idx, -1)

    def solve(self, p, Ds_hist, max_iter=100, tol=1.0, coh=None, warm=True):
        """
        Quasi-static Coulomb active-set solve.

        p       : pore pressure at element centres [Pa]
        Ds_hist : DD from previous committed state (irreversible, 'stuck' value)
        tol     : stress tolerance [Pa]
        Returns Ds, sliding mask, Coulomb excess.
        """
        mu = self.mech.friction
        coh_save = self.coh
        if coh is not None:
            self.coh = coh
        Ds = Ds_hist.copy()
        S = np.zeros(self.N, bool)
        sgn = np.zeros(self.N)

        def sliding_solve(S, sgn, Ds):
            """Solve the sliding set with the friction branch taken from the CURRENT effective normal stress
            (audit fix, 4 Dec 2026: previously from sn0 - p); re-assemble until the contact flags are stable."""
            idx, fr_ = np.flatnonzero(S), np.flatnonzero(~S)
            if idx.size == 0:
                return Ds
            contact = (self.sn0 - self.Cns @ Ds - p)[idx] > 0
            for _ in range(20):
                mrow = np.where(contact, mu, 0.0) * sgn[idx]
                M = self.Css[np.ix_(idx, idx)] + mrow[:, None] * self.Cns[np.ix_(idx, idx)]
                rhs = sgn[idx] * (self.coh[idx] + np.where(contact, mu * (self.sn0[idx] - p[idx]), 0.0)) - self.tau0[idx]
                if fr_.size:
                    rhs -= (self.Css[np.ix_(idx, fr_)] + mrow[:, None] * self.Cns[np.ix_(idx, fr_)]) @ Ds[fr_]
                Dn = Ds.copy(); Dn[idx] = np.linalg.solve(M, rhs)
                c_new = (self.sn0 - self.Cns @ Dn - p)[idx] > 0
                if np.array_equal(c_new, contact):
                    return Dn
                contact = c_new
            self._branch_flip = True
            return Dn

        self._branch_flip = False
        if warm and getattr(self, '_S_prev', None) is not None:
            # warm start from the previous sliding set (re-validated below)
            S, sgn = self._S_prev.copy(), self._sgn_prev.copy()
            idx = np.flatnonzero(S)
            if idx.size:
                Ds = sliding_solve(S, sgn, Ds)
                inc = (Ds[idx] - Ds_hist[idx]) * (-sgn[idx] * self.diag_sign[idx])
                bad = inc < -1e-15
                Ds[idx[bad]] = Ds_hist[idx[bad]]
                S[idx[bad]] = False
        converged, it = False, 0
        for it in range(1, max_iter + 1):
            tau = self.tau0 + self.Css @ Ds
            sn = self.sn0 - self.Cns @ Ds
            strength = self.coh + mu * np.maximum(sn - p, 0.0)
            over = (np.abs(tau) > strength + tol) & ~S
            if not over.any():
                converged = True
                break
            S |= over
            sgn[over] = np.sign(tau[over])
            changed = True
            while changed:
                idx = np.flatnonzero(S)
                if idx.size == 0:
                    break
                Ds = sliding_solve(S, sgn, Ds)
                # slip must relieve shear: increment opposite to sgn * diag sign
                inc = (Ds[idx] - Ds_hist[idx]) * (-sgn[idx] * self.diag_sign[idx])
                bad = inc < -1e-15
                changed = bad.any()
                if changed:
                    Ds[idx[bad]] = Ds_hist[idx[bad]]
                    S[idx[bad]] = False
        tau = self.tau0 + self.Css @ Ds
        sn = self.sn0 - self.Cns @ Ds
        excess = np.abs(tau) - (self.coh + mu * np.maximum(sn - p, 0.0))
        self.coh = coh_save
        self._S_prev, self._sgn_prev = S.copy(), sgn.copy()
        stick_max = float(excess[~S].max()) if (~S).any() else -np.inf
        slide_res = float(np.abs(excess[S]).max()) if S.any() else 0.0
        self.last_info = dict(converged=converged and stick_max <= tol and slide_res <= tol and not self._branch_flip,
                              iterations=it, n_sliding=int(S.sum()), max_excess_sticking=stick_max,
                              max_residual_sliding=slide_res, branch_unstable=self._branch_flip)
        if not self.last_info['converged']:
            import warnings
            warnings.warn(f"DDM.solve not converged: {self.last_info}")
        return Ds, S, excess
