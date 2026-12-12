"""
Coupled hydromechanical model on a 2D DFN and the 'experiments' you run on it:

  HMModel            constitutive state (apertures, storativity, slip history)
  simulate()         transient (or steady) injection, pressure- or rate-controlled,
                     with Picard HM coupling at every time step
  crosshole_test()   low-rate constant-rate test on frozen ambient apertures
  local_T()          near-well transmissivity (pulse-test analogue)
  ambient_state()    apertures/storativity back at p0 (elastic part recovered,
                     shear dilation retained) -> 'post-stimulation' network
"""
import warnings
import numpy as np

from .mechanics import (FractureMechanics, barton_bandis, isolated_slip, DDM, resolve,
                        eff_half_len, SegmentStressTransfer)
from .flow import Fluid, solve, nodal_sum


class HMModel:
    """
    Parameters
    ----------
    net          : geometry.Network
    stress       : mechanics.Stress2D or StressField3D (total, compression +)
    mech, fluid  : parameter dataclasses
    p0           : ambient pore pressure [Pa]
    interaction  : 'none'  isolated cracks, one slip value per fracture (fastest)
                   'local' isolated slip PATCHES: contiguous over-stressed segments
                           of a fracture slip with the patch length (height-capped);
                           local in space, no elastic interaction (fast)
                   'ddm'   elastic interaction (Crouch-Starfield DD elements)
    ddm_*        : DDM options (element size, region, candidate selection, size cap)
    slip_pressure: 'mean' | 'max'  ('none' only) fracture-mean or maximum pressure
    breakdown    : sealed / cohesive segments break (permanently) when
                   p >= sigma_n + T0 (tensile/jacking breakdown) or when Coulomb with
                   their cohesion is exceeded; they then take the latent aperture
                   b_latent, zero cohesion and zero tensile strength
    """

    def __init__(self, net, stress, mech=None, fluid=None, p0=0.0,
                 interaction='none', ddm_h=1.0, ddm_center=None, ddm_radius=np.inf,
                 ddm_dp_max=None, ddm_margin=2e6, max_elements=4000,
                 slip_pressure='mean', breakdown=True, stress_transfer=True, verbose=True):
        self.net, self.stress, self.p0 = net, stress, p0
        self.mech = mech or FractureMechanics()
        self.fluid = fluid or Fluid()
        self.interaction = interaction
        self.slip_pressure = slip_pressure
        self.breakdown = breakdown
        fr = net.fr
        fid = net.seg_fid
        self.half_len = 0.5 * fr.length
        self.a_eff = eff_half_len(self.half_len, self.mech.height)
        mid_f = 0.5 * (fr.xy[:, :2] + fr.xy[:, 2:])
        self.sn_f, self.tau_f = resolve(stress, mid_f, net.tangent, fr.dip, fr.dip_side)
        mid_s = 0.5 * (net.nodes[net.seg_i] + net.nodes[net.seg_j])
        self.sn_seg, self.tau_seg = resolve(stress, mid_s, net.tangent[fid], fr.dip[fid], fr.dip_side[fid])
        ov = getattr(net, 'seg_sn_override', None)
        if ov is not None:          # locally calibrated opening stress (e.g. measured jacking pressure)
            self.sn_seg = self.sn_seg.copy(); self.sn_seg[ov[0]] = ov[1]
        coh_def = np.where(fr.sealed, self.mech.cohesion_sealed, self.mech.cohesion)
        self.coh_f = np.where(np.isnan(fr.cohesion), coh_def, fr.cohesion)
        # segment-level properties; a network may override them (e.g. patchy fault cores)
        self.b0_seg_in = getattr(net, 'seg_b0', fr.b0[fid])
        self.blat_seg = getattr(net, 'seg_b_latent', fr.b_latent[fid])
        sealed_seg = getattr(net, 'seg_sealed', fr.sealed[fid])
        self.coh_seg0 = getattr(net, 'seg_cohesion', self.coh_f[fid])
        self.T0_seg0 = getattr(net, 'seg_T0', fr.T0[fid])
        self.weak = sealed_seg | (self.coh_seg0 > 0) | (self.T0_seg0 > 0)
        self.broken = np.zeros(len(fid), bool)
        self._latch = None
        self.tan_psi = np.tan(np.deg2rad(self.mech.dilation_deg))
        self._w = np.bincount(fid, net.seg_len, len(fr))

        if interaction == 'ddm':
            dpm = ddm_dp_max if ddm_dp_max is not None else 0.5 * (self.sn_f.max() - p0)
            ex = np.abs(self.tau_f) - (self.coh_f + self.mech.friction *
                                       np.maximum(self.sn_f - p0 - dpm, 0))
            cand = ex > -ddm_margin
            if ddm_center is not None and np.isfinite(ddm_radius):
                cand &= _seg_point_dist(fr.xy, np.asarray(ddm_center)) <= ddm_radius
            fids = np.flatnonzero(cand)
            h = ddm_h
            n_el = lambda hh: np.clip(np.round(fr.length[fids] / hh), 1, 60).sum()
            while n_el(h) > max_elements:
                h *= 1.25
            if h > ddm_h:
                warnings.warn(f"DDM element size increased to {h:.2f} m to stay below "
                              f"{max_elements} elements; restrict ddm_radius instead.")
            self.ddm = DDM(net, stress, self.mech, fids, h)
            self.seg_el = self.ddm.element_of(fid, net.seg_tmid)
            self.ddm.element_segments(net)
            self.stress_transfer = stress_transfer
            if stress_transfer:
                self.ddm.segment_influence(net)
            self.slip_state = np.zeros(self.ddm.N)
            if verbose:
                print(f"DDM: {len(fids)} candidate fractures, {self.ddm.N} elements (h = {h:.2f} m)")
        elif interaction == 'none':
            self.ddm = None
            self.slip_state = np.zeros(len(fr))
        elif interaction == 'local':
            self.ddm = None
            self.slip_state = np.zeros(len(fid))
            self.stress_transfer = stress_transfer
            self._transfer = SegmentStressTransfer(net, self.mech) if stress_transfer else None
            self._u_prev = np.zeros(len(fid))
            # run bookkeeping: segments are ordered by (fracture, position)
            self._newfrac = np.r_[True, fid[1:] != fid[:-1]]
        else:
            raise ValueError(interaction)

        # pre-existing equilibrium at ambient pressure = reference state: apertures are
        # given at ambient conditions, so slip/dilation/stress change count from here
        self.constitutive(np.full(len(net.nodes), p0), commit=True)
        self.initial_slip_state = self.slip_state.copy()
        self.initial_broken = self.broken.copy()

    # ------------------------------------------------------------------
    def begin_step(self):
        """Start of a time step: breakdown and slip become monotone across Picard
        iterates of this step (they are irreversible anyway), which removes the
        on/off oscillation of these discrete switches."""
        self._latch = (self.broken.copy(), self.slip_state.copy())

    def seg_pressure(self, p):
        p = np.where(np.isnan(p), self.p0, p)
        return 0.5 * (p[self.net.seg_i] + p[self.net.seg_j]), p

    def _patch_slip(self, excess):
        """Mean slip of contiguous over-stressed patches (interaction='local')."""
        net, mech = self.net, self.mech
        on = excess > 0
        if not on.any():
            return np.zeros_like(excess), 0
        start = on & (self._newfrac | ~np.r_[False, on[:-1]])
        rid = np.cumsum(start) - 1
        rid = np.where(on, rid, -1)
        nr = start.sum()
        r = rid[on]
        Lr = np.bincount(r, net.seg_len[on], nr)
        Dr = np.bincount(r, net.seg_len[on] * excess[on], nr) / Lr
        a = eff_half_len(0.5 * Lr, mech.height)
        ur = np.pi * (1 - mech.nu) * Dr * a / (2 * mech.G)
        u = np.zeros_like(excess)
        u[on] = ur[r]
        return u, int(nr)

    def constitutive(self, p, commit=False):
        """Apertures b_seg, storage s_seg [m/Pa] and slip for nodal pressures p."""
        net, mech = self.net, self.mech
        fid = net.seg_fid
        p_seg, p_node = self.seg_pressure(p)
        broken = self.broken if self._latch is None else self._latch[0]
        dsn = 0.0; dtau = 0.0
        if self.interaction == 'ddm':
            d = self.ddm
            p_el = net.interp_nodes(d.el_fid, d.tc, p_node)
            coh_el = np.where(broken[d.el_seg], 0.0, self.coh_seg0[d.el_seg])
            Ds, S_act, _ = d.solve(p_el, self.slip_state, coh=coh_el)
            if self.stress_transfer:
                dsn = d.Pn @ Ds - d.Pn @ self.initial_slip_state if hasattr(self, 'initial_slip_state') else d.Pn @ Ds
                dtau = d.Ps @ Ds - d.Ps @ self.initial_slip_state if hasattr(self, 'initial_slip_state') else d.Ps @ Ds
        if self.interaction == 'local' and getattr(self, '_transfer', None) is not None:
            # one-way transfer from the slip of the previous Picard iterate (lagged, converges with Picard)
            dsn, dtau = self._transfer.changes(self._u_prev, self.tau_seg)
        s_eff = self.sn_seg + dsn - p_seg
        tau_eff = self.tau_seg + dtau

        # breakdown of sealed / cohesive segments (trial; committed with the step)
        if self.breakdown:
            coh = np.where(broken, 0.0, self.coh_seg0)
            T0 = np.where(broken, 0.0, self.T0_seg0)
            fail = self.weak & ~broken & ((-s_eff >= T0) |
                    (np.abs(tau_eff) >= coh + mech.friction * np.maximum(s_eff, 0)))
            broken = broken | fail
        b0 = np.where(broken, self.blat_seg, self.b0_seg_in)
        coh_seg = np.where(broken, 0.0, self.coh_seg0)
        b_n, comp = barton_bandis(b0, s_eff, mech, self.a_eff[fid])

        if self.interaction == 'none':
            if self.slip_pressure == 'max':
                pf = np.full(len(self._w), self.p0)
                np.maximum.at(pf, fid, p_seg)
            else:
                pf = np.bincount(fid, net.seg_len * p_seg, len(self._w)) / np.maximum(self._w, 1e-300)
            any_broken = np.zeros(len(self._w), bool); any_broken[fid[broken]] = True
            coh_f = np.where(any_broken, 0.0, self.coh_f)
            u, slipping = isolated_slip(self.half_len, self.sn_f, self.tau_f, pf, coh_f, mech)
            new_state = np.maximum(u, self.slip_state)
            u_seg = (new_state - getattr(self, 'initial_slip_state', 0.0))[fid]
            n_slip = int(slipping.sum())
        elif self.interaction == 'local':
            excess = np.abs(tau_eff) - (coh_seg + mech.friction * np.maximum(s_eff, 0))
            u, n_slip = self._patch_slip(excess)
            new_state = np.maximum(u, self.slip_state)
            u_seg = new_state - getattr(self, 'initial_slip_state', 0.0)
        else:
            new_state = Ds
            u_el = np.abs(Ds - self.initial_slip_state) if hasattr(self, 'initial_slip_state') else np.abs(Ds)
            u_seg = np.where(self.seg_el >= 0, u_el[np.maximum(self.seg_el, 0)], 0.0)
            n_slip = int(S_act.sum())

        if self._latch is not None and self.interaction != 'ddm':
            new_state = np.maximum(new_state, self._latch[1])
            u0 = getattr(self, 'initial_slip_state', 0.0)
            u_seg = (new_state - u0) if self.interaction == 'local' else (new_state - u0)[fid]
            self._latch = (broken.copy(), new_state.copy())
        elif self._latch is not None:
            self._latch = (broken.copy(), self._latch[1])
        if self.interaction == 'local':
            self._u_prev = np.maximum(u_seg, 0.0)
        b = b_n + np.minimum(np.minimum(u_seg, mech.slip_sat) * self.tan_psi, mech.db_max)
        cap = getattr(self.net, 'seg_b_cap', None)
        if cap is not None:      # natural-ceiling cap on residual (non-jacked) apertures
            b = np.where(s_eff >= 0, np.minimum(b, cap), b)
        s = comp + b * self.fluid.c_w
        if commit:
            self.slip_state = new_state
            self.broken = broken
            self._latch = None
        return b, s, dict(u_seg=u_seg, n_slipping=n_slip, jacking=int((s_eff < 0).sum()),
                          n_broken=int(broken.sum()), dsn=dsn)

    def volume(self, b, p):
        p_seg, _ = self.seg_pressure(p)
        V = nodal_sum(self.net, self.net.seg_len * b * (1 + self.fluid.c_w * (p_seg - self.p0)))
        for nd, (pj, cj) in getattr(self, 'jack', {}).items():     # out-of-plane jacking storage
            V[nd] += cj * max(p[nd] - pj, 0.0)
        return V

    def jack_C(self, p):
        C = np.zeros(len(self.net.nodes))
        for nd, (pj, cj) in getattr(self, 'jack', {}).items():
            if p[nd] > pj: C[nd] = cj
        return C

    def ambient_state(self):
        """(b, s) at uniform p0 with the current slip/breakdown history (no commit)."""
        b, s, _ = self.constitutive(np.full(len(self.net.nodes), self.p0))
        return b, s

    def T_field(self, b):
        """Segment transmissivity in field units [m^2/s]."""
        return b**3 / (12 * self.fluid.mu) * self.fluid.rho_g

    def snapshot(self):
        return (self.slip_state.copy(), self.broken.copy())

    def restore(self, state):
        self.slip_state, self.broken = state[0].copy(), state[1].copy()


def _seg_point_dist(xy, P):
    d = xy[:, 2:] - xy[:, :2]
    t = np.clip(np.einsum('ij,ij->i', P - xy[:, :2], d) / np.einsum('ij,ij->i', d, d), 0, 1)
    return np.hypot(*(xy[:, :2] + t[:, None] * d - P).T)


# ---------------------------------------------------------------------------
# Experiments
# ---------------------------------------------------------------------------

def simulate(model, times, well=None, control='pressure', value=None, obs=(),
             coupled=True, relax=0.7, tol_p=None, max_picard=80, verbose=False, p_cap=None):
    """
    Transient injection on the network.

    times   : increasing array starting at 0 [s]; dt = inf entries are not
              allowed (use steady_ramp for quasi-static loading)
    well    : name of the injection well (None = no source, e.g. relaxation)
    control : 'pressure' -> value(t) is the overpressure at the well [Pa]
              'rate'     -> value(t) is the injection rate [m^3/s per m]
    obs     : well names whose pressure is recorded
    coupled : False freezes apertures/storage at their initial (ambient) value
    p_cap   : with control='rate', overpressure limit [Pa]: the well switches to
              pressure control at p0 + p_cap whenever the rate would exceed it
              (mimics a field pressure limit with reduced flow rate)

    Returns dict with times, dp at obs and well, injection rate, n_slipping,
    final pressure field and apertures.
    """
    net, p0 = model.net, model.p0
    n = len(net.nodes)
    outer = net.outer_nodes
    w = net.wells[well] if well is not None else None
    p = np.full(n, p0)
    b, s, info = model.constitutive(p)
    V_old = model.volume(b, p)
    obs = list(obs)
    rec = {k: [0.0] for k in obs}
    rec_w, rec_q, rec_ns, rec_out, rec_it, rec_ch, rec_V, rec_cv = [0.0], [0.0], [0], [0.0], [0], [0.0], [V_old.sum()], [True]
    if tol_p is None:
        scale = abs(value(times[-1])) if control == 'pressure' else 1e5
        tol_p = max(1.0, 1e-4 * scale)

    for k in range(1, len(times)):
        t, dt = times[k], times[k] - times[k - 1]
        q = np.zeros(n)
        if well is not None and control == 'pressure':
            dnodes = np.append(outer, w)
            dvals = np.append(np.full(len(outer), p0), p0 + value(t))
        else:
            dnodes, dvals = outer, np.full(len(outer), p0)
            if well is not None:
                q[w] = value(t)
        p_k = p.copy()
        if coupled and hasattr(model, 'begin_step'):
            model.begin_step()
        rk, prev = relax, np.inf            # adaptive under-relaxation
        capped = uncapped = False
        for it in range(max_picard):
            if capped:
                dnodes = np.append(outer, w); dvals = np.append(np.full(len(outer), p0), p0 + p_cap)
                q = np.zeros(n)
            if coupled:
                b, s, info = model.constitutive(p_k)
            T = b**3 / (12 * model.fluid.mu)
            C = nodal_sum(net, net.seg_len * s)
            if hasattr(model, 'jack_C'): C = C + model.jack_C(p_k)
            dV = model.volume(b, p_k) - V_old
            p_new, out = solve(net, T, dnodes, dvals, q, dt, C, p_k, dV)
            if p_cap is not None and control == 'rate' and not capped and not uncapped and w is not None \
                    and p_new[w] - p0 > p_cap:
                capped = True; prev = np.inf
                continue
            if capped and out[w] > value(t):     # at the limit the well would take more than scheduled
                capped = False; uncapped = True; prev = np.inf
                dnodes, dvals = outer, np.full(len(outer), p0); q = np.zeros(n); q[w] = value(t)
                continue
            change = np.nanmax(np.abs(p_new - p_k))
            if coupled:
                rk = max(0.05, 0.5 * rk) if change > prev else min(relax, 1.1 * rk)
                prev = change
            p_k = p_new if not coupled else p_k + rk * (p_new - p_k)
            if not coupled or change < tol_p:
                break
        else:
            if verbose:
                print(f"  t={t:.3g}s: Picard not converged (|dp|={change:.3g} Pa)")
        if coupled:
            b, s, info = model.constitutive(p_k, commit=True)
        p = p_k
        V_old = model.volume(b, p)
        for kk in obs:
            rec[kk].append(p[net.wells[kk]] - p0)
        rec_w.append(p[w] - p0 if w is not None else 0.0)
        rec_q.append(out[w] if (w is not None and (control == 'pressure' or capped)) else
                     (value(t) if w is not None else 0.0))
        rec_ns.append(info['n_slipping'] if coupled else 0)
        rec_out.append(-out[outer].sum())          # flow leaving through the outer boundary
        rec_it.append(it + 1)
        rec_ch.append(change)
        rec_cv.append(bool((not coupled) or change < tol_p))     # audit: explicit per-step convergence flag
        rec_V.append(V_old.sum())
        if verbose:
            print(f"  t={t:9.3g}s  dp_w={rec_w[-1]/1e6:6.2f} MPa  Q={rec_q[-1]:.3e}  "
                  f"slipping={rec_ns[-1]}  picard={it+1}")
    return dict(t=np.asarray(times), dp_obs={k: np.array(v) for k, v in rec.items()},
                dp_well=np.array(rec_w), Q=np.array(rec_q), n_slipping=np.array(rec_ns),
                Q_boundary=np.array(rec_out), picard_iterations=np.array(rec_it),
                picard_change=np.array(rec_ch), stored_volume=np.array(rec_V),
                converged=np.array(rec_cv), n_unconverged=int((~np.array(rec_cv)).sum()),
                p=p, b=b)


def crosshole_test(model, inj, obs, Q, times):
    """
    Constant-rate cross-hole test at low rate on the current ambient state
    (apertures frozen: linear, as in a hydraulic characterisation test).
    Returns dict like simulate().
    """
    return simulate(model, times, well=inj, control='rate', value=lambda t: Q,
                    obs=obs, coupled=False)


def local_T(model, wells, b=None):
    """Near-well transmissivity [m^2/s]: mean T of the segments touching each well node."""
    if b is None:
        b, _ = model.ambient_state()
    T = model.T_field(b)
    net = model.net
    out = {}
    for name in wells:
        nd = net.wells[name]
        m = (net.seg_i == nd) | (net.seg_j == nd)
        out[name] = T[m].mean()
    return out


def pressure_ramp(dp_max, t_ramp, t_hold=np.inf):
    """value(t) for a linear ramp to dp_max over t_ramp, then hold (then shut-in at 0)."""
    def f(t):
        if t <= t_ramp:
            return dp_max * t / t_ramp
        return dp_max if t <= t_ramp + t_hold else 0.0
    return f


def step_schedule(levels, durations):
    """value(t) piecewise-constant: levels[i] during durations[i] (cumulative)."""
    edges = np.cumsum(durations)
    levels = np.asarray(levels, float)
    def f(t):
        i = np.searchsorted(edges, t, side='left')
        return levels[min(i, len(levels) - 1)] if t <= edges[-1] else 0.0
    return f


def decade_grid(t_min, t_max, per_decade=8):
    """Time grid with constant steps within each decade (few distinct dt -> cached LU)."""
    t, lo = [0.0], t_min
    while lo < t_max * (1 - 1e-12):
        hi = min(lo * 10, t_max)
        t += list(np.linspace(lo if not t[1:] else lo + (hi - lo) / per_decade, hi, per_decade))
        lo = hi
    return np.unique(np.array(t))


class LinearTransient:
    """
    Frozen-network (linear) transient solver with LU caching per time step size.
    Used for low-pressure hydraulic tests (pulse, constant rate) on a given state.
    """

    def __init__(self, model, b=None, s=None, extra_storage=None):
        from .flow import laplacian
        if b is None or s is None:
            b, s = model.ambient_state()
        net = model.net
        n = len(net.nodes)
        T = b**3 / (12 * model.fluid.mu)
        self.C = nodal_sum(net, net.seg_len * s)
        if extra_storage:
            for nd, c in extra_storage.items():
                self.C[nd] += c
        A = laplacian(net, T)
        self.free = np.setdiff1d(np.arange(n), net.outer_nodes)
        self.Aff = A[self.free][:, self.free].tocsc()
        self.Cf = self.C[self.free]
        self.pos = {nd: i for i, nd in enumerate(self.free)}
        self._lu = {}

    # time scheme (12 Dec 2026, NUM1c follow-up): 'be' = backward Euler (first order, legacy default);
    # 'trbdf2' = TR-BDF2 with gamma = 2 - sqrt(2) (second order, L-stable, one-step -> robust to the x10 step jumps of decade_grid;
    # both stages use the same matrix Aff + kappa*Cf/dt with kappa = 2/gamma, so one LU per distinct dt). Env TIME_SCHEME.
    GAMMA = 2.0 - np.sqrt(2.0)

    @property
    def scheme(self):
        import os
        return os.environ.get('TIME_SCHEME', 'be')

    def _factor(self, dt):
        from scipy.sparse import diags
        from scipy.sparse.linalg import splu
        key = round(dt, 12)
        if key not in self._lu:
            self._lu[key] = splu((self.Aff + diags(self.Cf / dt)).tocsc())
        return self._lu[key]

    def _step(self, dt, x, qv, Aff_x=None):
        """one step; returns x_new and (for TR-BDF2) the stage vector x_g (None for BE)"""
        if self.scheme == 'be':
            return self.solve(dt, self.Cf / dt * x + qv), None
        g = self.GAMMA; h = g * dt / 2.0                       # Aff + Cf/h with h = gamma*dt/2  (= Aff + kappa Cf/dt)
        Ax = self.Aff @ x if Aff_x is None else Aff_x
        xg = self.solve(h, self.Cf / h * x + 2.0 * qv - Ax)   # trapezoid stage: (2C/(g dt) + A) xg = 2C/(g dt) x + 2q - A x
        c1 = 1.0 / (g * (2.0 - g)); c2 = (1.0 - g) ** 2 / (g * (2.0 - g))   # BDF2 stage: (C/(d dt) + A) x1 = q + C/(d dt)(c1 xg - c2 x)
        d = (1.0 - g) / (2.0 - g)                                           # d dt == h  (same matrix)
        x1 = self.solve(h, self.Cf / h * (c1 * xg - c2 * x) + qv)
        return x1, xg

    def run_mass(self, times, q):
        """constant-rate run that also returns the scheme-consistent discrete mass balance (all free nodes)."""
        x = np.zeros(len(self.free)); qv = np.zeros(len(self.free))
        for nd, v in q.items(): qv[self.pos[nd]] = v
        Qtot = float(qv.sum()); colsum = np.asarray(self.Aff.sum(axis=0)).ravel()   # conductance of each free node to the drained nodes
        out = lambda y: float(y @ colsum); Vin = 0.0; Vout = 0.0; g = self.GAMMA; d = (1 - g) / (2 - g); c1 = 1 / (g * (2 - g))
        for k in range(1, len(times)):
            dt = times[k] - times[k - 1]; x1, xg = self._step(dt, x, qv)
            Vin += Qtot * dt
            Vout += dt * out(x1) if xg is None else dt * (d * out(x1) + c1 * g * 0.5 * (out(xg) + out(x)))
            x = x1
        stored = float(self.Cf @ x)
        return dict(V_in=Vin, V_stored=stored, V_out=Vout, rel_mass_error=abs(Vin - stored - Vout) / max(abs(Vin), 1e-300), scheme=self.scheme)

    def solve(self, dt, rhs, refine=3):
        """(Aff + Cf/dt) x = rhs by cached LU + iterative refinement. With little storage at
        high-conductance nodes (e.g. packed intervals with field-like compliance) and long dt, plain LU
        leaves relative residuals ~1e-4; 1-3 refinement sweeps bring them to ~1e-12."""
        lu = self._factor(dt)
        x = lu.solve(rhs)
        for _ in range(refine):
            r = rhs - (self.Aff @ x + self.Cf / dt * x)
            if np.linalg.norm(r) <= 1e-13 * max(np.linalg.norm(rhs), 1e-300):
                break
            x = x + lu.solve(r)
        return x

    def run(self, times, x0=None, q=None, record=()):
        """x0: initial overpressure on free nodes (dict node -> value), q: source (dict node -> rate)."""
        x = np.zeros(len(self.free))
        for nd, v in (x0 or {}).items():
            x[self.pos[nd]] = v
        qv = np.zeros(len(self.free))
        for nd, v in (q or {}).items():
            qv[self.pos[nd]] = v
        idx = [self.pos[nd] for nd in record]
        rec = [x[idx].copy()]
        for k in range(1, len(times)):
            dt = times[k] - times[k - 1]
            x, _ = self._step(dt, x, qv)
            rec.append(x[idx].copy())
        return np.asarray(times), np.array(rec)


def pulse_test(model, well, dp0=3e5, C_wb=5e-13, times=None, b=None, s=None, solver=None):
    """
    Pressure pulse test on the frozen ambient state (linear, like a low-pressure
    field pulse test): the packed-off well node is pressurized by dp0 and shut in;
    its extra storage is the test-system compliance C_wb [m^3/Pa per m].
    Returns times and normalized well pressure (p - p0) / dp0.
    """
    w = model.net.wells[well]
    if times is None:
        times = decade_grid(1e-3, 1e4, 8)
    lt = LinearTransient(model, b, s, extra_storage={w: C_wb})
    t, rec = lt.run(times, x0={w: dp0}, record=[w])
    return t, rec[:, 0] / dp0


def fast_crosshole(model, src, obs, Q, times, solver):
    """Constant-rate test on a prepared LinearTransient (shared across sources)."""
    net = model.net
    nodes = [net.wells[src]] + [net.wells[o] for o in obs]
    t, rec = solver.run(times, q={net.wells[src]: Q}, record=nodes)
    return dict(t=t, dp_well=rec[:, 0], dp_obs={o: rec[:, i + 1] for i, o in enumerate(obs)})
