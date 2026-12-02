"""
Hydraulic connectivity and Monte-Carlo percolation sweeps, pre/post local
stimulation.

A segment is 'conductive' if its transmissivity exceeds T_cut (field units,
m^2/s). Sealed fractures start below T_cut and can cross it by shear
dilation, which is how a local stimulation can change network-scale
connectivity. Metrics:
  * spanning     : a conductive cluster touches both chosen domain sides
  * well pairs   : fraction of (injector, observer) pairs in the same
                   conductive cluster  (field-comparable)
  * p_cond       : percolation parameter of the conductive fractures
"""
from dataclasses import dataclass, field, replace
from concurrent.futures import ProcessPoolExecutor
import os
import numpy as np
from scipy.optimize import curve_fit

from .geometry import DFNSpec, generate, add_faults, build_network, percolation_parameter
from .mechanics import Stress2D, FractureMechanics
from .flow import components
from .model import HMModel, simulate, pressure_ramp, local_T


def conductive(model, b, T_cut):
    return model.T_field(b) >= T_cut


def spanning(net, seg_mask, sides=('left', 'right')):
    lab = components(net, seg_mask)
    has = np.zeros(len(net.nodes), bool)
    has[net.seg_i[seg_mask]] = True
    has[net.seg_j[seg_mask]] = True
    a = net.side[sides[0]]; b = net.side[sides[1]]
    la = set(lab[a[has[a]]]); lb = set(lab[b[has[b]]])
    return len(la & lb) > 0


def pair_connectivity(net, seg_mask, pairs):
    lab = components(net, seg_mask)
    has = np.zeros(len(net.nodes), bool)
    has[net.seg_i[seg_mask]] = True
    has[net.seg_j[seg_mask]] = True
    res = []
    for a, b in pairs:
        na, nb = net.wells[a], net.wells[b]
        res.append(bool(has[na] and has[nb] and lab[na] == lab[nb]))
    return np.array(res)


def conductive_p(model, b, T_cut):
    net = model.net
    T = model.T_field(b)
    nf = len(net.fr)
    w = np.bincount(net.seg_fid, net.seg_len, nf)
    Tm = np.bincount(net.seg_fid, net.seg_len * np.log10(T), nf) / np.maximum(w, 1e-300)
    return percolation_parameter(net.fr.length[Tm >= np.log10(T_cut)], net.L)


@dataclass
class SweepConfig:
    spec: DFNSpec
    stress: Stress2D
    mech: FractureMechanics = field(default_factory=FractureMechanics)
    p0: float = 0.5e6
    faults: list = field(default_factory=list)
    wells: dict = field(default_factory=dict)
    injector: str = 'INJ'
    dp_max: float = 8e6
    t_ramp: float = 1200.0
    t_end: float = 1800.0
    n_steps: int = 20
    T_cut: float = 1e-12
    refine: float = 1.0
    interaction: str = 'none'
    slip_pressure: str = 'mean'
    ddm_h: float = 1.0
    ddm_radius: float = 25.0
    sides: tuple = ('left', 'right')


def run_realization(cfg: SweepConfig, p_target: float, seed: int):
    spec = replace(cfg.spec, p_target=p_target, seed=seed)
    fr = generate(spec)
    if cfg.faults:
        fr = add_faults(fr, cfg.faults)
    net = build_network(fr, wells=cfg.wells, refine=cfg.refine)
    inj_xy = cfg.wells[cfg.injector][:2]
    model = HMModel(net, cfg.stress, cfg.mech, p0=cfg.p0, interaction=cfg.interaction,
                    ddm_h=cfg.ddm_h, ddm_center=inj_xy, ddm_radius=cfg.ddm_radius,
                    ddm_dp_max=cfg.dp_max, slip_pressure=cfg.slip_pressure, verbose=False)
    pairs = [(cfg.injector, w) for w in cfg.wells if w != cfg.injector]

    b_pre, _ = model.ambient_state()
    mask_pre = conductive(model, b_pre, cfg.T_cut)
    out = dict(p_target=p_target, seed=seed,
               p_total=percolation_parameter(fr.length, fr.L),
               p_cond_pre=conductive_p(model, b_pre, cfg.T_cut),
               span_pre=spanning(net, mask_pre, cfg.sides),
               pairs_pre=pair_connectivity(net, mask_pre, pairs).mean() if pairs else np.nan)

    times = np.r_[0, np.geomspace(1.0, cfg.t_end, cfg.n_steps)]
    sim = simulate(model, times, cfg.injector, 'pressure',
                   pressure_ramp(cfg.dp_max, cfg.t_ramp), coupled=True)
    b_post, _ = model.ambient_state()
    mask_post = conductive(model, b_post, cfg.T_cut)
    out.update(p_cond_post=conductive_p(model, b_post, cfg.T_cut),
               span_post=spanning(net, mask_post, cfg.sides),
               pairs_post=pair_connectivity(net, mask_post, pairs).mean() if pairs else np.nan,
               n_reactivated=int(((~mask_pre) & mask_post).sum()),
               Q_end=sim['Q'][-1])
    return out


def _worker(args):
    cfg, p, seed = args
    try:
        return run_realization(cfg, p, seed)
    except Exception as e:                       # keep the sweep alive
        return dict(p_target=p, seed=seed, error=repr(e))


def sweep(cfg: SweepConfig, p_values, n_real, n_jobs=None, seed0=0):
    """Monte-Carlo over densities. Returns list of dicts (one per realization)."""
    jobs = [(cfg, p, seed0 + 1000 * i + r) for i, p in enumerate(p_values) for r in range(n_real)]
    n_jobs = n_jobs or max(1, (os.cpu_count() or 2) - 1)
    if n_jobs == 1:
        return [_worker(j) for j in jobs]
    with ProcessPoolExecutor(n_jobs) as ex:
        return list(ex.map(_worker, jobs, chunksize=1))


def fit_threshold(p, P):
    """Logistic fit P(p) = 1 / (1 + exp(-(p - pc)/w)). Returns pc, w."""
    p, P = np.asarray(p, float), np.asarray(P, float)
    try:
        (pc, w), _ = curve_fit(lambda x, pc, w: 1 / (1 + np.exp(-(x - pc) / w)), p, P,
                               p0=[np.median(p), 0.1 * np.ptp(p) + 1e-6],
                               bounds=([p.min() * 0.1, 1e-6], [p.max() * 10, 10 * np.ptp(p) + 1]))
        return pc, w
    except Exception:
        return np.nan, np.nan


def summarize(results, key_pre='span_pre', key_post='span_post'):
    """Group by p_target -> mean pre/post probability."""
    rs = [r for r in results if 'error' not in r]
    ps = sorted({r['p_target'] for r in rs})
    pre = np.array([np.mean([r[key_pre] for r in rs if r['p_target'] == p]) for p in ps])
    post = np.array([np.mean([r[key_post] for r in rs if r['p_target'] == p]) for p in ps])
    return np.array(ps), pre, post
