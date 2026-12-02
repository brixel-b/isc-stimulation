"""
Conceptual ISC-like stimulation campaign: scenarios x random seeds.

Per run:
  PRE  : simulated pulse tests (CBP) at every interval and patch; constant-rate
         cross-hole tests from 6 sources into 20 intervals (Theis); backbone
  STIM : 6 patches in sequence (2 S3-type, 4 S1-type), C3-like step-rate
         5-25 L/min (13 min each) + 60 min shut-in, drainage between
  POST : same tests
Physics: local patch slip (height-capped) with one-way elastic stress transfer
(DD sources on slipping segments -> closure/opening and Coulomb change of neighbours),
breakdown of sealed/cohesive gaps, Barton-Bandis normal behaviour + jacking,
optional dilation cap (db_max).

Scenarios (one ingredient changed each):
  base          everything on, no dilation cap
  convergence   dilation capped at db_max (asperity height) -> convergence test
  no_breakdown  sealed gaps cannot fail
  length_tied   aperture tied to fracture length (no length-independent scatter)
  uniform_stress no sigma3 drop near the faults

Usage: python concept_campaign.py [--timing] [--seeds N] [scenario ...]
"""
import os, sys, time, json, copy
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
import matplotlib.pyplot as plt

from concept_model import build, CFG, MPa
from dfnhm.model import simulate, pulse_test, LinearTransient, fast_crosshole, decade_grid
from dfnhm.analysis import fit_theis, fit_pulse, power_law_fit
from dfnhm.backbone import analyse

PRE, POST = '#257de0', '#f47230'
OUT = os.path.join(os.path.dirname(__file__), 'out', 'concept_campaign')
os.makedirs(OUT, exist_ok=True)
LPM = 1e-3 / 60.0
H = CFG['mech']['height']
C_WB = 5e-13                 # test-system compliance per m (pulse tests)
DP_DETECT, PINJ_MAX = 1e3, 0.6 * MPa
C3_RATES, C3_STEP, SHUT = (5, 10, 15, 20, 25), 13 * 60.0, 60 * 60.0

# field reference values (Krietsch 2020; Brixel 2020b; user figures)
FIELD = dict(k_ratio_slope=-0.47, k1_slope=0.53, log_k_star=-12.5, dlog_tc=2.29 - 2.73, D_slope=-0.38,
             resp_pre=29 / 176, resp_post=47 / 176, up=38 / 176, new=21 / 176, down=11 / 176, lost=2 / 176)

SCENARIOS = {
    'base': {},
    'convergence': {'mech': dict(CFG['mech'], db_max=100e-6)},
    'no_breakdown': {'breakdown': False},
    'length_tied': {'aperture_length_corr': True},
    'uniform_stress': {'uniform_stress': True},

    'ht_base': {'S3': dict(through=(20.0, 21.0), strike=97.0, dip=71.0, logT=-7.0, logT_sigma=1.0, patch=2.0,
                           open_frac=1.0, logT_tail=1.5)},
}


# ---------------------------------------------------------------- layout (fixed in space)
def layout(cfg):
    L = cfg['L']
    s3 = cfg['S3']; t3 = np.array([np.sin(np.radians(s3['strike'])), np.cos(np.radians(s3['strike']))])
    c3 = np.array(s3['through'])
    s1 = cfg['S1']; t1 = np.array([np.sin(np.radians(s1['strike'])), np.cos(np.radians(s1['strike']))])
    n1 = np.array([-t1[1], t1[0]])
    c1 = [np.array([L / 2, L / 2]) + (k - 1) * s1['spacing'] * n1 for k in range(3)]
    rng = np.random.default_rng(101)
    wells, kinds = {}, {}
    # stimulation patches (on cores; core indices: 0 = S3, 1..3 = S1.1..S1.3)
    pt = {'HS_S3a': (c3 - 6 * t3, 0), 'HS_S3b': (c3 + 7 * t3, 0),
          'HS_S1a': (c1[0] + 3 * t1, 1), 'HS_S1b': (c1[1] - 4 * t1, 2),
          'HS_S1c': (c1[1] + 6 * t1, 2), 'HS_S1d': (c1[2] - 2 * t1, 3)}
    for k, (p, zi) in pt.items():
        wells[k] = (*p, zi); kinds[k] = 'S3' if zi == 0 else 'S1'
    # monitoring intervals: 2 per core + 12 in damage zones (random, near cores)
    k = 0
    for zi, (c, t) in enumerate([(c3, t3)] + [(c, t1) for c in c1]):
        for sgn in (-1, 1):
            p = c + sgn * rng.uniform(9, 13) * t
            wells[f'I{k:02d}'] = (*p, zi); kinds[f'I{k:02d}'] = 'S3' if zi == 0 else 'S1'; k += 1
    for j in range(12):
        zi = rng.integers(0, 4)
        c, t = ((c3, t3) if zi == 0 else (c1[zi - 1], t1))
        nrm = np.array([-t[1], t[0]])
        p = c + rng.uniform(-12, 12) * t + rng.uniform(0.5, 3.0) * rng.choice([-1, 1]) * nrm
        wells[f'I{k:02d}'] = tuple(p); kinds[f'I{k:02d}'] = 'DZ'; k += 1
    intervals = [w for w in wells if w.startswith('I')]
    sources = ['I00', 'I01', 'I02', 'I04', 'I08', 'I10']      # 2 on S3, 2 on S1, 2 in damage zones
    patches = [w for w in wells if w.startswith('HS')]
    order = ['HS_S1b', 'HS_S3a', 'HS_S3b', 'HS_S1a', 'HS_S1c', 'HS_S1d']     # mixed, like the field order
    return wells, kinds, intervals, sources, order


# ---------------------------------------------------------------- measurements
def pulse_k(model, names):
    b, s = model.ambient_state()
    out = {}
    for nm in names:
        t, h = pulse_test(model, nm, C_wb=C_WB, b=b, s=s)
        f = fit_pulse(t, h, C_WB)
        out[nm] = f['T'] * model.fluid.mu if f['ok'] else np.nan       # k = T_p mu (unit thickness)
    return out


def crosshole(model, sources, receivers, n_t=50, t_end=7200.0):
    t = decade_grid(1.0, t_end, max(4, n_t // 4))
    solver = LinearTransient(model)
    res = {}
    for src in sources:
        Q = 0.1 * LPM / H
        obs = [r for r in receivers if r != src]
        xh = fast_crosshole(model, src, obs, Q, t, solver)
        sc = min(1.0, PINJ_MAX / max(xh['dp_well'].max(), 1e-30))
        P = model.net.nodes[model.net.wells[src]]
        for r in obs:
            dp = xh['dp_obs'][r] * sc
            dist = np.hypot(*(model.net.nodes[model.net.wells[r]] - P))
            f = fit_theis(t, dp, dist, Q * sc, model.fluid.rho_g, dp_detect=DP_DETECT)
            res[(src, r)] = dict(resp=bool(dp.max() >= DP_DETECT and f['ok']), S=f['S'], D=f['D'], tc=f['tc'])
    return res


def stimulate(model, patch, n_sub=6, n_shut=6, p_cap=None):
    t, edges, t0 = [0.0], [], 0.0
    for _ in C3_RATES:
        t += list(t0 + np.geomspace(1.0, C3_STEP, n_sub)); t0 += C3_STEP; edges.append(t0)
    t += list(t0 + np.geomspace(1.0, SHUT, n_shut))
    edges = np.array(edges)
    Q = lambda tt: 0.0 if tt > edges[-1] else C3_RATES[min(np.searchsorted(edges, tt), 4)] * LPM / H
    slip0 = model.slip_state.copy(); br0 = model.broken.copy()
    sim = simulate(model, np.array(t), patch, 'rate', Q, coupled=True, tol_p=1e3, p_cap=p_cap)
    return dict(t=np.array(t), edges=edges, dp=sim['dp_well'], Q=sim['Q'], picard=sim['picard_iterations'],
                new_slip=int((np.abs(model.slip_state - slip0) > 1e-7).sum()),
                new_broken=int((model.broken & ~br0).sum()))


def run_one(scn, seed, timing=False):
    cfg = copy.deepcopy(CFG); cfg.update(copy.deepcopy(SCENARIOS[scn])); cfg['seed'] = seed
    cfg['interaction'] = 'local'
    wells, kinds, intervals, sources, order = layout(cfg)
    T0 = time.time()
    model, info = build(cfg, wells=wells, verbose=False)
    # local patch slip + one-way elastic stress transfer (closure/opening of neighbours)
    from dfnhm.model import HMModel
    model = HMModel(model.net, model.stress, model.mech, model.fluid, p0=cfg['p0'], interaction='local',
                    stress_transfer=True, breakdown=cfg['breakdown'], verbose=False)
    if cfg.get('jack_storage'):    # out-of-plane jacking storage, sized from C3 volume and pressures
        V_C3 = sum(C3_RATES) * LPM * C3_STEP
        model.jack = {model.net.wells[p]: (PATCH_JACK[p][0] * MPa,
                                           V_C3 / H / ((P_FIELD[p] - PATCH_JACK[p][0]) * MPa)) for p in order}
    tb = time.time() - T0
    srcs = sources[:1] if timing else sources
    n_t = 12 if timing else 50
    t1 = time.time()
    k0 = pulse_k(model, intervals + order)
    x0 = crosshole(model, srcs, intervals, n_t=n_t)
    bb0 = analyse(model, model.ambient_state()[0], 'linear', 'I00')
    tpre = time.time() - t1
    st = {}
    for p in (order[:1] if timing else order):
        t1 = time.time()
        pc = (P_FIELD[p] * MPa - cfg['p0']) if cfg.get('p_limit') else None
        st[p] = stimulate(model, p, n_sub=3 if timing else 6, n_shut=3 if timing else 6, p_cap=pc)
        st[p]['runtime'] = time.time() - t1
        if cfg.get('patch_T_post'):
            Tp, Li = cfg['patch_T_post'][p]
            st[p]['prescribed'] = prescribe_interval(model, p, Tp, max(Li, 2 * cfg.get('presc_R', 0.0)))
    t1 = time.time()
    k1 = pulse_k(model, intervals + order)
    x1 = crosshole(model, srcs, intervals, n_t=n_t)
    bb1 = analyse(model, model.ambient_state()[0], 'linear', 'I00')
    tpost = time.time() - t1
    timing_info = dict(build=tb, pre=tpre, post=tpost, stim={k: v['runtime'] for k, v in st.items()},
                       n_nodes=len(model.net.nodes), n_el=len(model.net.seg_i))
    return dict(scn=scn, seed=seed, model=model, kinds=kinds, intervals=intervals, sources=srcs, order=order,
                k0=k0, k1=k1, x0=x0, x1=x1, bb0=bb0, bb1=bb1, stim=st, timing=timing_info)


# ---------------------------------------------------------------- metrics
def metrics(R):
    pts = R['order']
    k0 = np.array([R['k0'][p] for p in pts]); k1 = np.array([R['k1'][p] for p in pts])
    ok = np.isfinite(k0) & np.isfinite(k1) & (k0 > 0) & (k1 > 0)
    m = {}
    if ok.sum() >= 3:
        f = power_law_fit(k0[ok], k1[ok] / k0[ok]); m['k_ratio_slope'] = f['k']
        g = np.polyfit(np.log10(k0[ok]), np.log10(k1[ok]), 1); m['k1_slope'] = g[0]
        m['log_k_star'] = g[1] / (1 - g[0]) if abs(1 - g[0]) > 1e-3 else np.nan
    else:
        m['k_ratio_slope'] = m['k1_slope'] = m['log_k_star'] = np.nan
    pairs = list(R['x0'])
    r0 = np.array([R['x0'][p]['resp'] for p in pairs]); r1 = np.array([R['x1'][p]['resp'] for p in pairs])
    both = r0 & r1
    if both.sum() >= 3:
        tc0 = np.log10([R['x0'][p]['tc'] for p, b in zip(pairs, both) if b])
        tc1 = np.log10([R['x1'][p]['tc'] for p, b in zip(pairs, both) if b])
        D0 = np.array([R['x0'][p]['D'] for p, b in zip(pairs, both) if b])
        D1 = np.array([R['x1'][p]['D'] for p, b in zip(pairs, both) if b])
        m['dlog_tc'] = float(np.mean(tc1) - np.mean(tc0))
        m['D_slope'] = power_law_fit(D0, D1 / D0)['k'] if both.sum() >= 4 else np.nan
    else:
        m['dlog_tc'] = m['D_slope'] = np.nan
    C = lambda v: -np.log10(v['S']) if v['resp'] and v['S'] > 0 else np.nan
    c0 = np.array([C(R['x0'][p]) for p in pairs]); c1 = np.array([C(R['x1'][p]) for p in pairs])
    n = len(pairs)
    m['resp_pre'], m['resp_post'] = r0.mean(), r1.mean()
    m['new'] = np.sum(~r0 & r1) / n; m['lost'] = np.sum(r0 & ~r1) / n
    m['up'] = (np.sum(both & (c1 > c0)) + np.sum(~r0 & r1)) / n
    m['down'] = (np.sum(both & (c1 < c0)) + np.sum(r0 & ~r1)) / n
    m['p_max'] = {p: float((R['model'].p0 + R['stim'][p]['dp'].max()) / MPa) for p in R['stim']}
    m['backbone'] = dict(pre=R['bb0']['L_flow'], post=R['bb1']['L_flow'], dQ_pre=R['bb0']['d_Q'], dQ_post=R['bb1']['d_Q'])
    return m


def plot_summary(allm):
    keys = [('k_ratio_slope', 'slope of log(k/k₀) vs log k₀'), ('k1_slope', 'slope of log k₁ vs log k₀'),
            ('dlog_tc', 'Δ mean log t_c (post − pre)'), ('D_slope', 'slope of log(D/D₀) vs log D₀'),
            ('new', 'fraction of pairs: new links'), ('down', 'fraction of pairs: weakened + lost')]
    scns = list(allm)
    fig, axs = plt.subplots(2, 3, figsize=(15, 7.5))
    for a, (k, lab) in zip(axs.flat, keys):
        for i, s in enumerate(scns):
            v = np.array([mm[k] for mm in allm[s]], float)
            a.plot(np.full(len(v), i), v, 'o', color=PRE, alpha=0.6, ms=6)
            if np.isfinite(v).any():
                a.plot([i - 0.25, i + 0.25], [np.nanmean(v)] * 2, '-', color=PRE, lw=2)
        a.axhline(FIELD[k], color=POST, ls='--', lw=1.5, label='field')
        a.set_xticks(range(len(scns))); a.set_xticklabels(scns, rotation=25, fontsize=8)
        a.set_title(lab, loc='left', fontsize=10); a.grid(alpha=0.3)
        for s_ in ('top', 'right'): a.spines[s_].set_visible(False)
    axs[0, 0].legend(fontsize=8)
    fig.suptitle('Scenario comparison (dots: seeds; bar: mean; dashed: Grimsel field value)', fontsize=11)
    fig.tight_layout(); fig.savefig(os.path.join(OUT, 'summary_scenarios.png'), dpi=140); plt.close(fig)


def plot_patch_k(allR):
    fig, ax = plt.subplots(1, len(allR), figsize=(4.2 * len(allR), 4.2), sharey=True)
    ax = np.atleast_1d(ax)
    xx = np.linspace(-19, -11, 10)
    for a, (s, Rs) in zip(ax, allR.items()):
        for R in Rs:
            for p in R['order']:
                k0, k1 = R['k0'][p], R['k1'][p]
                if np.isfinite(k0) and np.isfinite(k1):
                    a.plot(np.log10(k0), np.log10(k1 / k0), 'D' if R['kinds'][p] == 'S3' else 'o',
                           color=PRE, alpha=0.7, ms=6)
        a.plot(xx, FIELD['k_ratio_slope'] * xx - 5.9, '--', color=POST, lw=1.2, label='field fit')
        a.axhline(0, color='0.6', lw=0.8)
        a.set_title(s, loc='left', fontsize=10); a.set_xlabel('log k₀ (m²)'); a.grid(alpha=0.3)
        for s_ in ('top', 'right'): a.spines[s_].set_visible(False)
    ax[0].set_ylabel('log(k/k₀)  (o S1-type, ◇ S3-type patches)'); ax[0].legend(fontsize=8)
    fig.tight_layout(); fig.savefig(os.path.join(OUT, 'patch_gain_by_scenario.png'), dpi=140); plt.close(fig)


if __name__ == '__main__':
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    timing = '--timing' in sys.argv
    nseed = int(sys.argv[sys.argv.index('--seeds') + 1]) if '--seeds' in sys.argv else 3
    args = [a for a in args if not a.isdigit()]
    scns = args or list(SCENARIOS)
    if timing:
        R = run_one('base', 0, timing=True)
        ti = R['timing']
        st = list(ti['stim'].values())[0]
        n_full, n_tim = 5 * 6 + 6, 5 * 3 + 3
        est_run = ti['build'] + (ti['pre'] + ti['post']) * 6 * (51 / 13) + st / n_tim * n_full * 6
        print(f"nodes {ti['n_nodes']}, segments {ti['n_el']}")
        print(f"short run: build {ti['build']:.1f} s, pre+post tests (1 source) {ti['pre'] + ti['post']:.1f} s, "
              f"one stimulation ({n_tim} steps) {st:.1f} s")
        print(f"ESTIMATE: {est_run/60:.1f} min per run -> {len(scns)} scenarios x {nseed} seeds = "
              f"{est_run * len(scns) * nseed / 60:.0f} min")
        sys.exit()
    allm, allR = {}, {}
    for s in scns:
        allm[s], allR[s] = [], []
        for sd in range(nseed):
            t0 = time.time()
            R = run_one(s, sd)
            m = metrics(R)
            allm[s].append(m); allR[s].append(R)
            print(f"{s:15s} seed {sd}: k-slope {m['k_ratio_slope']:+.2f}, k1-slope {m['k1_slope']:.2f}, "
                  f"dlog tc {m['dlog_tc']:+.2f}, D-slope {m['D_slope']:+.2f}, new {m['new']:.2f}, "
                  f"down {m['down']:.2f}  ({(time.time()-t0)/60:.1f} min)", flush=True)
    json.dump({s: [{k: v for k, v in mm.items()} for mm in ms] for s, ms in allm.items()},
              open(os.path.join(OUT, 'metrics.json'), 'w'), indent=1, default=float)
    plot_summary(allm); plot_patch_k(allR)
    print('outputs in', OUT)

SCENARIOS['ht_cap'] = dict(SCENARIOS['ht_base'], T_cap={'core': 1e-6, 'damage': 1e-6, 'background': 1e-11})
SCENARIOS['ht_capmem'] = dict(SCENARIOS['ht_cap'], latent_memory=0.53)

# measured C3 injection pressures (Krietsch et al. 2020, Table 3; max of first/last step), MPa absolute
P_FIELD = {'HS_S3a': 7.51, 'HS_S3b': 8.85, 'HS_S1a': 5.97, 'HS_S1b': 5.53, 'HS_S1c': 5.13, 'HS_S1d': 5.94}
SCENARIOS['ht_capmem_pl'] = dict(SCENARIOS['ht_capmem'], p_limit=True)

# measured pre-stimulation interval transmissivity (m2/s) and interval length (m), Krietsch et al. 2020 Table 2
PATCH_T = {'HS_S3a': (1.2e-7, 1.0), 'HS_S3b': (1.2e-8, 1.0), 'HS_S1a': (8.3e-11, 1.0),
           'HS_S1b': (2.5e-9, 2.0), 'HS_S1c': (4.8e-10, 1.0), 'HS_S1d': (2.8e-10, 1.0)}
SCENARIOS['ht_capmem_plc'] = dict(SCENARIOS['ht_capmem_pl'], patch_T=PATCH_T)

# measured C2 jacking pressures (MPa) of the stimulated intervals, Krietsch et al. 2020 Table 2
PATCH_JACK = {'HS_S3a': (7.1, 1.0), 'HS_S3b': (6.9, 1.0), 'HS_S1a': (5.6, 1.0),
              'HS_S1b': (4.9, 2.0), 'HS_S1c': (4.8, 1.0), 'HS_S1d': (5.4, 1.0)}
SCENARIOS['ht_capmem_cal'] = dict(SCENARIOS['ht_capmem_plc'], patch_jack=PATCH_JACK)

SCENARIOS['ht_capmem_cal'] = dict(SCENARIOS['ht_capmem_cal'], R_jack=10.0)

SCENARIOS['ht_capmem_js'] = dict(SCENARIOS['ht_capmem_plc'], jack_storage=True)


def prescribe_interval(model, patch, T_post, Lint):
    """Permanent near-wellbore change: the stimulated interval's core segments take the measured
    post-stimulation transmissivity at ambient pressure (never lowered)."""
    net = model.net; fid = net.seg_fid
    mid = 0.5 * (net.nodes[net.seg_i] + net.nodes[net.seg_j])
    P = net.nodes[net.wells[patch]]
    m = net.fr.is_fault[fid] & (np.hypot(*(mid - P).T) <= Lint / 2 + 1e-9)
    if not m.any(): return 0
    b_t = (12 * model.fluid.mu * T_post / model.fluid.rho_g) ** (1 / 3)
    b_amb = model.ambient_state()[0]
    m &= b_amb < b_t
    if not m.any(): return 0
    if getattr(net, 'seg_b_cap', None) is not None:
        net.seg_b_cap[m] = np.maximum(net.seg_b_cap[m], b_t)
    lo, hi = np.zeros(m.sum()), np.full(m.sum(), 50.0)     # bisection on the zero-stress aperture scale
    base = np.maximum(model.b0_seg_in[m], 1e-7)
    for _ in range(40):
        f = 0.5 * (lo + hi)
        model.b0_seg_in[m] = base * f; model.blat_seg[m] = base * f
        b = model.ambient_state()[0][m]
        hi = np.where(b > b_t, f, hi); lo = np.where(b <= b_t, f, lo)
    model.b0_seg_in[m] = base * hi; model.blat_seg[m] = base * hi
    return int(m.sum())


# measured post-stimulation interval transmissivity (m2/s), Krietsch et al. 2020 Table 2
PATCH_T_POST = {'HS_S3a': (1.2e-7, 1.0), 'HS_S3b': (5.5e-8, 1.0), 'HS_S1a': (1.5e-7, 1.0),
                'HS_S1b': (2.2e-7, 2.0), 'HS_S1c': (2.3e-7, 1.0), 'HS_S1d': (7.5e-8, 1.0)}
SCENARIOS['ht_js_presc'] = dict(SCENARIOS['ht_capmem_js'], patch_T_post=PATCH_T_POST)

SCENARIOS['ht_js_presc_R5'] = dict(SCENARIOS['ht_js_presc'], presc_R=5.0)
