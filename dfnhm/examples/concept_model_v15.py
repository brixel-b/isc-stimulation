"""concept_model_v15 (13 Dec 2026; pre-registration v15_prereg.md, tag v15-prereg-20261213): concept_model.py (frozen) + GEN='v15'
(env, default 'v15' here): background and damage-zone populations conditioned on the ISC structure logs (field_analysis/gen_v15,
commit acba7d2): in-section orientations resampled from the Terzaghi x section weighted log angles (jitter 5 deg), intensities with the
truncation correction (l0 = 0.15 m), family-specific damage-zone peak/decay, sealed fractions from the logs. GEN=v13 reproduces
concept_model.py exactly. Original docstring follows.
"""
"""
Conceptual ISC-like DFN (not the site geometry): one continuous, transmissive
S3-type fault zone crossed at ~35 deg by three tight, patchy S1-type faults,
exponentially decaying damage zones, sparse background. Statistics from
Brixel et al. (2020a), stress from Krietsch et al. (2020).

Length distributions: n(l) ~ l^-alpha (2D trace lengths, inverse-CDF sampling).
Each population draws from its own random stream, so changing one population's
parameters leaves the others unchanged.
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np

from dfnhm.geometry import Fractures, clip_xy, build_network, _sample_lengths, percolation_parameter
from dfnhm.mechanics import (FractureMechanics, StressField3D, tensor_from_principal, set_sigma3,
                             bb_invert, resolve)
from dfnhm.flow import Fluid
from dfnhm.model import HMModel

MPa = 1e6
CFG = dict(
    L=40.0, seed=3, p0=0.3 * MPa,
    # ---- stress: ISC far field; near-fault tensor = perturbed orientations with lowered sigma3
    far=([13.1, 9.2, 8.7], [(104, 39), (259, 48), (4, 13)]),
    near=([13.1, 8.2, 6.5], [(132, 25), (31, 52), (235, 43)]),
    sigma3_near={'S1': 5.0 * MPa, 'S3': 7.0 * MPa}, stress_decay=5.0, uniform_stress=False,
    # ---- fault cores
    S3=dict(through=(20.0, 21.0), strike=97.0, dip=71.0, logT=-7.0, logT_sigma=0.5, patch=5.0, open_frac=1.0),
    S1=dict(spacing=7.0, n=3, strike=62.0, dip=75.0, logT=(-10.5, -9.0), logT_sigma=0.5, patch=3.0,
            open_frac=0.4, T0=1.0 * MPa, cohesion=0.5 * MPa),
    # ---- background (power law)
    bg=dict(p21=0.8, alpha=2.3, lmin=1.0, lmax=40.0, logT=(-11.0, 0.6), sealed=0.3),
    # ---- damage zones: active p21(d) = peak * exp(-|d|/beta), power-law lengths
    dz=dict(peak={'S3': 1.5, 'S1': 0.8}, beta=1.5, alpha=2.5, lmin=0.5, lmax=8.0,
            logT_core={'S3': -7.5, 'S1': -9.0}, logT_slope=1.19, logT_sigma=0.8,
            sealed={'S3': 0.2, 'S1': 0.5}),
    sealed=dict(logT=-15.0, T0=1.0 * MPa, cohesion=0.5 * MPa),
    aperture_length_corr=False,     # scenario 3: aperture tied to length only (T ~ l^1.5, no scatter)
    breakdown=True,                 # scenario 2: False
    # ---- mechanics
    mech=dict(Kni=20e9, Vm_frac=0.9, friction=0.6, dilation_deg=5.0, G=20e9, nu=0.25, height=20.0),
    interaction='local', refine=1.0,
)


def T_to_b(T, fluid):
    return (12 * fluid.mu * np.asarray(T) / fluid.rho_g) ** (1 / 3)


GEN = os.environ.get('GEN', 'v15')
V15 = dict(bg=dict(p21=0.681, sealed=0.32), dz=dict(peak={'S1': 1.037, 'S3': 1.541}, beta={'S1': 0.638, 'S3': 1.023}, sealed={'S1': 0.09, 'S3': 0.02}),
           jitter=5.0, l0=0.15)
# pre-registered sensitivities (v15_prereg.md section 6) via environment; defaults = primary
if os.environ.get('V15_BG_P21'): V15['bg']['p21'] = float(os.environ['V15_BG_P21'])
if os.environ.get('V15_DZ_PEAK_S1'): V15['dz']['peak']['S1'] = float(os.environ['V15_DZ_PEAK_S1'])
if os.environ.get('V15_DZ_PEAK_S3'): V15['dz']['peak']['S3'] = float(os.environ['V15_DZ_PEAK_S3'])
if os.environ.get('V15_DZ_SEAL_S1'): V15['dz']['sealed']['S1'] = float(os.environ['V15_DZ_SEAL_S1'])   # 24 Dec 2026, descriptive test N1; default unchanged
_ANG = None
def _angles():
    """weighted in-section angles of OPEN logged fractures: background (> 2 m from the nearest S1/S3 pick), S1 and S3 (<= 2 m)."""
    global _ANG
    if _ANG is None:
        import pandas as _pd, pathlib as _pl
        f = _pl.Path(__file__).resolve().parents[2] / 'field_analysis' / 'gen_v15' / 'out' / 'picks_projected.csv'
        D = _pd.read_csv(f); D = D[D.type == 'Fracture']; w = (D.w * D.sx).values
        sel = dict(bg=(D.dperp > 2).values, S1=((D.dperp <= 2) & (D.fam == 'S1')).values, S3=((D.dperp <= 2) & (D.fam == 'S3')).values)
        _ANG = {k: (D.ang.values[m], w[m] / w[m].sum()) for k, m in sel.items()}
    return _ANG
def _draw_angles(rng, key, n):
    a, p = _angles()[key]; return (a[rng.choice(len(a), n, p=p)] + rng.normal(0, V15['jitter'], n)) % 180.0

def _seg(c, strike, l):
    a = np.radians(strike)
    h = 0.5 * l[:, None] * np.column_stack([np.sin(a), np.cos(a)])
    return np.column_stack([c - h, c + h])


def _unit(strike):
    a = np.radians(strike)
    return np.array([np.sin(a), np.cos(a)])


def build(cfg=CFG, wells=None, verbose=True):
    ss = np.random.SeedSequence(cfg['seed']).spawn(4)
    rng_dz, rng_bg, rng_core, rng_teeth = (np.random.default_rng(x) for x in ss)
    fluid = Fluid(); L = cfg['L']
    P = []

    def add(xy, logT, sealed, fault, dip, side, zone, coh, T0, pop, lat=None):
        n = len(xy)
        b = lambda v, dt=float: np.broadcast_to(v, n).astype(dt)
        P.append(dict(xy=xy, logT=b(logT), lat=b(logT if lat is None else lat), sealed=b(sealed, bool),
                      fault=b(fault, bool), dip=b(dip), side=b(side), zone=b(zone, int), coh=b(coh), T0=b(T0),
                      pop=np.array([pop] * n)))

    # ---- cores
    cores = []
    if cfg.get('cores_explicit'):          # site-specific section: (name, kind, p1, p2, strike, dip)
        cores = [(n, k, np.asarray(a, float), np.asarray(b, float), st, dp) for n, k, a, b, st, dp in cfg['cores_explicit']]
    else:
      s3 = cfg['S3']; t3 = _unit(s3['strike']); c3 = np.array(s3['through'])
      cores.append(('S3', 'S3', c3 - 2 * L * t3, c3 + 2 * L * t3, s3['strike'], s3['dip']))
      s1 = cfg['S1']; t1 = _unit(s1['strike']); n1 = np.array([-t1[1], t1[0]])
      for k in range(s1['n']):
        c = np.array([L / 2, L / 2]) + (k - (s1['n'] - 1) / 2) * s1['spacing'] * n1
        cores.append((f'S1.{k+1}', 'S1', c - 2 * L * t1, c + 2 * L * t1, s1['strike'], s1['dip']))
    for zi, (zn, kind, p1, p2, st, dip) in enumerate(cores):
        add(np.r_[p1, p2][None], -99, False, True, dip, 1, zi, 0.0, 0.0, 'core')

    # ---- damage zones
    dz = dict(cfg['dz'])
    if os.environ.get('DZ_ALPHA'): dz['alpha'] = float(os.environ['DZ_ALPHA'])   # v15 sensitivity S-b / S-c
    if os.environ.get('DZ_LMAX'): dz['lmax'] = float(os.environ['DZ_LMAX'])   # v16 pre-check (23 Dec): damage-zone maximum length; unset = unchanged
    lz_mean = _sample_lengths(rng_dz, 50000, dz['lmin'], dz['lmax'], dz['alpha']).mean()
    for zi, (zn, kind, p1, p2, st, dip) in enumerate(cores):
        t = (p2 - p1) / np.linalg.norm(p2 - p1); nrm = np.array([-t[1], t[0]])
        span = 1.5 * L
        pk, be = (V15['dz']['peak'][kind], V15['dz']['beta'][kind]) if GEN == 'v15' else (dz['peak'][kind], dz['beta'])
        n = int(2 * pk * be * span / lz_mean)
        d = rng_dz.exponential(be, n) * rng_dz.choice([-1, 1], n)
        s = rng_dz.uniform(-span / 2, span / 2, n)
        mid = 0.5 * (p1 + p2) + s[:, None] * t + d[:, None] * nrm
        l = _sample_lengths(rng_dz, n, dz['lmin'], dz['lmax'], dz['alpha'])
        u = rng_dz.uniform(size=n)
        if GEN == 'v15':
            strike = _draw_angles(rng_dz, kind, n)
        elif kind == 'S1':
            strike = np.where(u < 0.6, st + rng_dz.normal(0, 15, n), rng_dz.uniform(0, 180, n))
        else:
            strike = np.select([u < 0.5, u < 0.8], [45 + rng_dz.normal(0, 15, n), st + 70 + rng_dz.normal(0, 15, n)],
                               st + rng_dz.normal(0, 15, n))
        dips = np.clip(rng_dz.normal(72, 8, n), 40, 90)
        sealed = rng_dz.uniform(size=n) < (V15['dz']['sealed'][kind] if GEN == 'v15' else dz['sealed'][kind])
        logT = np.maximum(dz['logT_core'][kind] - dz['logT_slope'] * np.abs(d), cfg['bg']['logT'][0]) + \
            rng_dz.normal(0, dz['logT_sigma'], n)
        if cfg['aperture_length_corr']:
            logT = dz['logT_core'][kind] - 1.0 + 1.5 * np.log10(l / dz['lmin'])
        add(_seg(mid, strike, l), np.where(sealed, cfg['sealed']['logT'], logT), sealed, False, dips, 1, zi,
            np.where(sealed, cfg['sealed']['cohesion'], 0.0), np.where(sealed, cfg['sealed']['T0'], 0.0),
            'damage', lat=logT)

    # ---- optional 'teeth': short dead-end fractures hanging off the cores (comb-like storage)
    th = cfg.get('teeth')
    if th:
        for zi, (zn, kind, p1, p2, st, dip) in enumerate(cores):
            if kind not in th['kinds']: continue
            t = (p2 - p1) / np.linalg.norm(p2 - p1); span = 1.5 * L
            n = int(th['per_m'] * span)
            s_ = rng_teeth.uniform(-span / 2, span / 2, n)
            l = _sample_lengths(rng_teeth, n, th['lmin'], th['lmax'], th['alpha'])
            off = rng_teeth.uniform(-0.45, 0.45, n) * l          # always crosses the core
            strike = st + rng_teeth.choice([-1, 1], n) * rng_teeth.uniform(50, 90, n)
            ang = np.deg2rad(90 - strike); dvec = np.stack([np.cos(ang), np.sin(ang)], 1)
            mid = 0.5 * (p1 + p2) + s_[:, None] * t + off[:, None] * dvec
            logT = cfg['dz']['logT_core'][kind] + th['dlogT'] + rng_teeth.normal(0, th.get('logT_sigma', 0.5), n)
            add(_seg(mid, strike, l), logT, np.zeros(n, bool), False, np.clip(rng_teeth.normal(72, 8, n), 40, 90),
                1, zi, np.zeros(n), np.zeros(n), 'damage', lat=logT)

    # ---- background
    bg = cfg['bg']
    lb = np.minimum(_sample_lengths(rng_bg, 50000, bg['lmin'], bg['lmax'], bg['alpha']), L).mean()
    n = int((V15['bg']['p21'] if GEN == 'v15' else bg['p21']) * L**2 / lb)
    BB = 0.5 * bg['lmax'] if os.environ.get('BG_BUFFER', '0') == '1' else 0.0
    if BB > 0:   # centres also in a buffer of lmax/2 at the same density: no fracture-density deficit near the edges
        n = int(round(n * (L + 2 * BB)**2 / L**2))
    l = _sample_lengths(rng_bg, n, bg['lmin'], bg['lmax'], bg['alpha'])
    c = rng_bg.uniform(-BB, L + BB, (n, 2))
    u = rng_bg.uniform(size=n)
    strike = np.select([u < 0.45, u < 0.8], [60 + rng_bg.normal(0, 15, n), 140 + rng_bg.normal(0, 15, n)],
                       rng_bg.uniform(0, 180, n))
    if GEN == 'v15': strike = _draw_angles(rng_bg, 'bg', n)
    sealed = rng_bg.uniform(size=n) < (V15['bg']['sealed'] if GEN == 'v15' else bg['sealed'])
    logT = rng_bg.normal(*bg['logT'], n)
    if cfg['aperture_length_corr']:
        logT = bg['logT'][0] - 0.5 + 1.5 * np.log10(l / bg['lmin'])
    if os.environ.get('BG_SEMICORR', '0') == '1':   # semicorrelated T-size law (Follin et al. 2007; Zou & Cvetkovic 2020): log T = log(a L^0.8) + 0.7 N(0,1)
        logT = bg['logT'][0] + 0.8 * np.log10(l / bg['lmin']) + 0.7 * rng_bg.normal(0, 1, n)
    add(_seg(c, strike, l), np.where(sealed, cfg['sealed']['logT'], logT), sealed, False,
        np.clip(rng_bg.normal(72, 8, n), 40, 90), 1, -1,
        np.where(sealed, cfg['sealed']['cohesion'], 0.0), np.where(sealed, cfg['sealed']['T0'], 0.0),
        'background', lat=logT)

    # ---- optional explicit extra fractures (site model: packed borehole intervals as line sources)
    n_before_extra = sum(len(p['xy']) for p in P)
    for ex in cfg.get('extra_fracs', []):
        add(np.asarray(ex['xy'], float)[None], ex['logT'], bool(ex.get('sealed', False)), False, 90.0, 1, -1, 0.0, 0.0, ex.get('pop', 'borehole'))   # 25 Dec: optional sealed flag
    cat = lambda k: np.concatenate([p[k] for p in P])
    xy, keep = clip_xy(cat('xy'), L)
    if wells:
        newidx = np.cumsum(keep) - 1
        wells = {k: ((v[0], v[1], int(newidx[n_before_extra + int(v[2][1:])])) if len(v) == 3 and isinstance(v[2], str) else v) for k, v in wells.items()}
    fr = Fractures(xy[keep], np.ones(keep.sum()), cat('sealed')[keep], cat('fault')[keep], L,
                   dip=cat('dip')[keep], dip_side=cat('side')[keep], cohesion=cat('coh')[keep],
                   T0=cat('T0')[keep], zone=cat('zone')[keep])
    pop = cat('pop')[keep]; logT_f = cat('logT')[keep]; lat_f = cat('lat')[keep]
    fr.dip_side[:] = 1.0

    net = build_network(fr, wells=wells or {}, refine=cfg['refine'], prune=True)
    kept = net.kept; fr = net.fr; pop = pop[kept]; logT_f = logT_f[kept]; lat_f = lat_f[kept]
    core_fid = {zn: int(np.flatnonzero(fr.is_fault & (fr.zone == zi))[0]) for zi, (zn, *_) in enumerate(cores)}

    # ---- segment-level properties: patchy / heterogeneous cores
    fid = net.seg_fid
    seg_logT = logT_f[fid].copy(); seg_lat = lat_f[fid].copy()
    seg_sealed = fr.sealed[fid].copy(); seg_coh = fr.cohesion[fid].copy(); seg_T0 = fr.T0[fid].copy()
    for zn, f in core_fid.items():
        kind = zn[:2]; c = cfg[kind]; m = fid == f
        patch = np.floor(net.seg_tmid[m] * fr.length[f] / c['patch']).astype(int)
        npch = patch.max() + 1
        base = c['logT'] if kind == 'S3' else rng_core.uniform(*c['logT'])
        dl = rng_core.normal(0, c['logT_sigma'], npch)
        if c.get('logT_tail'): dl = dl - rng_core.exponential(c['logT_tail'], npch)   # power-law tail of tight patches
        lt = base + dl[patch]
        op = (rng_core.uniform(size=npch) < c['open_frac'])[patch]
        if c.get('gap_logT') is not None:      # closed patches = conductive constrictions, not sealed
            gl = c['gap_logT'] + rng_core.normal(0, 0.5, npch)[patch]
            seg_logT[m] = np.where(op, lt, gl); seg_lat[m] = lt; seg_sealed[m] = False
            seg_T0[m] = 0.0; seg_coh[m] = 0.0
        else:
            seg_logT[m] = np.where(op, lt, cfg['sealed']['logT']); seg_lat[m] = lt; seg_sealed[m] = ~op
            seg_T0[m] = np.where(op, c.get('T0', 0.0), cfg['sealed']['T0'])
            seg_coh[m] = np.where(op, c.get('cohesion', 0.0), cfg['sealed']['cohesion'])
    # ---- optional: stimulated intervals take their measured pre-stimulation transmissivity
    #      (Krietsch et al. 2020): open (testable) core segments within half an interval of the patch
    if cfg.get('patch_T') and wells:
        mid_s = 0.5 * (net.nodes[net.seg_i] + net.nodes[net.seg_j]); corem = fr.is_fault[fid]
        for nm, (T_i, Lint) in cfg['patch_T'].items():
            if nm not in wells: continue
            m = corem & (np.hypot(*(mid_s - np.array(wells[nm][:2])).T) <= Lint / 2 + 1e-9)
            seg_logT[m] = np.log10(T_i); seg_lat[m] = np.maximum(seg_lat[m], np.log10(T_i))
            seg_sealed[m] = False; seg_T0[m] = 0.0; seg_coh[m] = 0.0
    net.seg_sealed, net.seg_cohesion, net.seg_T0 = seg_sealed, seg_coh, seg_T0

    # ---- stress
    far = tensor_from_principal(*cfg['far']) * MPa
    near0 = tensor_from_principal(*cfg['near']) * MPa
    if cfg['uniform_stress']:
        stress = StressField3D(far)
    else:
        stress = StressField3D(far, {k: set_sigma3(near0, v) for k, v in cfg['sigma3_near'].items()},
                               [(*p1, *p2, kind) for zn, kind, p1, p2, *_ in cores], cfg['stress_decay'])
    mech = FractureMechanics(**cfg['mech'])
    mid = 0.5 * (net.nodes[net.seg_i] + net.nodes[net.seg_j])
    sn, _ = resolve(stress, mid, net.tangent[fid], fr.dip[fid], fr.dip_side[fid])
    if cfg.get('patch_jack') and wells:   # interval opens at its measured jacking pressure
        corem = fr.is_fault[fid]; msk = np.zeros(len(sn), bool); val = sn.copy()
        for nm, (pj, Lint) in cfg['patch_jack'].items():
            if nm not in wells: continue
            Rj = max(Lint / 2, cfg.get('R_jack', 0.0))
            mm = corem & (np.hypot(*(mid - np.array(wells[nm][:2])).T) <= Rj + 1e-9)
            msk |= mm; val[mm] = np.minimum(val[mm], pj * MPa)
        sn = np.where(msk, val, sn); net.seg_sn_override = (msk, val[msk])
    if cfg.get('latent_memory'):   # breakdown aperture partly remembers the pre-stimulation transmissivity
        mm = cfg['latent_memory']; sl = net.seg_sealed
        seg_lat = np.where(sl, (1 - mm) * seg_lat + mm * seg_logT, seg_lat)
    if cfg.get('T_cap'):           # zone-specific natural ceiling (Brixel et al. 2020a single-fracture ranges)
        tc = cfg['T_cap']; popf = np.asarray(pop)[fid]
        Tcap = np.where(fr.is_fault[fid], tc['core'], np.where(popf == 'background', tc['background'], tc['damage']))
        net.seg_b_cap = np.maximum(T_to_b(Tcap, fluid), T_to_b(10**seg_logT, fluid))
    net.seg_b0 = bb_invert(T_to_b(10**seg_logT, fluid), sn - cfg['p0'], mech)
    net.seg_b_latent = bb_invert(T_to_b(10**seg_lat, fluid), sn - cfg['p0'], mech)
    model = HMModel(net, stress, mech, fluid, p0=cfg['p0'], interaction=cfg['interaction'],
                    breakdown=cfg['breakdown'], stress_transfer=cfg.get('stress_transfer', True), verbose=False)
    info = dict(cores=cores, core_fid=core_fid, pop=pop, seg_logT=seg_logT)
    if verbose:
        print(f"{len(fr)} fractures, {len(net.nodes)} nodes, {len(net.seg_i)} segments")
    return model, info


def statistics(model, info, cfg=CFG):
    """Power-law and density statistics of the generated (clipped, pruned) network."""
    fr, L = model.net.fr, cfg['L']
    out = {}
    for popn in ('background', 'damage', 'core'):
        m = info['pop'] == popn
        l = fr.length[m]
        op = m & ~fr.sealed
        out[popn] = dict(n=int(m.sum()), p21=float(l.sum() / L**2),
                         p=float(percolation_parameter(l, L)),
                         p_open=float(percolation_parameter(fr.length[op], L)),
                         l_min=float(l.min()) if m.any() else np.nan, l_max=float(l.max()) if m.any() else np.nan)
    out['all_open_p'] = float(percolation_parameter(fr.length[~fr.sealed & ~fr.is_fault], L))
    return out


def preview(model, info, path, title='Conceptual ISC-like DFN (40 m × 40 m)', cfg=CFG):
    import matplotlib.pyplot as plt, matplotlib.collections as mc
    from matplotlib.colors import LogNorm
    net, fr = model.net, model.net.fr
    b, _ = model.ambient_state(); T = model.T_field(b)
    lines = np.stack([net.nodes[net.seg_i], net.nodes[net.seg_j]], 1)
    sealed = net.seg_sealed; core = fr.is_fault[net.seg_fid]
    fig, ax = plt.subplots(1, 3, figsize=(19, 6.3), gridspec_kw=dict(width_ratios=[1, 1, 0.8]))
    norm = LogNorm(1e-12, 1e-6)
    a = ax[0]
    a.add_collection(mc.LineCollection(lines[sealed & ~core], colors='0.82', lw=0.7))
    m = ~sealed & ~core
    lc = mc.LineCollection(lines[m], array=np.clip(T[m], 1e-12, 1e-6), cmap='viridis', norm=norm, lw=0.9)
    a.add_collection(lc)
    for zn, f in info['core_fid'].items():
        mm = (net.seg_fid == f)
        a.add_collection(mc.LineCollection(lines[mm & ~sealed], colors='#f47230' if zn[:2] == 'S1' else '#00b894', lw=3))
        a.add_collection(mc.LineCollection(lines[mm & sealed], colors='k', lw=1.2, linestyles=(0, (2, 2))))
    a.set_title(f'{title}\ncolour: in-situ T; grey: sealed', loc='left', fontsize=11)
    fig.colorbar(lc, ax=a, shrink=0.75, label='T [m²/s]')
    a = ax[1]
    for popn, c in {'background': '#9c9c9c', 'damage': '#257de0'}.items():
        mm = info['pop'][net.seg_fid] == popn
        a.add_collection(mc.LineCollection(lines[mm], colors=c, lw=0.8, label=popn))
    for zn, f in info['core_fid'].items():
        mm = net.seg_fid == f
        a.add_collection(mc.LineCollection(lines[mm & ~sealed], colors='#f47230' if zn[:2] == 'S1' else '#00b894', lw=3))
        a.add_collection(mc.LineCollection(lines[mm & sealed], colors='k', lw=1.2, linestyles=(0, (2, 2))))
        seg = lines[mm]; xy = seg[int(0.12 * len(seg))].mean(0)
        a.annotate(zn + ('-type' if zn == 'S3' else ''), xy, fontsize=9, bbox=dict(fc='white', ec='none', alpha=0.8))
    a.plot([], [], color='#00b894', lw=3, label='S3-type core (continuous)')
    a.plot([], [], color='#f47230', lw=3, label='S1-type core, open patches')
    a.plot([], [], color='k', lw=1.2, ls=(0, (2, 2)), label='sealed core gaps')
    a.legend(fontsize=8, loc='lower right')
    a.set_title('Populations', loc='left', fontsize=11)
    for a in ax[:2]:
        a.set_xlim(0, cfg['L']); a.set_ylim(0, cfg['L']); a.set_aspect('equal')
        a.set_xlabel('x [m]'); a.set_ylabel('y [m]')
        for s in ('top', 'right'): a.spines[s].set_visible(False)
    a = ax[2]
    for popn, c, cf in (('background', '#9c9c9c', cfg['bg']), ('damage', '#257de0', cfg['dz'])):
        l = np.sort(fr.length[info['pop'] == popn])
        ccdf = 1 - np.arange(len(l)) / len(l)
        a.loglog(l, ccdf, '.', ms=3, color=c, label=f"{popn} (n = {len(l)})")
        ll = np.geomspace(cf['lmin'], cf['lmax'], 20)
        a.loglog(ll, (ll / cf['lmin'])**(1 - cf['alpha']), '--', color=c, lw=1,
                 label=f"n(l) ∝ l^-{cf['alpha']} (CCDF slope {1 - cf['alpha']:.1f})")
    a.set_xlabel('trace length l [m]'); a.set_ylabel('P(L ≥ l)')
    a.set_title('Generated length distributions\n(after clipping and pruning)', loc='left', fontsize=11)
    a.grid(alpha=0.3, which='both'); a.legend(fontsize=8)
    for s in ('top', 'right'): a.spines[s].set_visible(False)
    fig.tight_layout()
    fig.savefig(path, dpi=130, bbox_inches='tight')
    plt.close(fig)


if __name__ == '__main__':
    model, info = build()
    for k, v in statistics(model, info).items():
        print(k, v)
    preview(model, info, '/mnt/user-data/outputs/concept_dfn_preview.png')
