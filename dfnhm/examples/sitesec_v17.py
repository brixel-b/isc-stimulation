"""sitesec_v17 (30 Dec 2026; v16u9, Bernard 08:46-08:49) = sitesec_v16 with ONE addition, off unless asked:
LINK_FILE = JSON with 'pieces': fixed OPEN fractures (pop 'damage', not sealed) added after the generated ones, coordinates in the
site_geom section frame (SHIFT added here, as for the interval segments). Used for the S3.1-S3.2 linking fracture logged in inj2p4
(INJ2 23.14 m, 058/53), which ends on both S3 cores. Its transmissivity follows the existing rules (M14 trend, then the inj2p4 interval
conditioning shared by all fractures crossing the interval). Random draws are unchanged (extra fractures are added after them).
Unset LINK_FILE reproduces sitesec_v16 exactly.
"""
"""sitesec_v16 (29 Dec 2026, gk9c_prereg.md; audit pass 2 MA3 and MA2) = sitesec_v15 with two additions, both off unless asked:
(a) IV_T0=refit_v2: the pre-stimulation T of the six stimulated intervals (inj1p1-5, inj2p1) used for the interval conditioning is the
    same-method pulse-test refit of out/gains_prepost_v2.csv (selection "rule", measured compliance), so that the model baseline and the
    gain targets share one pre value; the other intervals keep data/aperture_all_intervals.csv (JGR). Unset reproduces sitesec_v15.
(b) S['ivzone'][k][f] = sub-cells of fracture f conditioned for interval k (within R_INT, nearest-interval rule), S['ivnf'][k] = number of
    fractures sharing T0 at k; used by scen_v28 to renormalise the conditioning over the open fractures in pre' (MA2). Pure bookkeeping.
"""
"""sitesec_v15 = sitesec_v14 + (a) generator concept_model_v15 (GEN, default v15) and (b) SEALED_IMP (default 1 with GEN=v15): sealed
fractures impermeable (log T -15) and excluded from the interval conditioning. GEN=v13 SEALED_IMP=0 IV_NEAREST=0 reproduces sitesec_v14. (c) IV_NEAREST (default 1): overlapping interval
conditioning zones split by nearest interval.
Pre-registration v15_prereg.md (tag v15-prereg-20261213). Original docstring follows.
"""
"""sitesec_v14 = sitesec_v13 with ONE change (13 Dec 2026, Bernard 11:35 option 2): interval conditioning in shifted units (IV_COND).
IV_COND=raw reproduces v13 exactly.
"""
"""v13 (12 Dec 2026): copy of sitesec.py (frozen) + M14_EPS_LAMBDA (mesh-independent support of the M14 scatter, NUM1 follow-up).
Site-specific 2D DFN in the plane of the INJ/PRP boreholes (Grimsel ISC): real interval positions, the six S1/S3 fault
traces, measured pre-stimulation interval transmissivities (Brixel pulse tests), field cross-hole protocol for the 7 field
sources, the 36 field links compared one by one. Stimulations applied sequentially (HS2, HS4, HS5, HS3, HS8, HS1).
Env: ALPHA (fault-zone T scale), SS_M (matrix specific storage, 1/m), RATE_FAC, OPEN_MODE (random | events), R_INT."""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]  # project root
import os, sys, copy, json, pickle, time, numpy as np, pandas as pd
os.environ.setdefault('OMP_NUM_THREADS', '1')
from multiprocessing import Pool
import concept_campaign as cc, kinematic as K, concept_model_v15 as CM, importlib as _il; PD = _il.import_module(os.environ.get('PROTO_DOMAIN', 'proto_domain'))   # v13: PROTO_DOMAIN=proto_domain_v13
from dfnhm.model import HMModel
from dfnhm.mechanics import barton_bandis, bb_invert
G = json.load(open(str(_ROOT / "dfnhm") + '/field/site_geom.json'))
DATA = str(_ROOT / "data") + ''
A = pd.read_csv(f'{DATA}/aperture_all_intervals.csv', index_col=0); LINKS = pd.read_csv(f'{DATA}/cri_paired_D.csv')
DELTA = float(os.environ.get('DELTA', 80e-6)); EV_DIST = float(os.environ.get('EV_DIST', 1.0)); R_NEAR, LAM_SN = 1.5, 3.0
ALPHA = float(os.environ.get('ALPHA', 1)); SS_M = float(os.environ.get('SS_M', 0)); FAC = float(os.environ.get('RATE_FAC', 1))
OPEN_MODE = os.environ.get('OPEN_MODE', 'random'); R_INT = float(os.environ.get('R_INT', 2.0))
BG = float(os.environ.get('BG', 1))            # background-fracture T scale
BC = os.environ.get('BC', 'edge')            # edge: p0 on the domain edge | tunnel: drained GTS tunnels (dp = 0), no-flow edge
COND = os.environ.get('COND', '0') == '1'
SEG_RULES = os.environ.get('SEG_RULES', '0') == '1'   # v6: stimulation-rule distances from the whole interval segment (not its midpoint)
LINE = os.environ.get('LINE', '1') == '1'   # packed intervals as line sources along the projected borehole (real interval length)   # condition the 2-5 m ring around each field source on the measured source overpressure
SUB = os.environ.get('SUB', '1') == '1'; DS = float(os.environ.get('SUB_DS', 0.05))   # sub-cell length for mesh-independent rules
R_RING, TUN_BUF = 5.0, float(os.environ.get('TUN_BUF', 1.5)); TUN_SKIN = float(os.environ.get('TUN_SKIN', 0.0)); SKIN_W = float(os.environ.get('SKIN_W', 0.5)); L = float(os.environ.get('SITE_L', 80))
F_OPEN, F_CLOSE, CLOSE_LOG = float(os.environ.get('F_OPEN', 0.25)), float(os.environ.get('F_CLOSE', 0.35)), (0.2, 1.1)
QC_TOL = 1e-4
# ---- PROTOCOL v8 (rev 1, 3 Dec 2026): patch opening set from the pulse tests; no event opening, no random closure.
LAM = float(os.environ.get('LAM', 0))            # decay length along the stimulated zone beyond R_NEAR (0 = patch only)
DSCALE = float(os.environ.get('DSCALE', 1))      # fraction of the pulse-test aperture gain to reproduce (0.5 = halved sensitivity)
HS1Z = os.environ.get('HS1Z', '')                # sensitivity: zone of the HS1 patch (viewer name, e.g. S1.2); default = STRUCT
V8_TOL = 2e-6                                    # [m] tolerance on the interval hydraulic aperture
# ---- PROTOCOL v9 (M14, 3 Dec 2026): fracture T from the field off-fault trend (Bernard's pulse tests), one overall calibrated log shift.
TSTRUCT = os.environ.get('TSTRUCT', 'v7')                         # 'v7' = ALPHA/BG multipliers; 'm14' = distance-based structure
M14_A, M14_B = float(os.environ.get('M14_A', -9.4)), float(os.environ.get('M14_B', -2.4))   # log T = A + B log x (x in m, perpendicular, 3D)
M14_SIG = float(os.environ.get('M14_SIG', 1.9))                  # scatter about the trend (log10), drawn once per fracture segment
_lam = os.environ.get('M14_EPS_LAMBDA')                            # 12 Dec: support of the M14 scatter. unset/'segment' = legacy (per
M14_EPS_LAMBDA = None if _lam in (None, '', 'segment') else (np.inf if _lam == 'fracture' else float(_lam))   # mesh segment); 'fracture'; or lambda [m]


def m14_eps_field(net, smid, sid, sd, lam):
    """standard-normal scatter per sub-cell, constant on arc-length bins of width lam along each fracture (lam = inf: per fracture).
    Seeded per (network seed, 915, fracture id): independent of the mesh, of other fractures and of the order of construction."""
    fid = net.seg_fid[sid]; xy = np.asarray(net.fr.xy, float); a = xy[fid, :2]; d = xy[fid, 2:] - a
    s_ = np.sum((smid - a) * d, 1) / np.maximum(np.linalg.norm(d, axis=1), 1e-12)          # arc length from the fracture's first end
    eps = np.empty(len(sid))
    for f in np.unique(fid):
        m = fid == f; g = np.random.default_rng([sd, 915, int(f)])
        if not np.isfinite(lam): eps[m] = g.normal(); continue
        k = np.floor(s_[m] / lam).astype(int); k = np.clip(k, 0, None); eps[m] = g.normal(size=int(k.max()) + 1)[k]
    return eps
M14_CORE = {'S1': float(os.environ.get('M14_CORE_S1', -8.6)), 'S3': float(os.environ.get('M14_CORE_S3', -7.7))}   # shear-zone intervals, medians
M14_CORE_SIG = float(os.environ.get('M14_CORE_SIG', 1.41))       # pooled S1+S3 scatter of the shear-zone intervals
M14_FLOOR, M14_CAP, M14_XMIN = -13.5, -5.4, 0.05                 # lowest / highest measured interval log T; minimum distance (m)
M14_X2D = {'S1': 1.04, 'S3': 1.01}                               # in-plane distance / perpendicular 3D distance (fault vs model-plane orientation)
M14_SHIFT = float(os.environ.get('M14_SHIFT', 0.0))              # overall log10 shift (2D connectivity + single-hole/cross-hole scale effect), calibrated
IV_COND = os.environ.get('IV_COND', 'shifted')   # v14 (13 Dec 2026): interval cells conditioned to the measured pulse T x 10^M14_SHIFT ('shifted'), i.e. in the
SEALED_IMP = os.environ.get('SEALED_IMP', '1' if os.environ.get('GEN', 'v15') == 'v15' else '0') == '1'   # v15: sealed fractures carry no flow
T_SEALED = 1e-15
                                                 # same units as every other cell; 'raw' = v13 behaviour (unshifted -> ~2 m choke at every interval, +2.7 log)
BH_STORE = os.environ.get('BH_STORE', 'model')   # model (v4: matrix share on borehole segments) | field (interval compliance C_IV)
C_IV = float(os.environ.get('C_IV', 1e-10))        # [m3/Pa] packed-interval compliance (~20 L, c ~ 5e-9 1/Pa)
SM_DIST = os.environ.get('SM_DIST', 'length')    # length (v4: per metre of fracture) | area (per unit rock area)
SM_CELL = float(os.environ.get('SM_CELL', 2.0))
DT_PER_DEC = int(os.environ.get('DT_PER_DEC', 12))
if DT_PER_DEC != 12:
    import dfnhm.model as _dm
    PD.decade_grid = lambda a, b, n=12, _g=_dm.decade_grid: _g(a, b, DT_PER_DEC)
TAPER_R = float(os.environ.get('TAPER_R', 0))   # >0: fault-zone T factor fades out between TAPER_R and TAPER_R+10 m from the array centre
ORDER = ['HS2', 'HS4', 'HS5', 'HS3', 'HS8', 'HS1']
INJ = dict(HS2='inj1p1', HS3='inj1p2', HS5='inj1p3', HS4='inj1p4', HS8='inj1p5', HS1='inj2p1')
PJ2 = dict(HS2=4.9, HS4=7.1, HS5=6.9, HS3=4.8, HS8=5.4, HS1=5.6)
R90 = dict(HS4=3.1, HS2=7.2, HS3=9.6, HS5=11.3, HS8=12.1, HS1=15.1)
FNAMES = ['S1.0', 'S1.1', 'S1.2', 'S1.3', 'S3.1', 'S3.2']
STRUCT = dict(inj1p1='S1.2', inj1p2='S1.1', inj1p3='S3.2', inj1p4='S3.1', inj1p5='S1.0', inj2p1='S1.3', inj2p2='S1.1', inj2p3='S3.2',
              inj2p4=None, inj2p5='S3.1', prp1p1=None, prp1p2='S3.2', prp1p3='S3.1', prp2p1='S1.3', prp2p2='S3.1', prp3p1='S1.1', prp3p2='S3.1')
IVS = list(STRUCT)
pts = np.array([G['intervals'][k] for k in IVS]); SHIFT = np.array([L / 2, L / 2]) - 0.5 * (pts.min(0) + pts.max(0))
XY = {k: np.array(G['intervals'][k]) + SHIFT for k in IVS}
EV = {h: (np.array(v) + SHIFT if len(v) else np.zeros((0, 2))) for h, v in G['events'].items()}
T0_IV = {k: 10 ** (A.loc[k, 'logk0'] - A.loc[k, 'dk']) for k in A.index}; T0_IV['inj2p4'] = float(os.environ.get('T_INJ2P4', 5e-6))   # Brixel 2020b Table 1: > 5e-6 (a lower bound); env T_INJ2P4 to calibrate
if os.environ.get('IV_T0') == 'refit_v2':   # v16 (a)
    _g2 = pd.read_csv(str(_ROOT / "dfnhm") + '/examples/out/gains_prepost_v2.csv'); _g2 = _g2[(_g2.selection == 'rule') & (_g2.compliance == 'measured')]
    for _r in _g2.itertuples(): T0_IV[_r.interval] = 10 ** float(_r.logT_pre)
    T0_SOURCE = {k: ('refit_v2' if k in set(_g2.interval) else 'jgr') for k in T0_IV}
else:
    T0_SOURCE = {k: 'jgr' for k in T0_IV}
TUN = [np.array(sg) for t in json.load(open(str(_ROOT / "dfnhm") + '/field/tunnel_section.json')) for sg in t['segs']]
IC = pd.read_csv(str(_ROOT / "data") + '/ISC_interval_coordinates.csv'); IC = IC[IC.kind == 'monitoring']; IC['key'] = IC.interval.str.replace('.', '', regex=False).str.lower()
_pr = lambda X: np.c_[(np.atleast_2d(X) - np.array(G['c0'])) @ np.array(G['Vt'])[1], -(np.atleast_2d(X) - np.array(G['c0'])) @ np.array(G['Vt'])[0]]
IVSEG = {r.key: (_pr([r.x_top, r.y_top, r.z_top])[0] + SHIFT, _pr([r.x_bot, r.y_bot, r.z_bot])[0] + SHIFT) for r in IC.itertuples() if r.key in STRUCT}
WIN = os.environ.get('FIT_WINDOWS', '1') == '1'
if WIN: PD.WINDOWS.update({(r.source, r.obs): float(r.window_s) for r in LINKS.itertuples()})
if PD.FIT_PROTO == 'v13':   # v7: field noise of the same link/campaign for detection (protocol v1.3)
    PD.SIGMA.update({(r.source, r.obs, r.campaign): float(r.sigma) for r in pd.read_csv(f'{DATA}/field_sigma_v13.csv').dropna(subset=['sigma']).itertuples()})
SAVE_CURVES = os.environ.get('SAVE_CURVES', '0') == '1'; CURVES = {}
SRCDP = {s_: (float(g.src_dp_pre.iloc[0]) * 1e3, float(g.src_dp_post.iloc[0]) * 1e3) for s_, g in LINKS.groupby('source')}
PD.SRC_DP_TARGET.update(SRCDP)
SRC = {}
for s_, g in LINKS.groupby('source'): SRC[s_] = (s_, float(g.Qpre.iloc[0]), float(g.Qpost.iloc[0]), float(g.window_s.max()))

def cores():
    out = []
    for n in FNAMES:
        f = G['faults'][n]; c = np.array(f['c']) + SHIFT; t = np.array(f['t'])
        out.append((n, n[:2], c - 2 * L * t, c + 2 * L * t, float(np.degrees(np.arctan2(t[0], t[1]))), 71.0 if n[:2] == 'S3' else 75.0))
    return out

def setup(sd):
    cfg = copy.deepcopy(CM.CFG); cfg.update(copy.deepcopy(cc.SCENARIOS[K.NET])); cfg['seed'] = sd; cfg['interaction'] = 'local'
    if os.environ.get('BG_P21'): cfg['bg']['p21'] = float(os.environ['BG_P21'])        # v6 structural variants (background population only)
    if os.environ.get('BG_ALPHA'): cfg['bg']['alpha'] = float(os.environ['BG_ALPHA'])
    cfg['L'] = L; cfg['stress_transfer'] = False; cfg['cores_explicit'] = cores(); cfg['refine'] = float(os.environ.get('SITE_DX', cfg['refine']))
    if LINE:
        cfg['extra_fracs'] = [dict(xy=np.r_[IVSEG[k][0], IVSEG[k][1]], logT=-2.0, pop='borehole') for k in IVS]
        wells = {k: (*(0.5 * (IVSEG[k][0] + IVSEG[k][1])), f'x{j}') for j, k in enumerate(IVS)}
    else:
        wells = {k: ((*XY[k], FNAMES.index(STRUCT[k])) if STRUCT[k] else tuple(XY[k])) for k in IVS}
    if os.environ.get('BRIDGE_FILE'):   # 25 Dec 2026, descriptive test item 4: fixed extra (sealed) fractures; default off
        cfg['extra_fracs'] = list(cfg.get('extra_fracs', [])) + [dict(xy=np.asarray(b['xy'], float), logT=-15.0, pop='background', sealed=True) for b in json.load(open(os.environ['BRIDGE_FILE']))['pieces']]
    if os.environ.get('LINK_FILE'):   # v17 (30 Dec 2026): fixed OPEN linking fractures (site_geom frame + SHIFT); default off
        cfg['extra_fracs'] = list(cfg.get('extra_fracs', [])) + [dict(xy=np.r_[np.asarray(b['xy'], float)[:2] + SHIFT, np.asarray(b['xy'], float)[2:] + SHIFT], logT=float(b.get('logT', -8.0)), pop=b.get('pop', 'damage'), sealed=False) for b in json.load(open(os.environ['LINK_FILE'], encoding='utf-8'))['pieces']]
    model, info = CM.build(cfg, wells=wells, verbose=False)
    model = HMModel(model.net, model.stress, model.mech, model.fluid, p0=cfg['p0'], interaction='local', stress_transfer=False, verbose=False)
    net, fl, mech = model.net, model.fluid, model.mech
    b_amb, _ = model.ambient_state(); b_amb = b_amb.copy()
    pop = np.asarray(info['pop'])[net.seg_fid]; core = net.fr.is_fault[net.seg_fid]; bh = pop == 'borehole'; fz = ((pop != 'background') | core) & ~bh
    rc = np.hypot(*(0.5 * (net.nodes[net.seg_i] + net.nodes[net.seg_j]) - np.array([L / 2, L / 2])).T); taper = np.clip((rc - TAPER_R) / 10.0, 0, 1) if TAPER_R > 0 else 0.0
    b_amb = np.where(fz, b_amb * (ALPHA ** (1 - taper)) ** (1 / 3), b_amb); b_amb = np.where(~fz & ~bh, b_amb * BG ** (1 / 3), b_amb); B_BH = K.T_to_b(1e-2, fl)
    mid = 0.5 * (net.nodes[net.seg_i] + net.nodes[net.seg_j])
    dist = {k: np.hypot(*(mid - net.nodes[net.wells[k]]).T) for k in IVS}
    snap = {k: float(np.hypot(*(net.nodes[net.wells[k]] - XY[k]))) for k in IVS}
    sn = model.sn_seg - model.p0
    for h, k in INJ.items():
        w = np.where(core, np.exp(-dist[k] / LAM_SN), 0.0); sn = sn + (PJ2[h] * 1e6 - model.p0 - sn) * w
    sn = np.maximum(sn, 1e5); b_ins = b_amb.copy(); intv = {}; ivgeo = {}
    for k in IVS:
        if LINE:   # fractures that geometrically intersect this interval's borehole segment share the measured interval T equally
            w = net.wells[k]; fb = np.unique(net.seg_fid[bh & ((net.seg_i == w) | (net.seg_j == w))])        # this interval's own borehole fracture
            on_b = np.isin(net.seg_fid, fb); bnodes = np.unique(np.r_[net.seg_i[on_b], net.seg_j[on_b]])
            cross = ~bh & (np.isin(net.seg_i, bnodes) | np.isin(net.seg_j, bnodes))                              # segments meeting it = true intersections
            xn = {}
            for sg in np.where(cross)[0]:
                nn = net.seg_i[sg] if net.seg_i[sg] in bnodes else net.seg_j[sg]; xn.setdefault(int(net.seg_fid[sg]), set()).add(int(nn))
            if SEALED_IMP: xn = {f: v for f, v in xn.items() if not net.fr.sealed[f]}   # v15: the measured T is shared by open fractures only
            fids = np.array(sorted(xn)); xn = {f: np.array(sorted(v)) for f, v in xn.items()}
            near = np.zeros(len(mid), bool)
            for f, nn in xn.items():
                sel = net.seg_fid == f; near[sel] |= np.min([np.hypot(*(mid[sel] - net.nodes[q]).T) for q in nn], 0) <= R_INT
            intv[k] = near
            if k in T0_IV and len(fids): b_ins[intv[k]] = K.T_to_b(T0_IV[k] / len(fids), fl)
            ivgeo[k] = (fids, xn)
        else:
            nd = net.wells[k]; fids = np.unique(net.seg_fid[(net.seg_i == nd) | (net.seg_j == nd)])   # point source: fractures through the source node share the measured T
            if SEALED_IMP: fids = fids[~net.fr.sealed[fids]]
            intv[k] = np.isin(net.seg_fid, fids) & (dist[k] <= R_INT)
            if k in T0_IV and len(fids): b_ins[intv[k]] = K.T_to_b(T0_IV[k] / len(fids), fl)
            ivgeo[k] = (fids, {int(f): np.array([nd]) for f in fids})
    b_ins[bh] = B_BH; sn = np.where(bh, 1e5, sn)
    s_m = SS_M / fl.rho_g * (L * L) / net.seg_len.sum()
    if SM_DIST == 'area':   # matrix storage per unit ROCK AREA: per-length share = Ss/(rho g) / local fracture-length density (2 m cells)
        midp = 0.5 * (net.nodes[net.seg_i] + net.nodes[net.seg_j]); cell = np.floor(midp / SM_CELL).astype(int)
        key = cell[:, 0] * 100000 + cell[:, 1]; nb = ~bh
        _, inv = np.unique(key, return_inverse=True); p21 = np.bincount(inv, np.where(nb, net.seg_len, 0.0)) / SM_CELL**2
        s_m = np.where(nb, SS_M / fl.rho_g / np.maximum(p21[inv], 1e-12), 0.0)
    if BH_STORE == 'field':  # packed interval = borehole segments: field-like interval compliance, no matrix share
        s_m = np.broadcast_to(s_m, net.seg_len.shape).astype(float).copy(); s_m[bh] = 0.0
        for f in np.unique(net.seg_fid[bh]):
            mk = bh & (net.seg_fid == f); s_m[mk] = C_IV / cc.H / net.seg_len[mk].sum()
    drained = None
    if BC in ('faultnoflow', 'noflow'):     # fault-core ends closed (rest of edge at p0) | whole edge closed
        outer = np.asarray(net.outer_nodes)
        cn = np.unique(np.r_[net.seg_i[core], net.seg_j[core]])
        drained = np.setdiff1d(outer, cn) if BC == 'faultnoflow' else np.array([], int)
        cls = type(net)
        if not getattr(cls, '_site_patched', False):
            Sub = type(cls.__name__ + 'Site', (cls,), {'outer_nodes': property(lambda self: self._drained), '_site_patched': True}); net.__class__ = Sub
        net._drained = drained
    if BC == 'tunnel':
        from matplotlib.path import Path
        nodes = net.nodes; inside = np.zeros(len(nodes), bool)
        segsT = np.vstack([np.c_[sg[:-1], sg[1:]] for sg in [t + SHIFT for t in TUN]]).reshape(-1, 2, 2)
        a, b_ = segsT[:, 0], segsT[:, 1]; ab = b_ - a
        for k0 in range(0, len(nodes), 4000):
            P = nodes[k0:k0 + 4000, None, :]; tt = np.clip(np.sum((P - a) * ab, -1) / np.sum(ab * ab, -1), 0, 1)
            dmin = np.min(np.linalg.norm(P - (a + tt[..., None] * ab), axis=-1), 1); inside[k0:k0 + 4000] = dmin <= TUN_BUF
        drained = np.where(inside)[0]
        cls = type(net)
        if not getattr(cls, '_site_patched', False):
            Sub = type(cls.__name__ + 'Site', (cls,), {'outer_nodes': property(lambda self: self._drained), '_site_patched': True}); net.__class__ = Sub
        net._drained = drained
    S = dict(model=model, sn=sn, dist=dist, core=core, intv=intv, sd=sd, s_m=s_m, snap=snap, mid=mid, fz=fz, drained=drained, bh=bh, B_BH=B_BH)
    ring = {k: (dist[k] > R_INT) & (dist[k] <= R_RING) & ~np.any([intv[j] for j in IVS], 0) for k in SRC}
    S['cond'] = {}
    if COND:
        lb = np.log(b_ins)
        for it in range(2):
            for src in SRC:
                fac = 0.0; target = np.log(SRCDP[src][0]); hist = []
                for _ in range(6):
                    bt = np.exp(lb + np.where(ring[src], fac / 3, 0)); S['bz'] = bb_invert(bt, sn, mech); bq, sq = insitu(S, S['bz'])
                    PD.FAC = FAC; _, dpw = PD.tests(model, bq, sq, IVS, {src: SRC[src]}, False); y = np.log(max(dpw[src], 1.0)); hist.append((fac, y))
                    if abs(y - target) < 0.1: break
                    if len(hist) == 1: fac = fac + (y - target)          # dp ~ 1/T
                    else:
                        (f1, y1), (f2, y2) = hist[-2], hist[-1]; sl = (y2 - y1) / (f2 - f1) if f2 != f1 else -1.0
                        fac = f2 + (target - y2) / (sl if sl < -0.05 else -1.0)
                    fac = float(np.clip(fac, -9, 12))
                lb = lb + np.where(ring[src], fac / 3, 0); S['cond'][src] = S['cond'].get(src, 0.0) + fac
        b_ins = np.exp(lb)
    S['bz'] = bb_invert(b_ins, sn, mech); S['b_ins'] = b_ins
    if SUB:
        assert not COND, 'sub-cells and ring conditioning are exclusive'
        l = net.seg_len; n_c = np.maximum(np.ceil(l / DS).astype(int), 1); sid = np.repeat(np.arange(len(l)), n_c)
        j = np.arange(len(sid)) - np.repeat(np.cumsum(n_c) - n_c, n_c); tt = (j + 0.5) / n_c[sid]
        smid = net.nodes[net.seg_i[sid]] + tt[:, None] * (net.nodes[net.seg_j[sid]] - net.nodes[net.seg_i[sid]]); lsub = l[sid] / n_c[sid]
        sdist = {k: np.hypot(*(smid - net.nodes[net.wells[k]]).T) for k in IVS}
        score, sbh = core[sid], bh[sid]
        ssn = model.sn_seg[sid] - model.p0
        for h, k in INJ.items():
            w = np.where(score, np.exp(-sdist[k] / LAM_SN), 0.0); ssn = ssn + (PJ2[h] * 1e6 - model.p0 - ssn) * w
        ssn = np.where(sbh, 1e5, np.maximum(ssn, 1e5)); sb = b_amb[sid].copy()
        if TSTRUCT == 'm14':   # v9: target in-situ T per sub-cell from distance to the nearest fault core (field trend), cores from the shear-zone intervals
            from scipy.spatial import cKDTree
            if M14_EPS_LAMBDA is None:   # legacy (<= 12 Dec): one draw per MESH segment -> correlation length = mesh spacing (NUM1, 12 Dec)
                rng = np.random.default_rng([sd, 914]); nseg = len(l); eps = rng.normal(0, 1, nseg)[sid]
            else:                         # mesh-independent: one draw per fixed arc-length bin of width lambda along each fracture
                eps = m14_eps_field(net, smid, sid, sd, M14_EPS_LAMBDA)
            cc_ = score & ~sbh; fam = np.array([n[:2] for n in FNAMES])[np.clip(net.fr.zone[net.seg_fid[sid]], 0, None)]
            dx, ix = cKDTree(smid[cc_]).query(smid); famn = fam[cc_][ix]; x3 = np.maximum(dx / np.where(famn == 'S1', M14_X2D['S1'], M14_X2D['S3']), M14_XMIN)
            lt = M14_A + M14_B * np.log10(x3) + M14_SIG * eps
            lt = np.where(score, np.where(fam == 'S1', M14_CORE['S1'], M14_CORE['S3']) + M14_CORE_SIG * eps, lt)
            lt = np.clip(lt, M14_FLOOR, M14_CAP) + M14_SHIFT
            sb = np.where(sbh, sb, K.T_to_b(10 ** lt, fl)); m14_lt = lt
        sfid = net.seg_fid[sid]; ivcell = {}; m14_iv = {}; ivzone = {}; ivnf = {}
        # v15 (13 Dec 2026): a cell within R_INT of several intervals belongs to the NEAREST one (v13: the last interval in IVS order won,
        # e.g. prp2p2 overwrote prp1p3 on S3.1, 1.4 m apart, with R_INT 2 m -> prp1p3 conditioned 1.37 log too low). IV_NEAREST=0 restores v13.
        IV_NEAREST = os.environ.get('IV_NEAREST', '1') == '1'; best = np.full(len(sid), np.inf); owner = np.full(len(sid), -1)
        if IV_NEAREST:
            for ik, (k, (fids, xn)) in enumerate(ivgeo.items()):
                if not (k in T0_IV and len(fids)): continue
                for f, nn in xn.items():
                    sel = np.where((sfid == f) & ~sbh)[0]; dd = np.min([np.hypot(*(smid[sel] - net.nodes[q]).T) for q in nn], 0)
                    upd = (dd <= R_INT) & (dd < best[sel]); best[sel[upd]] = dd[upd]; owner[sel[upd]] = ik
        for ik, (k, (fids, xn)) in enumerate(ivgeo.items()):
            m_ = np.zeros(len(sid), bool); cell_by_f = {}
            for f, nn in xn.items():
                sel = np.where((sfid == f) & ~sbh)[0]; dd = np.min([np.hypot(*(smid[sel] - net.nodes[q]).T) for q in nn], 0)
                m_[sel[dd <= R_INT]] = True; cell_by_f[f] = sel[dd <= 0.25]
            if IV_NEAREST: m_ &= (owner == ik)
            ivcell[k] = cell_by_f
            ivzone[k] = {int(f): np.where(m_ & (sfid == f))[0] for f in xn}; ivnf[k] = int(len(fids))   # v16 (b)
            if TSTRUCT == 'm14' and k in T0_IV and len(fids):   # diagnostic: interval T implied by the trend-generated fractures before conditioning
                m14_iv[k] = (float(np.log10(np.sum([np.median(10 ** m14_lt[c]) for c in cell_by_f.values() if len(c)]) or np.nan)), float(np.log10(T0_IV[k])))
            if k in T0_IV and len(fids): sb[m_] = K.T_to_b(T0_IV[k] * (10 ** M14_SHIFT if (TSTRUCT == 'm14' and IV_COND == 'shifted') else 1.0) / len(fids), fl)   # v14: conditioning in shifted units
        sb[sbh] = B_BH
        if SEALED_IMP: sb[net.fr.sealed[sfid] & ~sbh & ~score] = K.T_to_b(T_SEALED, fl)   # v15: sealed = impermeable (v13: the trend overwrote them)
        S['m14_iv'] = m14_iv or None
        S['sub'] = dict(sid=sid, mid=smid, l=lsub, dist=sdist, core=score, bh=sbh, sn=ssn, fid=net.seg_fid[sid]); S['ivcell'] = ivcell; S['ivzone'] = ivzone; S['ivnf'] = ivnf; S['T0_IV'] = dict(T0_IV); S['T0_SOURCE'] = dict(T0_SOURCE)
        def _sd(P, a, b):
            ab = b - a; t = np.clip(((P - a) @ ab) / max(ab @ ab, 1e-12), 0, 1); return np.hypot(*(P - (a + np.outer(t, ab))).T)
        S['sub']['dseg'] = {k: (_sd(smid, *IVSEG[k]) if k in IVSEG else sdist[k]) for k in IVS}
        S['sub']['zone'] = np.where(score, net.fr.zone[net.seg_fid[sid]], -1)
        S['bz'] = bb_invert(sb, ssn, mech)
    return S

def insitu(S, bz):
    m = S['model']
    if 'sub' in S:   # series transmissivity and summed storage of the sub-cells of each segment
        u = S['sub']; b, comp = barton_bandis(bz, u['sn'], m.mech); b = np.where(u['bh'], S['B_BH'], b); comp = np.where(u['bh'], 0.0, comp)
        if TUN_SKIN != 0.0 and BC == 'tunnel':   # BC1 (12 Dec): skin band of width SKIN_W outside the drained buffer, on sub-cells (mesh-independent)
            if 'tun_d' not in u:
                segsT = np.vstack([np.c_[sg[:-1], sg[1:]] for sg in [t + SHIFT for t in TUN]]).reshape(-1, 2, 2); a_, b2 = segsT[:, 0], segsT[:, 1]; ab = b2 - a_; d = np.empty(len(u['mid']))
                for k0 in range(0, len(d), 4000):
                    P_ = u['mid'][k0:k0 + 4000, None, :]; tt = np.clip(np.sum((P_ - a_) * ab, -1) / np.sum(ab * ab, -1), 0, 1); d[k0:k0 + 4000] = np.min(np.linalg.norm(P_ - (a_ + tt[..., None] * ab), axis=-1), 1)
                u['tun_d'] = d
            band = (u['tun_d'] > TUN_BUF) & (u['tun_d'] <= TUN_BUF + SKIN_W) & ~u['bh']; b = np.where(band, b * 10.0 ** (TUN_SKIN / 3), b)
        ls = m.net.seg_len; nseg = len(ls)
        inv3 = np.bincount(u['sid'], u['l'] * b ** -3.0, nseg) / ls; st = np.bincount(u['sid'], u['l'] * (comp + b * m.fluid.c_w), nseg) / ls
        return inv3 ** (-1 / 3), st + S['s_m']
    b, comp = barton_bandis(bz, S['sn'], m.mech)
    if S.get('bh') is not None: b = np.where(S['bh'], S['B_BH'], b); comp = np.where(S['bh'], 0.0, comp)
    return b, comp + b * m.fluid.c_w + S['s_m']

def stimulate(S, bz, h):
    m = S['model']; net = m.net; bz = bz.copy()
    G = S['sub'] if 'sub' in S else dict(dist=S['dist'], core=S['core'], bh=S['bh'], mid=S['mid'], sn=S['sn'], fid=net.seg_fid)
    DK = 'dseg' if (SEG_RULES and 'dseg' in G) else 'dist'
    d = G[DK][INJ[h]]
    near = G['core'] & (d <= R_NEAR); bz[near] += DELTA
    protect = np.zeros(len(bz), bool)
    for g in ORDER: protect |= G['core'] & (G[DK][INJ[g]] <= R_NEAR)
    rng = np.random.default_rng([S['sd'], ORDER.index(h)]); nf = len(net.fr.length)
    u = rng.uniform(size=nf)[G['fid']]; mag = rng.uniform(*CLOSE_LOG, size=nf)[G['fid']]
    cloud = (d <= R90[h]) & ~protect & ~G['bh']
    if OPEN_MODE.startswith('events') and len(EV[h]):
        from scipy.spatial import cKDTree
        E = EV[h]
        if OPEN_MODE.endswith('_rot'):   # null: rotate the cloud about its injection point by a random angle
            th = np.random.default_rng([S['sd'], 99, ORDER.index(h)]).uniform(0, 2 * np.pi); c0 = XY[INJ[h]]
            Rm = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]]); E = (E - c0) @ Rm.T + c0
        dd, _ = cKDTree(E).query(G['mid']); host = dd <= EV_DIST
        op = (host & ~protect & ~G['bh']); cl = cloud & ~host & (u < F_CLOSE)
        if OPEN_MODE.startswith('events_host'):   # v6 rule A: plus aseismic opening along the host structure out to the cloud radius
            hz = FNAMES.index(STRUCT[INJ[h]]); hs = (G['zone'] == hz) & (d <= R90[h]) & ~protect & ~G['bh']
            op = op | hs; cl = cl & ~hs
    elif OPEN_MODE == 'pressure':   # v6 rule B: the same opened length as the event rule, placed by hydraulic proximity to the interval (no event information)
        from scipy.spatial import cKDTree
        from scipy.sparse import coo_matrix
        from scipy.sparse.csgraph import dijkstra
        dd, _ = cKDTree(EV[h]).query(G['mid']) if len(EV[h]) else (np.full(len(G['mid']), np.inf), None)
        target = float(np.sum(G['l'][(dd <= EV_DIST) & ~protect & ~G['bh']]))
        b_now, _ = insitu(S, bz); T = b_now ** 3 / (12 * m.fluid.mu); n = len(net.nodes)
        Wg = coo_matrix((net.seg_len / T, (net.seg_i, net.seg_j)), shape=(n, n)); res = dijkstra(Wg, directed=False, indices=net.wells[INJ[h]])
        rcell = np.minimum(res[net.seg_i], res[net.seg_j])[G['sid']]
        cand = np.where(~protect & ~G['bh'] & np.isfinite(rcell))[0]; cand = cand[np.argsort(rcell[cand], kind='stable')]
        op = np.zeros(len(bz), bool); op[cand[:int(np.searchsorted(np.cumsum(G['l'][cand]), target)) + 1] if target > 0 else []] = True
        cl = cloud & ~op & (u < F_CLOSE)
    else:
        op = cloud & (u < F_OPEN); cl = cloud & (u >= F_OPEN) & (u < F_OPEN + F_CLOSE)
    bz[op] += DELTA
    b, _ = barton_bandis(bz, G['sn'], m.mech); bz[cl] = bb_invert(b[cl] * 10 ** (-mag[cl] / 3), G['sn'][cl], m.mech)
    return bz, dict(n_open=int(op.sum()), n_close=int(cl.sum()))


def interval_T(S, bz):
    """Model interval transmissivity as a pulse test would see it: sum over the fractures crossing the packed interval."""
    u = S['sub']; b, _ = barton_bandis(bz, u['sn'], S['model'].mech); T = K.b_to_T(b, S['model'].fluid)
    return {k: float(np.sum([np.median(T[c]) for c in cf.values() if len(c)])) for k, cf in S['ivcell'].items() if cf}

def qc(S, bz):
    """Mass balance and linear-solve residual for each field source (backward Euler, field rate, full duration)."""
    from dfnhm.model import LinearTransient, decade_grid
    from dfnhm.flow import laplacian
    import scipy.sparse as sp
    m = S['model']; net = m.net; b, s = insitu(S, bz); sol = LinearTransient(m, b=b, s=s); A = laplacian(net, b ** 3 / (12 * m.fluid.mu))
    dirn = np.asarray(net.outer_nodes); out = {}
    for src, (nm, q0, q1, dur) in SRC.items():
        Q = q0 * PD.MLMIN / cc.H; t = decade_grid(1.0, dur, 12); x = np.zeros(len(sol.free)); qv = np.zeros(len(sol.free)); qv[sol.pos[net.wells[src]]] = Q
        flux = 0.0; res = 0.0; berr = 0.0
        for k in range(1, len(t)):
            dt = t[k] - t[k - 1]; rhs = sol.Cf / dt * x + qv; xn = sol.solve(dt, rhs)
            Mk = sol.Aff + sp.diags(sol.Cf / dt); rk = np.linalg.norm(Mk @ xn - rhs); res = max(res, rk / np.linalg.norm(rhs))
            berr = max(berr, rk / (sp.linalg.norm(Mk, 'fro') * np.linalg.norm(xn) + np.linalg.norm(rhs)))   # normwise backward error (audit)
            p = np.zeros(len(net.nodes)); p[sol.free] = xn; flux += dt * np.sum(-(A[dirn] @ p)); x = xn
        inj = Q * t[-1]; out[src] = dict(mb=abs(inj - np.sum(sol.Cf * x) - flux) / inj, res=res, berr=berr, boundary=flux / inj)
    return out

DPW = {}
def tests(S, bz, post, key=None):
    b, s = insitu(S, bz); x = {}; d = {}
    for src, prot in SRC.items():
        xs, dw = PD.tests(S['model'], b, s, [k for k in IVS], {src: prot}, post); x.update(xs); d.update(dw)
        if SAVE_CURVES and key is not None: CURVES.setdefault(key, {})[src] = PD.LAST_CURVES[src]
    if key is not None: DPW[key] = d
    return x

def metrics(x0, x1):
    pairs = list(x0); r0 = np.array([x0[p]['resp'] for p in pairs]); r1 = np.array([x1[p]['resp'] for p in pairs]); n = len(pairs)
    C = lambda v: -np.log10(v['S']) if v['resp'] and np.isfinite(v['S']) and v['S'] > 0 else np.nan
    c0 = np.array([C(x0[p]) for p in pairs]); c1 = np.array([C(x1[p]) for p in pairs]); ok = np.isfinite(c0) & np.isfinite(c1)
    D0 = np.array([x0[p]['D_theis'] for p in pairs]); D1 = np.array([x1[p]['D_theis'] for p in pairs]); R = np.array([x0[p]['r'] for p in pairs])
    okd = ok & np.isfinite(D0) & np.isfinite(D1) & (D0 > 0) & (D1 > 0)
    return dict(resp_pre=r0.mean(), resp_post=r1.mean(), new=np.sum(~r0 & r1) / n, lost=np.sum(r0 & ~r1) / n,
                up=(np.sum(ok & (c1 > c0)) + np.sum(~r0 & r1)) / n, down=(np.sum(ok & (c1 < c0)) + np.sum(r0 & ~r1)) / n,
                dlog_tc=float(np.mean(np.log10(R[okd] ** 2 / D1[okd])) - np.mean(np.log10(R[okd] ** 2 / D0[okd]))) if okd.any() else np.nan)

def fieldlinks(x):
    out = {}
    for _, r in LINKS.iterrows():
        v = x.get((r.source, r.obs))
        out[(r.source, r.obs)] = (v['resp'], v['D_theis'], v['S'], v['S'] * v['D_theis']) if v else (False, np.nan, np.nan, np.nan)
    return out

def _v8_zone(h):
    return FNAMES.index(HS1Z) if (h == 'HS1' and HS1Z) else FNAMES.index(STRUCT[INJ[h]])

def _v8_inc(S, h, delta, placement):
    """Zero-stress aperture increment of one stimulation on the sub-cells (v8)."""
    G = S['sub']; DK = 'dseg' if (SEG_RULES and 'dseg' in G) else 'dist'; d = G[DK][INJ[h]]; zn = _v8_zone(h); nb = ~G['bh']
    if placement == 'misplaced':        # C1: same increments on a randomly chosen other zone, anchored at its point nearest to the interval
        others = [k for k in range(len(FNAMES)) if k != zn and np.any((G['zone'] == k) & nb)]
        zn = int(np.random.default_rng([S['sd'], 77, ORDER.index(h)]).choice(others))
        sel = (G['zone'] == zn) & nb; a = G['mid'][np.where(sel)[0][np.argmin(d[sel])]]; d = np.hypot(*(G['mid'] - a).T)
    on = (G['zone'] == zn) & nb
    inc = np.where(on & (d <= R_NEAR), delta, 0.0)
    if placement != 'misplaced':        # rev 1a (Bernard, 3 Dec 02:30): where the target fault trace misses the interval in the 2D model (HS5),
        cf = S['ivcell'].get(INJ[h], {})  # the patch also includes the fractures crossing the interval, within R_NEAR
        cells = np.concatenate([np.asarray(c, int) for c in cf.values()]) if cf else np.zeros(0, int)
        if len(cells) and not np.any(G['zone'][cells] == zn):
            fids = list(cf.keys()); inc = np.where(np.isin(G['fid'], fids) & nb & (d <= R_NEAR), delta, inc)
    if LAM > 0: inc = np.where(on & (d > R_NEAR), delta * np.exp(-(d - R_NEAR) / LAM), inc)
    if placement == 'proximity':        # C2: same opened length as the real patch, placed by hydraulic proximity to the interval, no zone information
        from scipy.sparse import coo_matrix
        from scipy.sparse.csgraph import dijkstra
        m = S['model']; net = m.net; target = float(np.sum(G['l'][inc > 0]))
        b_now, _ = insitu(S, S['bz']); T = b_now ** 3 / (12 * m.fluid.mu); n = len(net.nodes)
        Wg = coo_matrix((net.seg_len / T, (net.seg_i, net.seg_j)), shape=(n, n)); res = dijkstra(Wg, directed=False, indices=net.wells[INJ[h]])
        rcell = np.minimum(res[net.seg_i], res[net.seg_j])[G['sid']]; cand = np.where(nb & np.isfinite(rcell))[0]; cand = cand[np.argsort(rcell[cand], kind='stable')]
        inc = np.zeros(len(inc))
        if target > 0: inc[cand[:int(np.searchsorted(np.cumsum(G['l'][cand]), target)) + 1]] = delta
    return inc

def v8_apply(S, deltas, placement, upto=None):
    """bz after the stimulations in ORDER (up to and including `upto`): bz0 + max over stimulations of the increments."""
    inc = np.zeros(len(S['bz']))
    for h in ORDER:
        inc = np.maximum(inc, _v8_inc(S, h, deltas[h], placement))
        if h == upto: break
    return S['bz'] + inc

def v8_solve(S):
    """R2: one zero-stress increment per stimulation so that, after all six, each stimulated interval's model hydraulic aperture
    (cubic-law equivalent of interval_T) equals the pre-stimulation model aperture plus DSCALE x the pulse-test gain (b1 - b0)."""
    fl = S['model'].fluid; it0 = interval_T(S, S['bz']); dl = {h: 50e-6 for h in ORDER}; tgt = {}; ok = {}
    for h in ORDER:
        k = INJ[h]; b0m = K.T_to_b(it0[k], fl) if k in it0 else np.nan
        tgt[h] = b0m + DSCALE * (A.loc[k, 'b1_um'] - A.loc[k, 'b0_um']) * 1e-6
    bh = lambda h, D: K.T_to_b(interval_T(S, v8_apply(S, D, 'real')).get(INJ[h], np.nan), fl)
    for sweep in range(6):
        for h in ORDER:
            if not np.isfinite(tgt[h]): ok[h] = False; continue
            lo, hi = 0.0, 3e-3; D = dict(dl)
            D[h] = hi; ok[h] = bh(h, D) >= tgt[h]
            if not ok[h]: dl[h] = hi; continue
            for _ in range(30):
                D[h] = 0.5 * (lo + hi)
                if bh(h, D) < tgt[h]: lo = D[h]
                else: hi = D[h]
                if hi - lo < 1e-7: break
            dl[h] = 0.5 * (lo + hi)
        res = {h: (bh(h, dl) - tgt[h]) if ok[h] else np.nan for h in ORDER}
        if all(abs(v) <= V8_TOL for v in res.values() if np.isfinite(v)): break
    fail = [h for h in ORDER if not ok[h]]
    if fail:   # interval not reachable by its patch (no patch-zone fracture in the interval): median increment of the solved ones, flagged
        med = float(np.median([dl[h] for h in ORDER if ok[h]])) if any(ok.values()) else 50e-6
        for h in fail: dl[h] = med
    return dl, dict(delta_um={h: round(v * 1e6, 2) for h, v in dl.items()}, resid_um={h: (round(v * 1e6, 2) if np.isfinite(v) else None) for h, v in res.items()},
                    unsolved=fail, sweeps=sweep + 1, target_um={h: (round(v * 1e6, 2) if np.isfinite(v) else None) for h, v in tgt.items()})

def job(sd, full=True):
    t0 = time.time(); PD.FAC = FAC; CURVES.clear(); S = setup(sd); fl = S['model'].fluid
    QC = {'pre': qc(S, S['bz'])}
    if S.get('m14_iv'): QC['m14_iv'] = S['m14_iv']
    if 'ivcell' in S:
        it = interval_T(S, S['bz']); _sc = 10 ** M14_SHIFT if (TSTRUCT == 'm14' and IV_COND == 'shifted') else 1.0   # v15: target in scaled units
        QC['cond'] = {k: float(abs(np.log10(v / (T0_IV[k] * _sc)))) for k, v in it.items() if k in T0_IV}
        if max(QC['cond'].values()) > 0.01: print(f'QC WARNING seed {sd}: interval conditioning off by {max(QC["cond"].values()):.2f} log', flush=True)
    x0 = tests(S, S['bz'], False, 'pre'); snaps = {}; bz = S['bz']; info = {}
    V8 = OPEN_MODE.startswith('patch')
    if V8 and full:
        deltas, QC['v8'] = v8_solve(S); place = {'patch': 'real', 'patch_mis': 'misplaced', 'patch_prox': 'proximity'}[OPEN_MODE]
    for h in ORDER if full else []:
        if V8: bz = v8_apply(S, deltas, place, upto=h); info[h] = dict(n_open=int(np.sum(bz > S['bz'])))
        else: bz, info[h] = stimulate(S, bz, h)
        xk = tests(S, bz, True, h); b, _ = insitu(S, bz)
        snaps[h] = dict(m=metrics(x0, xk), links=fieldlinks(xk), ivT=interval_T(S, bz) if 'ivcell' in S else None, Tint={k: float(np.log10(K.b_to_T(b[S['intv'][k]], fl).mean())) for k in IVS if S['intv'][k].any()})
    if full: QC['post'] = qc(S, bz)
    worst = max(max(v['mb'], v.get('berr', v['res'])) for key, st in QC.items() if key not in ('cond', 'v8', 'm14_iv') for v in st.values())   # backward error (audit 2026-12-02)
    if worst > QC_TOL: print(f'QC WARNING seed {sd}: mass balance / backward error {worst:.1e} > {QC_TOL:g}', flush=True)
    b0, _ = insitu(S, S['bz'])
    return sd, dict(ivT0=interval_T(S, S['bz']) if 'ivcell' in S else None, qc=QC, params=dict(TSTRUCT=TSTRUCT, M14=dict(A=M14_A, B=M14_B, SIG=M14_SIG, CORE=M14_CORE, CORE_SIG=M14_CORE_SIG, SHIFT=M14_SHIFT), LAM=LAM, DSCALE=DSCALE, HS1Z=HS1Z, OPEN_MODE=OPEN_MODE, FIT_PROTO=PD.FIT_PROTO, DELTA=DELTA, EV_DIST=EV_DIST, F_CLOSE=F_CLOSE, DX=os.environ.get('SITE_DX'), BC=BC, SUB=SUB, MATCH_SRC_DP=PD.MATCH_SRC_DP, T_INJ2P4=T0_IV['inj2p4'], BH_STORE=BH_STORE, SM_DIST=SM_DIST, DT_PER_DEC=DT_PER_DEC), cond=S['cond'], dpw=dict(DPW), drained=0 if S['drained'] is None else len(S['drained']), links0=fieldlinks(x0), m0=dict(resp=np.mean([v['resp'] for v in x0.values()])), snaps=snaps, info=info, snap=S['snap'],
                    T0int={k: float(np.log10(K.b_to_T(b0[S['intv'][k]], fl).mean())) for k in IVS if S['intv'][k].any()}, curves=dict(CURVES) if SAVE_CURVES else None), time.time() - t0

if __name__ == '__main__':
    s0, ns = int(sys.argv[1]), int(sys.argv[2]); T0 = time.time()
    part = os.path.join(cc.OUT, f"site{os.environ.get('TAG', '')}_parts"); os.makedirs(part, exist_ok=True)
    todo = [sd for sd in range(s0, s0 + ns) if not os.path.exists(os.path.join(part, f'{OPEN_MODE}_{sd}.pkl'))]
    with Pool(int(os.environ.get("NP", 2))) as pool:
        for sd, out, dt in pool.imap_unordered(job, todo):
            pickle.dump(out, open(os.path.join(part, f'{OPEN_MODE}_{sd}.pkl'), 'wb')); print(f'seed {sd} ({dt:.0f} s, total {(time.time()-T0)/60:.1f} min)', flush=True)
