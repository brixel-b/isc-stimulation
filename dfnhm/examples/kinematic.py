"""Kinematic stimulation experiment: same network pre and post; only prescribed hydraulic changes.

Per stimulated patch (field values digitised from Bernard's k0-k1 figure):
  - interval (core segments within L_int/2): T0 -> T1 measured
  - near field, r < R_s: dlogT = dlog_patch * (1 - r/R_s)    (all fractures)
  - ring, R_s < r < R_c: a fraction f_neg of segments gets -d_neg   (closure / stress shadow)
Cross-hole metrics use Barker (GRF) fits with n free, fitted pre and post separately.
usage: python kinematic.py SEED_FROM SEED_TO
"""
import os, sys, copy, json, pickle, time
os.environ.setdefault('OMP_NUM_THREADS', '1')
import numpy as np
from multiprocessing import Pool
import concept_campaign as cc
from concept_model import build, CFG
from dfnhm.model import HMModel, LinearTransient, fast_crosshole, decade_grid, pulse_test
from dfnhm.mechanics import SegmentStressTransfer, barton_bandis, bb_invert
from dfnhm.analysis import fit_grf, fit_theis, fit_pulse, power_law_fit

# digitised field values: (log k0, log k1) per stimulated interval
FIELD_K = {'HS_S1d': (-17.15, -14.85), 'HS_S1c': (-16.45, -14.61), 'HS_S1a': (-16.47, -14.70),
           'HS_S3b': (-15.00, -13.95), 'HS_S1b': (-14.28, -13.49), 'HS_S3a': (-14.07, -13.27)}
L_INT = 1.0
NET = 'ht_base'
T_STIM = 13 * 60.0 * 5          # duration of the C3 stimulation cycle (s)
R_MAX = 20.0
VARIANTS = {
    'best':          dict(S=1e-5, neg=False, law=True, bb_storage=True),
    'halo10_f0.5':   dict(S=1e-5, neg=False, law=True, bb_storage=True, halo=(10.0, 0.5)),
    'halo15_f0.5':   dict(S=1e-5, neg=False, law=True, bb_storage=True, halo=(15.0, 0.5)),
    'halo20_f0.5':   dict(S=1e-5, neg=False, law=True, bb_storage=True, halo=(20.0, 0.5)),
    'halo15_f0.3':   dict(S=1e-5, neg=False, law=True, bb_storage=True, halo=(15.0, 0.3)),
    'halo15_f1.0':   dict(S=1e-5, neg=False, law=True, bb_storage=True, halo=(15.0, 1.0)),
}
WINDOWS = {'1d': 86400.0}
LDOM = float(os.environ.get('DFN_L', 40))
if LDOM != 40: R_MAX = LDOM / 2
def set_domain(cfg):
    cfg['stress_transfer'] = False
    if LDOM != 40:
        cfg['L'] = LDOM; sh = (LDOM - 40.0) / 2; cfg['S3'] = dict(cfg['S3'], through=(20.0 + sh, 21.0 + sh))
    return cfg
if os.environ.get('VARSET') == 'all80':
    _b = dict(S=1e-5, neg=False, law=True, bb_storage=True)
    VARIANTS = {'law_S1e-5_bbS': _b, 'law_global_bbS': dict(_b, **{'global': True})}
    VARIANTS.update({f'press_{t}': dict(_b, thr=t) for t in (0.5, 0.25, 0.1, 0.03)})
    VARIANTS.update({'best': _b, 'halo10_f0.5': dict(_b, halo=(10.0, 0.5)), 'halo15_f0.5': dict(_b, halo=(15.0, 0.5)),
                     'halo20_f0.5': dict(_b, halo=(20.0, 0.5)), 'halo15_f0.3': dict(_b, halo=(15.0, 0.3)), 'halo15_f1.0': dict(_b, halo=(15.0, 1.0))})
    VARIANTS.pop('best')


def T_to_b(T, fl): return (12 * fl.mu * np.asarray(T) / fl.rho_g) ** (1 / 3)
def b_to_T(b, fl): return fl.rho_g * np.asarray(b) ** 3 / (12 * fl.mu)


def tests(model, b, s, intervals, sources):
    t = decade_grid(1.0, max(WINDOWS.values()), 12); sol = LinearTransient(model, b=b, s=s)
    x = {w: {} for w in WINDOWS}
    for src in sources:
        Q = 0.1 * cc.LPM / cc.H; obs = [r for r in intervals if r != src]
        xh = fast_crosshole(model, src, obs, Q, t, sol)
        P = model.net.nodes[model.net.wells[src]]
        for w, tw in WINDOWS.items():
            k = t <= tw * 1.0001
            sc = min(1.0, cc.PINJ_MAX / max(xh['dp_well'][k].max(), 1e-30))
            for r in obs:
                dp = xh['dp_obs'][r][k] * sc; dist = np.hypot(*(model.net.nodes[model.net.wells[r]] - P))
                det = dp.max() >= cc.DP_DETECT
                g = fit_grf(t[k], dp, dist, dp_detect=cc.DP_DETECT) if det else dict(ok=False)
                th = fit_theis(t[k], dp, dist, Q * sc, model.fluid.rho_g, dp_detect=cc.DP_DETECT) if det else dict(ok=False)
                x[w][(src, r)] = dict(resp=bool(det and th.get('ok')), r=dist,
                                      D=g['D'] if g['ok'] else np.nan, n=g['n'] if g['ok'] else np.nan,
                                      D_theis=th['D'] if th.get('ok') else np.nan, S=th['S'] if th.get('ok') else np.nan)
    return x


def metrics(x0, x1, order):
    m = {}
    a = np.array([10 ** FIELD_K[p][0] for p in order]); c = np.array([10 ** FIELD_K[p][1] for p in order])
    ok = np.isfinite(a) & np.isfinite(c) & (a > 0) & (c > 0)
    if ok.sum() >= 3:
        m['k_ratio_slope'] = power_law_fit(a[ok], c[ok] / a[ok])['k']; m['k1_slope'] = np.polyfit(np.log10(a[ok]), np.log10(c[ok]), 1)[0]
    else:
        m['k_ratio_slope'] = m['k1_slope'] = np.nan
    pairs = list(x0); r0 = np.array([x0[p]['resp'] for p in pairs]); r1 = np.array([x1[p]['resp'] for p in pairs])
    both = r0 & r1; n = len(pairs); R = np.array([x0[p]['r'] for p in pairs])
    m['resp_pre'], m['resp_post'] = r0.mean(), r1.mean()
    m['new'] = np.sum(~r0 & r1) / n; m['lost'] = np.sum(r0 & ~r1) / n
    # diffusivity and characteristic time from both models: Barker (GRF, n free) and Theis
    for tag, key in (('', 'D'), ('_theis', 'D_theis')):
        D0 = np.array([x0[p][key] for p in pairs]); D1 = np.array([x1[p][key] for p in pairs])
        ok = both & np.isfinite(D0) & np.isfinite(D1) & (D0 > 0) & (D1 > 0)
        if ok.sum() >= 4:
            tc0 = np.log10(R[ok] ** 2 / (4 * D0[ok])); tc1 = np.log10(R[ok] ** 2 / (4 * D1[ok]))
            m['dlog_tc' + tag] = float(tc1.mean() - tc0.mean()); m['D_slope' + tag] = power_law_fit(D0[ok], D1[ok] / D0[ok])['k']
        else:
            m['dlog_tc' + tag] = m['D_slope' + tag] = np.nan
        # link connectivity change from the Barker log D (as in the field figure)
        if tag == '':
            m['up_barker'] = (np.sum(ok & (D1 > D0 * 10 ** 0.1)) + np.sum(~r0 & r1)) / n
            m['down_barker'] = (np.sum(ok & (D1 < D0 / 10 ** 0.1)) + np.sum(r0 & ~r1)) / n
    # Theis connectivity indicator C = -log S_app (Meier/Knudby/Carrera)
    C = lambda v: -np.log10(v['S']) if v['resp'] and np.isfinite(v['S']) and v['S'] > 0 else np.nan
    c0 = np.array([C(x0[p]) for p in pairs]); c1 = np.array([C(x1[p]) for p in pairs])
    okc = both & np.isfinite(c0) & np.isfinite(c1)
    m['up'] = (np.sum(okc & (c1 > c0)) + np.sum(~r0 & r1)) / n
    m['down'] = (np.sum(okc & (c1 < c0)) + np.sum(r0 & ~r1)) / n
    n0 = np.array([x0[p]['n'] for p in pairs]); n1 = np.array([x1[p]['n'] for p in pairs])
    m['n_pre'] = float(np.nanmedian(n0[r0])) if r0.any() else np.nan
    m['n_post'] = float(np.nanmedian(n1[r1])) if r1.any() else np.nan
    return m


def job(sd, keep=False):
    t0 = time.time()
    cfg = copy.deepcopy(CFG); cfg.update(copy.deepcopy(cc.SCENARIOS[NET])); cfg['seed'] = sd; cfg['interaction'] = 'local'; set_domain(cfg)
    wells, kinds, intervals, sources, order = cc.layout(cfg)
    model, _ = build(cfg, wells=wells, verbose=False)
    model = HMModel(model.net, model.stress, model.mech, model.fluid, p0=cfg['p0'], interaction='local', stress_transfer=False, verbose=False)
    net, fl = model.net, model.fluid
    b, s = model.ambient_state(); b = b.copy()
    comp = s - b * fl.c_w
    mid = 0.5 * (net.nodes[net.seg_i] + net.nodes[net.seg_j]); core = net.fr.is_fault[net.seg_fid]
    dist = {p: np.hypot(*(mid - net.nodes[net.wells[p]]).T) for p in order}
    intv = {p: core & (dist[p] <= L_INT / 2 + 1e-9) for p in order}
    # pre: stimulated intervals at the measured pre-stimulation transmissivity
    for p in order:
        b[intv[p]] = T_to_b(10 ** FIELD_K[p][0] * fl.rho_g / fl.mu * L_INT, fl)
    s = comp + b * fl.c_w
    x0 = tests(model, b, s, intervals, sources)
    # pressure footprint of each stimulation on the pre network (linear, constant rate, end of C3)
    solP = LinearTransient(model, b=b, s=s); recn = [nd for nd in range(len(net.nodes)) if nd in solP.pos]
    tP = np.geomspace(1.0, T_STIM, 40); ratio = {}
    for p in order:
        _, rec = solP.run(np.r_[0.0, tP], q={net.wells[p]: 1e-6}, record=recn)
        pn = np.zeros(len(net.nodes)); pn[recn] = rec[-1]
        pw = pn[net.wells[p]]
        ratio[p] = np.clip(0.5 * (pn[net.seg_i] + pn[net.seg_j]) / max(pw, 1e-30), 0, 1)
    rng = np.random.default_rng(1000 + sd); u = rng.uniform(size=len(b))
    r0 = L_INT / 2; out = {}
    for name, v in VARIANTS.items():
        logT = np.log10(b_to_T(b, fl)); pos = np.zeros(len(b)); neg = np.zeros(len(b), bool); Ri = {}
        for p in order:
            dl = FIELD_K[p][1] - FIELD_K[p][0]
            T1 = 10 ** FIELD_K[p][1] * fl.rho_g / fl.mu * L_INT
            R = min(np.sqrt(2.25 * T1 * T_STIM / v['S']), R_MAX); Ri[p] = R    # Cooper-Jacob radius of influence
            prof = np.clip(np.log(R / np.maximum(dist[p], r0)) / np.log(R / r0), 0, 1)   # log-distance decay
            if v.get('global'): prof = np.ones(len(b))
            if v.get('thr'):     # pressure-weighted: full change at the well, zero below thr * injection overpressure
                prof = np.clip(np.log(np.maximum(ratio[p], 1e-12) / v['thr']) / np.log(1 / v['thr']), 0, 1)
            if v.get('law'):     # field local law applied to each fracture: log(k1/k0) = -0.47 log k0 - 5.9
                logk0 = logT + np.log10(fl.mu / (fl.rho_g * L_INT))
                dl = np.maximum(-0.47 * logk0 - 5.9, 0.0)
            pos = np.maximum(pos, dl * prof)
            if v.get('halo'):    # seismic halo: weaker law-change on fractures barely reached by pressure, out to R_h
                Rh, fh = v['halo']
                hal = (dist[p] <= Rh) & (ratio[p] < 0.1)
                pos = np.maximum(pos, np.where(hal, fh * dl, 0.0))
            if v['neg']:
                neg |= (dist[p] > R) & (dist[p] <= 2.0 * R) & (u < 0.3)
        neg &= pos == 0
        dls = np.zeros(len(b)); dsn_k = np.zeros(len(b)); u_k = np.zeros(len(b))
        if v.get('slip'):        # elastic stress transfer from slip on the stimulated core zones (BB closure/opening)
            u = np.zeros(len(b))
            for p in order:
                u[core & (dist[p] <= min(Ri[p], 10.0))] = v['slip']
            if not hasattr(model, '_sst'): model._sst = SegmentStressTransfer(net, model.mech)
            dsn, _ = model._sst.changes(u, model.tau_seg); dsn_k = np.asarray(dsn) + 0.0; u_k = u
            s0 = np.maximum(model.sn_seg - model.p0, 0.0)
            mech = model.mech if not v.get('Kni') else __import__('dataclasses').replace(model.mech, Kni=v['Kni'])
            bA = b.copy(); b0z = bb_invert(bA, s0, mech)          # same in-situ aperture, chosen stiffness
            bB = barton_bandis(b0z, np.maximum(s0 + dsn, 0.0), mech)[0]
            dls = np.where(u > 0, 0.0, 3 * np.log10(np.maximum(bB, 1e-9) / np.maximum(bA, 1e-9)))
        logT1 = logT + pos - 0.7 * neg + dls
        for p in order:
            logT1[intv[p]] = np.log10(10 ** FIELD_K[p][1] * fl.rho_g / fl.mu * L_INT)
        b1 = T_to_b(10 ** logT1, fl)
        if v.get('bb_storage'):   # storage consistent with the new aperture (Barton-Bandis compliance at in-situ stress)
            s0_ = np.maximum(model.sn_seg - model.p0, 0.0)
            comp1 = np.where(np.abs(b1 - b) > 1e-12, barton_bandis(bb_invert(b1, s0_, model.mech), s0_, model.mech)[1], comp)
            s1 = comp1 + b1 * fl.c_w
        else:
            s1 = comp + b1 * fl.c_w
        x1 = tests(model, b1, s1, intervals, sources)
        out[name] = dict(m={w: metrics(x0[w], x1[w], order) for w in WINDOWS}, R_i=Ri,
                         pairs0={k_: (q['D_theis'], q['resp'], q['r']) for k_, q in x0['1d'].items()},
                         pairs1={k_: (q['D_theis'], q['resp'], q['r']) for k_, q in x1['1d'].items()},
                         n_pos=int((pos > 0).sum()), n_neg=int(neg.sum()), n_closed=int((dls < -0.05).sum()), dls_min=float(dls.min()))
        if keep:
            out[name].update(logT0=logT, logT1=logT1, x0=x0['1d'], x1=x1['1d'], neg_mask=neg, dls=dls, dsn=dsn_k, slip=u_k, pos=pos)
    if keep:
        out['_geom'] = dict(nodes=net.nodes, seg_i=net.seg_i, seg_j=net.seg_j, core=core,
                            wells={k: net.nodes[v] for k, v in net.wells.items()}, sources=sources, order=order)
    return sd, out, time.time() - t0


if __name__ == '__main__':
    a, z = int(sys.argv[1]), int(sys.argv[2])
    T0 = time.time(); res = {}
    with Pool(2) as pool:
        for sd, out, dt in pool.imap_unordered(job, range(a, z + 1)):
            res[sd] = out; print(f'seed {sd} done ({dt:.0f} s, total {(time.time()-T0)/60:.1f} min)', flush=True)
    pickle.dump(res, open(os.path.join(cc.OUT, f'kinematic_{a}_{z}' + (f'_L{int(LDOM)}' if LDOM != 40 else '') + '.pkl'), 'wb'))
    keys = ['dlog_tc_theis', 'D_slope_theis', 'resp_pre', 'resp_post', 'new', 'lost', 'up', 'down',
            'dlog_tc', 'D_slope', 'n_pre', 'n_post']
    fld = dict(cc.FIELD, dlog_tc_theis=cc.FIELD['dlog_tc'], D_slope_theis=cc.FIELD['D_slope'], n_pre=1.25, n_post=2.6)
    print('R_i (m) seed 3:', {k: {p[3:]: round(r, 1) for p, r in v['R_i'].items()} for k, v in res[min(res)].items()})
    print('variant/window   ' + '  '.join(f'{k[:9]:>9s}' for k in keys))
    print('FIELD (Theis)    ' + '  '.join(f'{fld[k]:9.2f}' for k in keys))
    for name in VARIANTS:
        for w in WINDOWS:
            print(f'{name:10s} {w:4s}  ' + '  '.join(f'{np.nanmedian([res[s_][name]["m"][w][k] for s_ in res]):9.2f}' for k in keys))
