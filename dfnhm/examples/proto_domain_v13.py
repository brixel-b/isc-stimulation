"""v13 (12 Dec 2026): copy of proto_domain.py (frozen) + FEAT_GRID=fixed (curves resampled at fixed log-time points, PCHIP in log t, before
the v13 fitting; NUM1c) . Unset: identical to proto_domain.py.
Kinematic experiment (law mapping, radius of influence, BB storage) at 80 m with the FIELD cross-hole protocol:
constant-rate injection, no pressure limit, the same rate pre and post (except INJ1.P1, 50 -> 200 mL/min as in the field),
durations of the matched pre/post field tests. The 7 field sources are assigned to the 7 most transmissive model intervals
(pre-stimulation), highest rate to most transmissive, as in the field choice of permeable intervals.
usage: python proto_domain.py NSEEDS"""
import os, sys, pickle, time, numpy as np
os.environ.setdefault('OMP_NUM_THREADS', '1')
from multiprocessing import Pool
import concept_campaign as cc, kinematic as K
from plot_backbones import state
from dfnhm.model import LinearTransient, fast_crosshole, decade_grid
from dfnhm.analysis import fit_grf, fit_theis
from dfnhm.mechanics import barton_bandis, bb_invert
# matched pre/post field tests (ISC_hydraulic_tests_inventory.xlsx): name, rate pre, rate post (mL/min), common duration (s)
PROTO = [('INJ2.P4 FS', 666.67, 666.67, 228960), ('PRP1.P1 SW', 400.0, 400.0, 1057), ('INJ1.P4 XW', 200.0, 200.0, 12106),
         ('INJ1.P1 FS', 50.0, 200.0, 23760), ('PRP1.P3 XW', 50.0, 50.0, 5449), ('PRP1.P2 SW', 50.0, 50.0, 1276), ('INJ2.P5 SW', 50.0, 50.0, 1185)]
MLMIN = 1e-6 / 60.0
FAC = float(os.environ.get('RATE_FAC', 1.0))

MATCH_SRC_DP = os.environ.get('MATCH_SRC_DP', '0') == '1'   # match model source overpressure to the field (detection / S, T)
SRC_DP_TARGET = {}   # source -> (dp_pre, dp_post) [Pa], set by sitesec
WINDOWS = {}   # (source, observer) -> fit window [s]; field windows so model and field fits use the same time span
# v7 (protocol v1.3 fitting of simulated curves, logged 2 Dec 2026). Default 'v6' keeps the original fit_theis path unchanged.
FIT_PROTO = os.environ.get('FIT_PROTO', 'v6')
SIGMA = {}        # (source, observer, 'pre'|'post') -> field noise sigma [kPa], set by sitesec under v13
LAST_CURVES = {}  # source -> (t, {observer: dp [Pa]}) of the last call (saved by sitesec when SAVE_CURVES=1)
def _fit_v13(tw, dp, d, Q, rho_g, wmax, sig):
    from dfnhm import derivfit as DF
    g = DF.diagnose(tw, dp / 1e3, wmax, sigma=sig)
    if not g['ok']: return dict(resp=False, r=d, D=np.nan, n=np.nan, D_theis=np.nan, S=np.nan, quality='C')
    th = DF.fit_curve(g['tb'], g['pb'], g['ts'], g['te'], d, False); gr = DF.fit_curve(g['tb'], g['pb'], g['ts'], g['te'], d, True)
    q = DF.quality(gr); use = th is not None and q in ('A', 'B')
    T = Q * rho_g / (4 * np.pi * th['C_kPa'] * 1e3) if use else np.nan     # same per-metre convention as fit_theis
    return dict(resp=True, r=d, D=gr['D'] if gr else np.nan, n=gr['n'] if gr else np.nan, D_theis=th['D'] if use else np.nan,
                S=T / th['D'] if use else np.nan, quality=q)
def tests(model, b, s, intervals, srcmap, post):
    sol = LinearTransient(model, b=b, s=s); x = {}; dpw = {}
    for src, (name, q0, q1, dur) in srcmap.items():
        Q = FAC * (q1 if post else q0) * MLMIN / cc.H; t = decade_grid(1.0, dur, 12); obs = [r for r in intervals if r != src]
        xh = fast_crosshole(model, src, obs, Q, t, sol); dpw[src] = float(xh['dp_well'].max())
        tgt = SRC_DP_TARGET.get(src) if MATCH_SRC_DP else None
        if tgt is not None:   # linear model: rescale the test so the source overpressure equals the field value
            sc = tgt[1 if post else 0] / max(dpw[src], 1e-30); Q = Q * sc
            xh = dict(xh, dp_obs={r: v * sc for r, v in xh['dp_obs'].items()}, dp_well=xh['dp_well'] * sc)
        P = model.net.nodes[model.net.wells[src]]; LAST_CURVES[src] = (np.asarray(t), {r: np.asarray(xh['dp_obs'][r]) for r in obs})
        for r in obs:
            dp = xh['dp_obs'][r]; d = np.hypot(*(model.net.nodes[model.net.wells[r]] - P)); tw = np.asarray(t)
            wmax = WINDOWS.get((src, r))
            if wmax: keep = tw <= wmax * (1 + 1e-9); tw, dp = tw[keep], dp[keep]
            if os.environ.get('FEAT_GRID', 'bins') == 'fixed':
                from dfnhm import derivfit as DF
                from scipy.interpolate import PchipInterpolator
                pos = tw > 0; te_ = float(tw[-1]); tf = 10 ** ((np.arange(0, int(np.floor(np.log10(te_) * DF.NBIN)) + 1) + 0.5) / DF.NBIN)
                tf = tf[(tf >= 1.0) & (tf <= te_)]; dp = PchipInterpolator(np.log(tw[pos]), dp[pos])(np.log(tf)); tw = tf
            if FIT_PROTO == 'v13':
                x[(src, r)] = _fit_v13(tw, dp, d, Q, model.fluid.rho_g, wmax or float(tw[-1]), SIGMA.get((src, r, 'post' if post else 'pre'), 0.03)); continue
            det = dp.max() >= cc.DP_DETECT
            g = fit_grf(tw, dp, d, dp_detect=cc.DP_DETECT) if det else dict(ok=False)
            th = fit_theis(tw, dp, d, Q, model.fluid.rho_g, dp_detect=cc.DP_DETECT) if det else dict(ok=False)
            x[(src, r)] = dict(resp=bool(det and th.get('ok')), r=d, D=g['D'] if g['ok'] else np.nan, n=g['n'] if g['ok'] else np.nan,
                               D_theis=th['D'] if th.get('ok') else np.nan, S=th['S'] if th.get('ok') else np.nan)
    return x, dpw

def job(sd):
    t0 = time.time()
    model, b0, b1, lt0, lt1, intervals, order, core = state(sd); fl = model.fluid; net = model.net
    comp = model.ambient_state()[1] - model.ambient_state()[0] * fl.c_w
    s0 = comp + b0 * fl.c_w; sn = np.maximum(model.sn_seg - model.p0, 0.0)
    s1 = np.where(np.abs(b1 - b0) > 1e-12, barton_bandis(bb_invert(b1, sn, model.mech), sn, model.mech)[1], comp) + b1 * fl.c_w
    # interval transmissivity = max T of segments touching the interval node
    Tint = {}
    for w in intervals:
        nd = net.wells[w]; m = (net.seg_i == nd) | (net.seg_j == nd)
        Tint[w] = (10 ** lt0[m]).max() if m.any() else 0.0
    ranked = sorted(intervals, key=lambda w: -Tint[w])[:len(PROTO)]
    srcmap = dict(zip(ranked, PROTO))
    x0, dp0 = tests(model, b0, s0, intervals, srcmap, False); x1, dp1 = tests(model, b1, s1, intervals, srcmap, True)
    m = K.metrics(x0, x1, order)
    return sd, dict(m=m, dpw0=dp0, dpw1=dp1, srcmap={k: v[0] for k, v in srcmap.items()}, npairs=len(x0)), time.time() - t0

if __name__ == '__main__':
    ns = int(sys.argv[1]); T0 = time.time(); res = {}
    with Pool(2) as pool:
        for sd, out, dt in pool.imap_unordered(job, range(3, 3 + ns)):
            res[sd] = out; print(f'seed {sd} ({dt:.0f} s, total {(time.time()-T0)/60:.1f} min)', flush=True)
    pickle.dump(res, open(os.path.join(cc.OUT, f'proto_domain_L80_f{FAC:g}.pkl'), 'wb'))
    law = pickle.load(open(os.path.join(cc.OUT, 'big_domain_L80.pkl'), 'rb'))
    F = dict(cc.FIELD, dlog_tc_theis=cc.FIELD['dlog_tc'], D_slope_theis=cc.FIELD['D_slope'])
    for k in ('resp_pre', 'resp_post', 'new', 'lost', 'up', 'down', 'dlog_tc_theis', 'D_slope_theis'):
        y = np.array([res[s]['m'][k] for s in res], float); yl = np.array([law[s]['m']['1d'][k] for s in law], float)
        print(f"{k:14s} field {F[k]:+.2f} | field protocol {np.nanmedian(y):+.2f} [{np.nanpercentile(y,10):+.2f},{np.nanpercentile(y,90):+.2f}] pct {100*np.mean(y[np.isfinite(y)] < F[k]):3.0f} | old (pressure-capped, 1 d) {np.nanmedian(yl):+.2f}")
    for nm in [p[0] for p in PROTO]:
        v0 = [res[s]['dpw0'][w] for s in res for w, n in res[s]['srcmap'].items() if n == nm]
        v1 = [res[s]['dpw1'][w] for s in res for w, n in res[s]['srcmap'].items() if n == nm]
        print(f'{nm:11s} source overpressure median pre {np.median(v0)/1e3:9.0f} kPa, post {np.median(v1)/1e3:9.0f} kPa')
