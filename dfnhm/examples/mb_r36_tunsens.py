"""DESCRIPTIVE (15 Dec 2026, Bernard 09:34): all P2M connectivity metrics (p2m_metrics.state_metrics, unchanged: M1 thresholds, M2 backbone /
channelling, M3 seismic share with 48 rotated clouds, M4 local d_int, M5 invasion percolation) for the network we would carry forward:
M-B network 36 at its Phase 2b best fit (lowest held-out RMS, 0.91). Extra, tunnel-independent variants added here (not P2M definitions):
pair bottleneck log T_b itself, and d_w = log T_b - log T*_w (threshold of the intervals among themselves, without the tunnel).
Usage: python3 mb_r36_metrics.py [seed] -> out/mb_best_metrics/r<seed>.json
TUNNEL-COUPLING SENSITIVITY (mb_r36_tunsens.py, Bernard 09:53): same metrics with the tunnel coupling weakened, best-fit parameters
otherwise unchanged (not refitted). Variant A: logT_tunnel (skin multiplier on segments touching drained nodes) -1 relative to best fit;
B: TUN_BUF 0.5 m (default 1.5); C: TUN_SKIN -2 (band of SKIN_W 0.5 m outside the drained buffer, T x 10^-2). Also records the simulated
INJ2-4 response (field-equivalent kPa) at 9.3 h and 50 h for every observation interval, to show the change in boundary timing.
Usage: python3 mb_r36_tunsens.py base|A|B|C [seed] -> out/mb_best_metrics/r<seed>_tun<variant>.json"""
import os, sys, json, glob, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); os.chdir(HERE)
VAR = sys.argv[1]; assert VAR in ('base', 'A', 'B', 'C'); sd = int(sys.argv[2]) if len(sys.argv) > 2 else 36
OUT = os.path.join(HERE, 'out', 'mb_best_metrics'); os.makedirs(OUT, exist_ok=True); FN = os.path.join(OUT, f'r{sd}_tun{VAR}.json'); assert not os.path.exists(FN)
import p2_mb as P                                   # M-B environment, exactly as Phase 2b
extra = {'B': {'TUN_BUF': '0.5'}, 'C': {'TUN_SKIN': '-2'}}.get(VAR, {})
os.environ['ENV_OVERRIDE'] = json.dumps({**json.loads(os.environ['ENV_OVERRIDE']), **extra})
import p2m_metrics as PM
import concept_model_v15 as CM                       # record generated trace lengths for geometric p/pc (as v15_char.py)
_s, _b = CM._seg, CM.build
def seg(c, strike, l): PM._REC.append(np.asarray(l, float).copy()); return _s(c, strike, l)
def build(*a, **k): PM._REC.clear(); return _b(*a, **k)
CM._seg, CM.build = seg, build
import inv1_core as I, perc_inv1 as P1
I.SIG_FLOOR_MODEL = P.FLOOR
b0 = min([json.load(open(f)) for f in glob.glob(os.path.join(P.OUT, f'fit_r{sd}_*.json'))], key=lambda r: r['cost']); x = np.asarray(b0['x'], float)
fw = PM.forward(sd); P.R._FWS[sd] = fw; ne = I.NE
Sm = sys.modules[os.environ['SITESEC']]; assert (Sm.TUN_BUF, Sm.TUN_SKIN) == ({'B': (0.5, 0.0), 'C': (1.5, -2.0)}.get(VAR, (1.5, 0.0))), (Sm.TUN_BUF, Sm.TUN_SKIN)
if VAR == 'A': x[2 * ne] -= 1.0
b, _ = fw.properties(x[:ne], x[ne:2 * ne], x[2 * ne]); ev, rot = PM.projected_events(fw)
r = PM.state_metrics(fw, b, ev, rot); r.update(model='M-B', seed=sd, start=b0['start'], heldout_rms=b0['heldout']['rms_whitened'])
# tunnel-independent extras
m = fw.m; net = m.net; si, sj, n, a_to, a_seg, ptr = PM._graph(net); bh = np.asarray(fw.S['bh'], bool)
Tlog = np.log10(m.fluid.rho_g * b ** 3 / (12 * m.fluid.mu)); Tlog = np.where(bh, Tlog.max() + 5, Tlog)
W = {k: int(v) for k, v in net.wells.items()}; pairs = [(a, o) for (a, o) in fw.pairs if a in W and o in W]
bn = P1.bottlenecks(Tlog, si, sj, n, [(W[a], W[o]) for a, o in pairs])
r['pair_logTb'] = {f'{a}>{o}': float(bn[(W[a], W[o])]) for a, o in pairs}; r['pair_d_w'] = {k: v - r['logTstar_w'] for k, v in r['pair_logTb'].items()}
r['n_drained'] = int(len(net.outer_nodes)); r['n_segments'] = int(len(si)); r['variant'] = VAR; r['tun_param'] = float(x[2 * ne])
sim = fw.simulate(x[:ne], x[ne:2 * ne], x[2 * ne], False, pairs=[p for p in fw.pairs if p[0] == 'inj2p4']); r['inj2p4'] = {}
for rr in fw.F[fw.F.source == 'inj2p4'].itertuples():
    p = (rr.source, rr.obs)
    if p not in sim: continue
    t, dp, Q, _ = sim[p]; pos = t > 0; sc = float(rr.Qpre) * P.R.MLMIN / (Q * fw.H); f = lambda th: float(np.interp(np.log(th * 3600), np.log(t[pos]), dp[pos]) * sc)
    r['inj2p4'][rr.obs] = dict(dp_9h=f(9.3), dp_50h=f(50.0))
json.dump(r, open(FN, 'x'), indent=1, default=float); print('saved', FN)
