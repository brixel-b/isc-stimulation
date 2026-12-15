"""DESCRIPTIVE (15 Dec 2026, Bernard 09:34): all P2M connectivity metrics (p2m_metrics.state_metrics, unchanged: M1 thresholds, M2 backbone /
channelling, M3 seismic share with 48 rotated clouds, M4 local d_int, M5 invasion percolation) for the network we would carry forward:
M-B network 36 at its Phase 2b best fit (lowest held-out RMS, 0.91). Extra, tunnel-independent variants added here (not P2M definitions):
pair bottleneck log T_b itself, and d_w = log T_b - log T*_w (threshold of the intervals among themselves, without the tunnel).
Usage: python3 mb_r36_metrics.py [seed] -> out/mb_best_metrics/r<seed>.json"""
import os, sys, json, glob, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); os.chdir(HERE)
sd = int(sys.argv[1]) if len(sys.argv) > 1 else 36
OUT = os.path.join(HERE, 'out', 'mb_best_metrics'); os.makedirs(OUT, exist_ok=True); FN = os.path.join(OUT, f'r{sd}.json'); assert not os.path.exists(FN)
import p2_mb as P                                   # M-B environment, exactly as Phase 2b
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
b, _ = fw.properties(x[:ne], x[ne:2 * ne], x[2 * ne]); ev, rot = PM.projected_events(fw)
r = PM.state_metrics(fw, b, ev, rot); r.update(model='M-B', seed=sd, start=b0['start'], heldout_rms=b0['heldout']['rms_whitened'])
# tunnel-independent extras
m = fw.m; net = m.net; si, sj, n, a_to, a_seg, ptr = PM._graph(net); bh = np.asarray(fw.S['bh'], bool)
Tlog = np.log10(m.fluid.rho_g * b ** 3 / (12 * m.fluid.mu)); Tlog = np.where(bh, Tlog.max() + 5, Tlog)
W = {k: int(v) for k, v in net.wells.items()}; pairs = [(a, o) for (a, o) in fw.pairs if a in W and o in W]
bn = P1.bottlenecks(Tlog, si, sj, n, [(W[a], W[o]) for a, o in pairs])
r['pair_logTb'] = {f'{a}>{o}': float(bn[(W[a], W[o])]) for a, o in pairs}; r['pair_d_w'] = {k: v - r['logTstar_w'] for k, v in r['pair_logTb'].items()}
r['n_drained'] = int(len(net.outer_nodes)); r['n_segments'] = int(len(si))
json.dump(r, open(FN, 'x'), indent=1, default=float); print('saved', FN)
