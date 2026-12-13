"""DESCRIPTIVE check, variant of p3_diag_dechoke.py: interval cells conditioned to the measured pulse T x 10^M14_SHIFT (same units as
the rest of the network; keeps the measured contrasts between intervals), interval multiplier 0. Output key 'dechoke' = this state.
 (13 Dec 2026, Bernard 11:07 "1"; not pre-registered, no frozen result changed): are the P2M S1-vs-S3 baseline readings
(R3 d_int, R5 r_b) robust to the interval choke found in p3_diag_interval_choke.py?
States per admissible network, best Phase 2 fit x:
  cond   : frozen model as used (interval cells = measured pulse T, fitted interval multiplier)   -> must reproduce out/p2m baseline
  dechoke: same network and seed with the pulse-test overwrite disabled (interval cells keep trend + M14_SHIFT like all other cells),
           all fitted multipliers kept except the interval multiplier, set to 0.
Metrics: p2m_metrics.state_metrics (no event clouds).  Usage: python3 p3_diag_dechoke.py SEED   -> out/p3_diag_dechoke/r{SEED}.json"""
import os, sys, json, glob, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import p2m_metrics as PM
PM.setup_env(); os.chdir(HERE)
import inv1_core as I
sd = int(sys.argv[1]); OUT = os.path.join(HERE, 'out', 'p3_diag_shiftcond'); fn = os.path.join(OUT, f'r{sd}.json'); assert not os.path.exists(fn), fn
P2 = os.path.join(HERE, 'out', 'p2_baseline'); x = np.array(min([json.load(open(f)) for f in glob.glob(os.path.join(P2, f'fit_r{sd}_*.json'))], key=lambda r: r['cost'])['x'])
fw = PM.forward(sd); Z = fw.Z
b, _ = fw.properties(x[:I.NE], x[I.NE:2 * I.NE], x[2 * I.NE]); r_c = PM.state_metrics(fw, b)
T0 = dict(Z.T0_IV); Z.T0_IV.update({k: v * 10 ** Z.M14_SHIFT for k, v in T0.items()})
try: fwU = PM.forward(sd)
finally: Z.T0_IV.clear(); Z.T0_IV.update(T0)
iv = fw.el == 8; same = bool(np.allclose(fw.b0[~iv], fwU.b0[~iv])) and bool(np.array_equal(fw.el, fwU.el))
xu = x.copy(); xu[I.ELEM.index('interval')] = 0.0
bU, _ = fwU.properties(xu[:I.NE], xu[I.NE:2 * I.NE], xu[2 * I.NE]); r_u = PM.state_metrics(fwU, bU)
mu = fw.m.fluid.mu; lt = lambda bb: np.log10(bb ** 3 / (12 * mu))
fT = 10 ** x[I.ELEM.index('interval')]
dl = float(np.median(lt(fwU.b0[iv]) - lt(fw.b0[iv] * fT ** (1 / 3))))
os.makedirs(OUT, exist_ok=True)
json.dump(dict(seed=sd, other_cells_identical=same, interval_mult=float(x[I.ELEM.index('interval')]), median_dlogT_interval_cells_dechoke_minus_fitted=dl,
               cond=r_c, dechoke=r_u), open(fn, 'x'), indent=1, default=float)
print(sd, 'same', same, 'dlogT', round(dl, 2), flush=True)
