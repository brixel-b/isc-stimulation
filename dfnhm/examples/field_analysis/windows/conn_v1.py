"""Connectivity / channelling metrics on the current framework (24 Dec 2026, DESCRIPTIVE; definitions in the running log before running).
p2m_metrics.state_metrics unchanged (M1, M2, M4, M5; p/pc and M3 not computed), outer 160 m edge as drained boundary for the steady metrics.
States: pre, K1, K2 (out/conn_states_v7), K5, Kcs, K5cs (out/scen_discrim_v6), PC = pre with the main flowing fracture closed by 2 log.
usage (from dfnhm/examples/field_analysis/windows): python3 conn_v1.py <seed> -> out/conn_v1/r<seed>.json"""
import os, sys, json, numpy as np
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, '..', '..')); sys.path[:0] = [WD, EX, os.path.dirname(EX)]
sd = int(sys.argv[1]); OUT = os.path.join(EX, 'out', 'conn_v1'); os.makedirs(OUT, exist_ok=True); fn = os.path.join(OUT, f'r{sd}.json'); assert not os.path.exists(fn)
os.environ['P2N_BC'] = 'noflow'
import p2n_core as C
CAL = json.load(open(os.path.join(EX, 'out', 'p2n', 'v16u8_L160_noflow', '2a_choice.json')))
I = C.setup_env('v16u8', CAL, 160); M = C.Model(I, sd); fw = M.fw
cwd = os.getcwd(); import p2m_metrics as PM; os.chdir(cwd)
from dfnhm.backbone import analyse
Z6 = np.load(os.path.join(EX, 'out', 'scen_discrim_v6', 'v16u8', f'seg_{sd}.npz')); Z7 = np.load(os.path.join(EX, 'out', 'conn_states_v7', 'v16u8', f'seg_{sd}.npz'))
assert np.allclose(Z6['b_pre'], Z7['b_pre'])
B = dict(pre=Z6['b_pre'], K1=Z7['b_K1'], K2=Z7['b_K2'], K5=Z6['b_K5'], Kcs=Z6['b_Kcs'], K5cs=Z6['b_K5cs'])
class F: pass
sh = F(); sh.m = fw.m; sh.S = fw.S; sh.pairs = M.pairs; sh.geo_ppc = np.nan
net = fw.m.net
X = np.asarray(net.nodes); lo, hi = X.min(0), X.max(0); edge = np.where((np.abs(X - lo) < 1e-6).any(1) | (np.abs(X - hi) < 1e-6).any(1))[0]
n_outer_model = len(net.outer_nodes); type(net).outer_nodes = property(lambda self: edge)   # closed-edge model has no drained nodes; the 160 m edge nodes serve as the steady-flow boundary
bh = np.asarray(fw.S['bh'], bool); ln = np.asarray(net.seg_len); fid = np.asarray(net.seg_fid)
W = sorted({a for a, _ in M.pairs}); wq = np.zeros(len(ln))
for s in W:
    A = analyse(fw.m, B['pre'], mode='radial', well=s); q = np.abs(A['field']['q']); q[~A['field']['live']] = 0; wq += ln * q / max(abs(A['Q']), 1e-300)
pf = np.bincount(fid[~bh], wq[~bh], fid.max() + 1); main = int(np.argmax(pf))
B['PC'] = np.where((fid == main) & ~bh, B['pre'] * 10 ** (-2 / 3), B['pre'])
res = dict(seed=sd, n_outer_model=n_outer_model, n_edge_nodes=int(len(edge)), domain=[lo.tolist(), hi.tolist()], pc_fracture=main, pc_flow_share=float(pf[main] / pf.sum()), pc_length=float(ln[(fid == main) & ~bh].sum()), states={})
for k, b in B.items():
    r = PM.state_metrics(sh, np.asarray(b, float)); res['states'][k] = r
    m2 = r['M2']; m5 = r['M5']
    print(sd, k, 'Tw %.2f' % r['logTstar_w'], 'dQ %.3f' % np.median([v['d_Q'] for v in m2.values()]), 'L90 %.3f' % np.median([v['L90'] for v in m2.values()]),
          'Lflow %.0f' % np.median([v['L_flow'] for v in m2.values()]), 'IPTb %.2f' % np.median([v['logT_b'] for v in m5.values()]),
          'rb %.1f' % np.median([v['r_b'] for v in m5.values()]), 'Tb10 %.2f' % np.median([v['TstarIP']['10'] for v in m5.values() if v['TstarIP']['10'] is not None]), flush=True)
def enc(o):
    if isinstance(o, (np.floating, np.integer)): return o.item()
    raise TypeError(type(o))
with open(fn, 'x') as h: json.dump(res, h, default=enc)
