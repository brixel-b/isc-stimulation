"""DESCRIPTIVE (15 Dec 2026, Bernard 12:32): critical-path and invasion-percolation state of the best network of each model
(lowest held-out RMS; network 36 in both), pre-stimulation and after the full sequence (HS1) under variants A and B, with the
same code paths as Phase 3 (p3_model environment, field-equivalent increments, variant masks, P2M definitions):
  T*_w   = lowest log T at which all test intervals of the main cluster join (perc_inv1.crit, tunnel-independent);
  critical backbone = union of max-min (maximum spanning tree) paths joining the intervals; bottleneck = its weakest segment;
  IP     = invasion percolation from INJ1-1 and INJ2-4 to 25 m (perc4_radial_theory.invasion_from), T*_IP(25 m) = min T invaded.
v2: T*_w and the backbone are ALSO computed over the 10 injection intervals only (T*_inj), because with all 17 intervals T*_w is
  degenerate (-11.5, set by a single sealed segment isolating PRP1-1, as found in A4/P1).
usage: python3 post_hoc/perc_best_extract_v2.py mb|v15 -> out/perc_best_v2/<model>.npz (never overwritten)"""
import os, sys, numpy as np
MODEL = sys.argv[1]; EX = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, EX); os.chdir(EX)
OUT = os.path.join(EX, 'out', 'perc_best_v2'); os.makedirs(OUT, exist_ok=True); FN = os.path.join(OUT, f'{MODEL}.npz'); assert not os.path.exists(FN)
sys.argv = ['p3_model.py', MODEL, 'steps']
import p3_model as PMOD
P3, PM = PMOD.P3, PMOD.PM
import perc_inv1 as P1, perc4_radial_theory as P4
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import minimum_spanning_tree, breadth_first_order, connected_components
best = 36; sd, nm, x = [m for m in P3.members(False) if int(m[0]) == best][0]
fw = PM.forward(sd); net, m = fw.m.net, fw.m; si, sj, n, a_to, a_seg, ptr = PM._graph(net); X = np.asarray(net.nodes)
bh = np.asarray(fw.S['bh'], bool); lab = connected_components(coo_matrix((np.ones(len(si)), (si, sj)), shape=(n, n)), directed=False)[1]
W0 = {k: int(v) for k, v in net.wells.items()}; main_ = np.bincount(lab[list(W0.values())]).argmax(); W = {k: v for k, v in W0.items() if lab[v] == main_}
MK = {v: P3.masks(fw, v) for v in ('A', 'B')}
D = dict(seed=int(sd), model=MODEL, seg=np.stack([X[si], X[sj]], 1), tun=np.asarray(fw.tun_seg, bool), bh=bh,
         wells_names=np.array(list(W0)), wells_xy=np.array([X[v] for v in W0.values()]), main_wells=np.array(list(W)),
         tunnel_nodes=X[[int(k) for k in net.outer_nodes]])
for st, inc in (('pre', np.zeros(len(fw.u['sid']))), ('A', P3.increment(fw, MK['A'], 'HS1')), ('B', P3.increment(fw, MK['B'], 'HS1'))):
    b, _, _ = P3.props(fw, x, inc); Tl = np.log10(m.fluid.rho_g * b ** 3 / (12 * m.fluid.mu)); Tg = np.where(bh, Tl.max() + 5, Tl)
    Tw = P1.crit(Tg, si, sj, n, [[v] for v in W.values()]); WI = {k: v for k, v in W.items() if k in PM.INTERVALS}
    Ti = P1.crit(Tg, si, sj, n, [[v] for v in WI.values()]); D[f'{st}|Tstar_inj'] = Ti
    w = (Tg.max() + 1.0) - Tg; M = minimum_spanning_tree(coo_matrix((w, (si, sj)), shape=(n, n)).tocsr()); M = (M + M.T).tocsr()
    segid = {}; 
    for k, (a, c) in enumerate(zip(si, sj)):
        if (min(a, c), max(a, c)) not in segid or Tg[k] > Tg[segid[(min(a, c), max(a, c))]]: segid[(min(a, c), max(a, c))] = k
    root = list(WI.values())[0]; _, pred = breadth_first_order(M, root, directed=False, return_predecessors=True); back = set()
    for v in WI.values():
        y = v
        while y != root: p = pred[y]; back.add(segid[(min(p, y), max(p, y))]); y = p
    back = np.array(sorted(back), int); bott = back[np.argmin(Tg[back])]
    D[f'{st}|logT'] = Tl; D[f'{st}|Tstar_w'] = Tw; D[f'{st}|backbone'] = back; D[f'{st}|bottleneck'] = bott; D[f'{st}|inc'] = inc
    D[f'{st}|opened'] = np.bincount(fw.u['sid'], inc > 0, len(si)) > 0
    adj = Tg[a_seg]
    for src in ('inj1p1', 'inj2p4'):
        s = W0[src]; d = np.hypot(*(X - X[s]).T); Tq, rq, sq = P4.invasion_from(n, ptr, a_to, adj, a_seg, s, d)
        k25 = np.searchsorted(rq, 25, side='left') + 1; D[f'{st}|ip_{src}_seg'] = sq[:k25]; D[f'{st}|ip_{src}_T'] = Tq[:k25]; D[f'{st}|ip_{src}_r'] = rq[:k25]
        D[f'{st}|ip_{src}_Tstar'] = float(np.min(Tq[:k25]))
    print(MODEL, st, 'T*_w', round(Tw, 2), 'T*_inj', round(Ti, 2), 'bottleneck seg', bott, 'backbone n', len(back), 'IP T*', {k[-11:]: round(v, 2) for k, v in D.items() if k.startswith(st) and k.endswith('Tstar')}, flush=True)
np.savez(FN, **D); print('saved', FN)
