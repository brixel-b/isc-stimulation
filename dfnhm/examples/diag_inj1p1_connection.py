"""INJ1.1 connection diagnosis (pre-registered in the Docs log, 6 Dec 2026, rev 325). Descriptive; no model change, no new simulation runs.
Pre-stimulation networks rebuilt from seed with the settings of the chosen model (MODEL=v9: v9_best_config.json; MODEL=v7: run_v7_main.sh).
Per source (inj1p1; controls inj1p4, inj2p4), steady injection, p = 0 on the Dirichlet (edge) nodes, same conductances as the test solver:
  outflow share by edge side and by structure of the exiting segment; dissipation share by class; widest path to the edge (bottleneck T, length, classes).
usage: MODEL=v9 python3 diag_inj1p1_connection.py 27 50   -> figures_out/diag_inj1p1_<MODEL>.csv (never overwrites)"""
import os, sys, json
MODEL = os.environ.get('MODEL', 'v9'); s0, s1 = int(sys.argv[1]), int(sys.argv[2])
if MODEL == 'v9':
    C = json.load(open('v9_best_config.json')); os.environ.update({**C['network_env'], **C['stimulation_env']})
elif MODEL == 'v7':
    os.environ.update(dict(SITE_L='80', SITE_DX='0.5', SUB='1', R_INT='0.5', SS_M='1e-7', FIT_WINDOWS='1', TAPER_R='0', DELTA='80e-6', EV_DIST='1.0', F_CLOSE='0.35',
                           SEG_RULES='1', BC='edge', MATCH_SRC_DP='0', FIT_PROTO='v13', ALPHA='1e5', BG='1e4', LINE='1', RATE_FAC='4'))
os.environ.update(TAG='_diag', OMP_NUM_THREADS='1'); sys.argv = ['x']
import numpy as np, pandas as pd, warnings, heapq; warnings.filterwarnings('ignore')
import scipy.sparse as sp; from scipy.sparse.linalg import spsolve
import concept_model as CM
_INFO = {}; _b = CM.build
def _cap(*a, **k):
    m, i = _b(*a, **k); _INFO['i'] = i; return m, i
CM.build = _cap
import sitesec as Z
from dfnhm.flow import laplacian
OUTF = os.environ.get('DIAG_OUT', f'/home/claude/audited/figures_out/diag_inj1p1_{MODEL}.csv'); assert not os.path.exists(OUTF), OUTF
SRCS = ['inj1p1', 'inj1p4', 'inj2p4']
def classes(S, info):
    net = S['model'].net; fid = net.seg_fid; core_name = {f: n for n, f in info['core_fid'].items()}
    lab = np.array(['background'] * len(fid), dtype=object)
    lab[S['fz']] = 'fault zone'; lab[S['bh']] = 'borehole'
    for f, n in core_name.items(): lab[fid == f] = 'core ' + n
    return lab
def widest(net, T, src, dset):
    """max-bottleneck path from src to any Dirichlet node (Dijkstra on -min T)."""
    n = len(net.nodes); adj = [[] for _ in range(n)]
    for e, (i, j) in enumerate(zip(net.seg_i, net.seg_j)): adj[i].append((j, e)); adj[j].append((i, e))
    best = np.zeros(n); best[src] = np.inf; prev = -np.ones(n, int); pe = -np.ones(n, int); h = [(-np.inf, src)]; done = np.zeros(n, bool)
    while h:
        nb, u = heapq.heappop(h); nb = -nb
        if done[u]: continue
        done[u] = True
        if u in dset: return nb, u, prev, pe
        for v, e in adj[u]:
            w = min(nb, T[e])
            if w > best[v]: best[v] = w; prev[v] = u; pe[v] = e; heapq.heappush(h, (-w, v))
    return np.nan, -1, prev, pe
rows = []
for sd in range(s0, s1 + 1):
    S = Z.setup(sd); info = _INFO['i']; m = S['model']; net = m.net
    b, sto = Z.insitu(S, S['bz']); from dfnhm.flow import nodal_sum; Cn = nodal_sum(net, net.seg_len * sto); Tseg = b ** 3 / (12 * m.fluid.mu); lab = classes(S, info)
    A = laplacian(net, Tseg).tocsr(); dirn = np.asarray(net.outer_nodes); dset = set(dirn.tolist())
    from scipy.sparse.csgraph import connected_components
    pos_T = Tseg > 0; G = sp.coo_matrix((np.ones(pos_T.sum()), (net.seg_i[pos_T], net.seg_j[pos_T])), shape=(len(net.nodes),) * 2)
    ncomp, cl = connected_components(G, directed=False); live = np.isin(cl, np.unique(cl[dirn]))      # nodes hydraulically connected to the edge
    free = np.setdiff1d(np.where(live)[0], dirn); pos = -np.ones(len(net.nodes), int); pos[free] = np.arange(len(free))
    Aff = A[free][:, free].tocsc(); lo, hi = net.nodes.min(0), net.nodes.max(0)
    for src in SRCS:
        nd = net.wells[src]
        if not live[nd]: rows.append(dict(model=MODEL, seed=sd, source=src, connected=False)); print(sd, src, 'not connected to edge'); continue
        q = np.zeros(len(free)); q[pos[nd]] = 1.0; p = np.zeros(len(net.nodes)); p[free] = spsolve(Aff, q)
        g = Tseg / np.maximum(net.seg_len, 1e-12); dp = p[net.seg_i] - p[net.seg_j]; diss = np.where(pos_T, g * dp ** 2, 0.0); ds = diss.sum()
        r = dict(model=MODEL, seed=sd, source=src, connected=True, p_src=p[nd], tau_s=float(np.sum(Cn * p)))   # steady-state time constant: stored volume at steady state / Q
        for c in sorted(set(lab)): r['diss ' + c] = diss[lab == c].sum() / ds
        ex = np.isin(net.seg_i, dirn) ^ np.isin(net.seg_j, dirn)              # segments leaving through the edge
        fl = np.abs(g * dp)[ex]; ftot = fl.sum(); xy = np.where(np.isin(net.seg_i[ex], dirn)[:, None], net.nodes[net.seg_i[ex]], net.nodes[net.seg_j[ex]])
        side = np.select([xy[:, 0] <= lo[0] + 1e-6, xy[:, 0] >= hi[0] - 1e-6, xy[:, 1] <= lo[1] + 1e-6], ['left', 'right', 'bottom'], 'top')
        for sname in ('left', 'right', 'bottom', 'top'): r['out ' + sname] = fl[side == sname].sum() / ftot
        for c in sorted(set(lab[ex])): r['out ' + c] = fl[lab[ex] == c].sum() / ftot
        bn, end, prev, pe = widest(net, Tseg, nd, dset); es = []; u = end
        while u != nd and u >= 0: es.append(pe[u]); u = prev[u]
        es = np.array(es, int); r.update(bottleneck_logT=np.log10(bn) if np.isfinite(bn) else np.nan, path_len=net.seg_len[es].sum(),
                                         path_classes='+'.join(sorted(set(lab[es]))), path_core_frac=net.seg_len[es][np.char.startswith(lab[es].astype(str), 'core')].sum() / max(net.seg_len[es].sum(), 1e-9),
                                         straight_dist_to_edge=float(min(net.nodes[nd, 0] - lo[0], hi[0] - net.nodes[nd, 0], net.nodes[nd, 1] - lo[1], hi[1] - net.nodes[nd, 1])))
        rows.append(r); print(sd, src, f"tau {r['tau_s']:.3g} s", f"bottleneck {r['bottleneck_logT']:.2f}", f"path {r['path_len']:.1f} m", r['path_classes'], flush=True)
pd.DataFrame(rows).to_csv(OUTF, index=False); print('wrote', OUTF)
