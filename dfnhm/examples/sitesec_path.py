"""Scenario v9P (pre-registered 6 Dec 2026, log rev 305): v9 local patch (LAM=0) + opening along least-resistance paths from the stimulated
interval to the PRP intervals that responded during that stimulation in the field. Wraps sitesec without changing it.
Usage: DPATH_UM=25 CTRL=0 TAG=_v9P25 python3 sitesec_path.py SEED0 NSEEDS"""
import os, sys, pickle, time, numpy as np, pandas as pd
os.environ.update(dict(SITE_L='80', SITE_DX='0.5', SUB='1', R_INT='0.5', SS_M='1e-7', FIT_WINDOWS='1', TAPER_R='0', SEG_RULES='1', BC='edge', MATCH_SRC_DP='0',
                       FIT_PROTO='v13', TSTRUCT='m14', DSCALE='1', HS1Z='', M14_SHIFT='4.0', RATE_FAC='4.0', LINE='1', LAM='0', OPEN_MODE='patch', OMP_NUM_THREADS='1'))
ARGS = sys.argv[1:]; sys.argv = ['sitesec_path.py']
import sitesec as SS
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra
DP = float(os.environ.get('DPATH_UM', '25')) * 1e-6; CTRL = os.environ.get('CTRL', '0') == '1'
XR = pd.read_csv('/home/claude/audited/figures_out/xhole_during_stim.csv'); RESP = {h: sorted(g[(g.kind == 'PRP') & g.resp].interval) for h, g in XR.groupby('hs')}
PRP = sorted(XR[XR.kind == 'PRP'].interval.unique())
_orig = SS._v8_inc
def path_cells(S, h):
    key = ('paths', h)
    if key in S: return S[key]
    m = S['model']; net = m.net; G = S['sub']; b, _ = SS.insitu(S, S['bz']); T = b ** 3 / (12 * m.fluid.mu); n = len(net.nodes)
    W = coo_matrix((np.maximum(net.seg_len, 1e-6) / np.maximum(T, 1e-30), (net.seg_i, net.seg_j)), shape=(n, n)).tocsr()
    src = int(net.wells[SS.INJ[h]]); tg = RESP.get(h, [])
    if CTRL: tg = list(np.random.default_rng([S['sd'], SS.ORDER.index(h)]).choice(PRP, len(tg), replace=False))
    _, pred = dijkstra(W, directed=False, indices=src, return_predecessors=True)
    eid = {(min(i, j), max(i, j)): e for e, (i, j) in enumerate(zip(net.seg_i, net.seg_j))}; segs = set()
    for iv in tg:
        x = int(net.wells[iv])
        if pred[x] < 0: continue
        while x != src: p = pred[x]; segs.add(eid[(min(p, x), max(p, x))]); x = p
    cells = np.isin(G['sid'], list(segs)) & ~np.asarray(G['bh'], bool); S[key] = cells; S.setdefault('path_info', {})[h] = dict(targets=list(tg), n_seg=len(segs), n_cells=int(cells.sum()))
    return cells
def _v8_inc_path(S, h, delta, placement):
    inc = _orig(S, h, delta, placement)
    if placement == 'real': inc = np.maximum(inc, np.where(path_cells(S, h), DP, 0.0))
    return inc
SS._v8_inc = _v8_inc_path
_job = SS.job
def job(sd):
    out = _job(sd); S_info = None
    return out
if __name__ == '__main__':
    from multiprocessing import Pool
    s0, ns = int(ARGS[0]), int(ARGS[1]); T0 = time.time()
    part = os.path.join(SS.cc.OUT, f"site{os.environ.get('TAG', '_v9P')}_parts"); os.makedirs(part, exist_ok=True)
    todo = [sd for sd in range(s0, s0 + ns) if not os.path.exists(os.path.join(part, f'patch_{sd}.pkl'))]
    with Pool(int(os.environ.get('NP', 2))) as pool:
        for sd, out, dt in pool.imap_unordered(SS.job, todo):
            out['params'].update(DPATH_UM=DP * 1e6, CTRL=CTRL, RESP=RESP); pickle.dump(out, open(os.path.join(part, f'patch_{sd}.pkl'), 'wb')); print(f'seed {sd} ({dt:.0f} s, total {(time.time()-T0)/60:.1f} min)', flush=True)
