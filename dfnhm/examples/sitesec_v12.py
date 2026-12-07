"""Scenario v12 (pre-registered 7 Dec 2026, Docs log). v11 network (BC tunnel, TUN_BUF 1.5 m, v11 stage-1 calibration) and local patch at the
stimulated interval (delta fitted to the pulse-test gain, R_NEAR 1.5 m, LAM 0), PLUS, at each stimulation, an opening along the least-resistance
path (Dijkstra on L/T of the pre-stimulation network) from the stimulated interval to every PRP interval that responded during that stimulation,
scaled by its response strength: increment = DPATH x w_i, w_i = r_i / max_j r_j (r = peak monitoring dp / injection dp, xhole_during_stim.csv).
Overlapping paths take the larger increment; the total increment is the max of the local patch and the paths. Borehole cells excluded.
CTRL=1 (control): same number of targets drawn at random among the 7 PRP intervals, carrying the same weights in random order (rng [seed, HS index, 12]).
Usage (run_v12.py does this): DPATH_UM=50 CTRL=0 TAG=_v12cal50 NP=6 python sitesec_v12.py SEED0 NSEEDS. Never writes into a folder made with another configuration."""
import os, sys, json, pickle, time, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
CAL = json.load(open(os.path.join(HERE, 'out', 'concept_campaign', 'v11_calibration.json')))
os.environ.update(dict(SITE_L='80', SITE_DX='0.5', SUB='1', R_INT='0.5', SS_M='1e-7', FIT_WINDOWS='1', TAPER_R='0', SEG_RULES='1', BC='tunnel', TUN_BUF='1.5', MATCH_SRC_DP='0',
                       FIT_PROTO='v13', SAVE_CURVES='1', TSTRUCT='m14', DSCALE='1', HS1Z='', M14_SHIFT=str(CAL['M14_SHIFT']), RATE_FAC=str(20 / CAL['H']), LINE=str(CAL['LINE']),
                       LAM='0', OPEN_MODE='patch', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1'))
ARGS = sys.argv[1:]; sys.argv = ['sitesec_v12.py']
import sitesec as SS
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra
DP = float(os.environ.get('DPATH_UM', '50')) * 1e-6; CTRL = os.environ.get('CTRL', '0') == '1'
XR = pd.read_csv(os.path.join(HERE, '..', '..', 'data', 'xhole_during_stim.csv'))
XP = XR[(XR.kind == 'PRP') & XR.resp].copy(); XP['w'] = XP.groupby('hs').r.transform(lambda r: r / r.max())
W = {h: dict(zip(g.interval, g.w)) for h, g in XP.groupby('hs')}; PRP = sorted(XR[XR.kind == 'PRP'].interval.unique())
_orig = SS._v8_inc
def path_inc(S, h):
    key = ('v12path', h)
    if key in S: return S[key]
    m = S['model']; net = m.net; G = S['sub']; b, _ = SS.insitu(S, S['bz']); T = b ** 3 / (12 * m.fluid.mu); n = len(net.nodes)
    Wg = coo_matrix((np.maximum(net.seg_len, 1e-6) / np.maximum(T, 1e-30), (net.seg_i, net.seg_j)), shape=(n, n)).tocsr()
    tw = dict(W.get(h, {}))
    if CTRL:
        rng = np.random.default_rng([S['sd'], SS.ORDER.index(h), 12]); tg = list(rng.choice(PRP, len(tw), replace=False)); tw = dict(zip(tg, rng.permutation(list(tw.values()))))
    src = int(net.wells[SS.INJ[h]]); _, pred = dijkstra(Wg, directed=False, indices=src, return_predecessors=True)
    eid = {(min(i, j), max(i, j)): e for e, (i, j) in enumerate(zip(net.seg_i, net.seg_j))}; seginc = np.zeros(len(net.seg_i))
    for iv, w in tw.items():
        x = int(net.wells[iv]); segs = []
        if pred[x] < 0: continue
        while x != src: p = pred[x]; segs.append(eid[(min(p, x), max(p, x))]); x = p
        seginc[segs] = np.maximum(seginc[segs], DP * w)
    inc = np.where(np.asarray(G['bh'], bool), 0.0, seginc[G['sid']]); S[key] = inc
    S.setdefault('v12_info', {})[h] = dict(targets={k: round(float(v), 3) for k, v in tw.items()}, n_cells=int((inc > 0).sum()))
    return inc
def _v8_inc_v12(S, h, delta, placement):
    inc = _orig(S, h, delta, placement)
    return np.maximum(inc, path_inc(S, h)) if placement == 'real' else inc
SS._v8_inc = _v8_inc_v12
if __name__ == '__main__':
    from multiprocessing import Pool
    SIG = dict(scenario='v12', DPATH_um=DP * 1e6, CTRL=CTRL, LAM=0, BC='tunnel', TUN_BUF=1.5, calibration=CAL, weights=W)
    s0, ns = int(ARGS[0]), int(ARGS[1]); T0 = time.time()
    part = os.path.join(SS.cc.OUT, f"site{os.environ['TAG']}_parts"); assert 'v12' in part, 'tag must contain v12'; os.makedirs(part, exist_ok=True)
    sigf = os.path.join(part, 'CONFIG.json')
    if os.path.exists(sigf): assert json.load(open(sigf)) == json.loads(json.dumps(SIG)), f'{part} was created with another configuration: refusing to write'
    else: json.dump(SIG, open(sigf, 'w'))
    todo = [sd for sd in range(s0, s0 + ns) if not os.path.exists(os.path.join(part, f'patch_{sd}.pkl'))]
    with Pool(int(os.environ.get('NP', 2))) as pool:
        for sd, out, dt in pool.imap_unordered(SS.job, todo):
            out['params'].update(SIG); pickle.dump(out, open(os.path.join(part, f'patch_{sd}.pkl'), 'wb')); print(f'seed {sd} ({dt:.0f} s, total {(time.time()-T0)/60:.1f} min)', flush=True)
