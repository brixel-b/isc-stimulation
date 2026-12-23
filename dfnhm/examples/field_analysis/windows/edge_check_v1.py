"""Edge check for framework v2 step B (23 Dec 2026; DESCRIPTIVE; Bernard 16:58: 160 m domain, fixed-pressure edge first).
For a geometry (G1 = v16u8, G0 = mb) and domain size SITE_L, at the conditioned state (first-stage choice from p2n_run.py --part 2a
--site_l L, element multipliers 0), seeds 27-50:
  topology screen (plan 12.C): responding pairs without any flow path (log T > -14), passes if <= 2
  edge share (plan 12.B/D): share of the pairs used in step 2 (fitted + held-out rows) whose simulated record shows the edge before the
  field window end (same definition as boundary_early_share in step 2); bar <= 10 %.
  up excess (23 Dec, closed-edge check, edge_lib.up_early): share of those pairs where the simulated record shows the upward
  (closed-boundary) signature within the field window but the field record of the pair does not (out/field_up_check_v1.json); bar <= 10 %.
It deliberately does NOT compute or print onset or silent-pair misfits: those are the baseline bars of 12.D, read only after registration.
usage (server, from dfnhm/examples/field_analysis/windows): python3 edge_check_v1.py <mb|v16u8> <site_l> --np 8
       python3 edge_check_v1.py <model> <site_l> --np 8 --screen_scaling 8   (prints the screened scaling seeds and exits)
  -> out/edge_check_v1/<model>_L<site_l>/r<seed>.json and summary.json"""
import os, sys, json, argparse, numpy as np
from multiprocessing import Pool
A = argparse.ArgumentParser(); A.add_argument('model', choices=['mb', 'v16u8']); A.add_argument('site_l', type=int); A.add_argument('--np', type=int, default=2); A.add_argument('--screen_scaling', type=int, default=0)
a = A.parse_args()
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, '..', '..')); sys.path[:0] = [WD, EX, os.path.dirname(EX)]
BCS = '' if os.environ.get('P2N_BC', 'edge') == 'edge' else '_' + os.environ['P2N_BC']
SRC = os.path.join(os.environ.get('P2N_OUT', os.path.join(EX, 'out', 'p2n')), (a.model if a.site_l == 80 else f'{a.model}_L{a.site_l}') + BCS)
OUT = os.path.join(os.environ.get('EDGE_OUT', os.path.join(EX, 'out', 'edge_check_v1')), f'{a.model}_L{a.site_l}' + BCS); os.makedirs(OUT, exist_ok=True)
SEEDS = [int(v) for v in os.environ.get('EDGE_SEEDS', '').split(',') if v] or list(range(27, 51))

FUP = {tuple(v) for v in json.load(open(os.path.join(EX, 'out', 'field_up_check_v1.json')))['flagged']}   # field pairs whose own window shows the upward signature

def topo(sd):
    """topology screen only (no simulation), for choosing the scaling seeds"""
    import p2n_core as C
    from scipy.sparse import coo_matrix; from scipy.sparse.csgraph import connected_components
    worst = 0
    for line in (1,):   # line source only: with a point source the source node can miss every fracture (23 Dec test: seeds 28, 29 lose whole intervals)
        I = C.setup_env(a.model, dict(M14_SHIFT=2.0, H=40.0, LINE=line), a.site_l); M = C.Model(I, sd); fw = M.fw; net = fw.m.net
        b, _ = fw.properties(np.zeros(9), np.zeros(9), 0.0); lT = np.log10(fw.m.fluid.rho_g * b ** 3 / (12 * fw.m.fluid.mu)); k = lT > -14
        si, sj = np.asarray(net.seg_i)[k], np.asarray(net.seg_j)[k]; nn = len(net.nodes)
        _, lab = connected_components(coo_matrix((np.ones(len(si)), (si, sj)), shape=(nn, nn)), directed=False)
        resp = set(zip(C.P.source[C.P.pre_3 == 'RESPONDS'], C.P.obs[C.P.pre_3 == 'RESPONDS']))
        worst = max(worst, sum(1 for s, o in M.pairs if (s, o) in resp and lab[net.wells[s]] != lab[net.wells[o]]))
    return sd, worst

def job(sd):
    fn = os.path.join(OUT, f'r{sd}.json')
    if os.path.exists(fn): return json.load(open(fn))
    import p2n_core as C
    cal = json.load(open(os.path.join(SRC, '2a_choice.json'))); I = C.setup_env(a.model, cal, a.site_l)
    M = C.Model(I, sd); fw = M.fw; net = fw.m.net
    from scipy.sparse import coo_matrix; from scipy.sparse.csgraph import connected_components
    b, _ = fw.properties(np.zeros(9), np.zeros(9), 0.0); lT = np.log10(fw.m.fluid.rho_g * b ** 3 / (12 * fw.m.fluid.mu)); k = lT > -14
    si, sj = np.asarray(net.seg_i)[k], np.asarray(net.seg_j)[k]; nn = len(net.nodes)
    _, lab = connected_components(coo_matrix((np.ones(len(si)), (si, sj)), shape=(nn, nn)), directed=False)
    resp = set(zip(C.P.source[C.P.pre_3 == 'RESPONDS'], C.P.obs[C.P.pre_3 == 'RESPONDS']))
    disc = [f'{s}>{o}' for s, o in M.pairs if (s, o) in resp and lab[net.wells[s]] != lab[net.wells[o]]]
    f = M.features(np.zeros(18)); win = sorted(set(p for p, kk, y in C.rows(False, M.pairs) + C.rows(True, M.pairs)))
    r = dict(seed=sd, model=a.model, site_l=a.site_l, cal=cal, n_disconnected=len(disc), disconnected=disc, passes=len(disc) <= 2,
             n_pairs_edge=len(win), edge_share=float(np.mean([f[q]['bnd_early'] for q in win])) if win else None,
             up_share=float(np.mean([f[q]['up_early'] for q in win])) if win else None,
             up_excess_share=float(np.mean([f[q]['up_early'] and (q[0], q[1], 'pre') not in FUP for q in win])) if win else None, bc=os.environ.get('P2N_BC', 'edge'))
    with open(fn, 'x') as h: json.dump(r, h, indent=1)
    print(a.model, a.site_l, sd, r['bc'], 'disconnected', len(disc), 'edge share', round(r['edge_share'], 3), 'up share', round(r['up_share'], 3), 'up excess', round(r['up_excess_share'], 3), flush=True); return r

if __name__ == '__main__':
    os.environ.setdefault('OMP_NUM_THREADS', '1')
    if a.screen_scaling:   # framework v2 12.A: first N spare seeds (3-26) passing the topology screen
        fn = os.path.join(OUT, 'scale_seeds.json')
        if not os.path.exists(fn):
            with Pool(a.np, maxtasksperchild=1) as p: T = dict(p.map(topo, range(3, 27), chunksize=1))
            ok = [s for s in range(3, 27) if T[s] <= 2][:a.screen_scaling]; assert len(ok) == a.screen_scaling, (T, ok)
            with open(fn, 'x') as h: json.dump(dict(n_disconnected=T, seeds=ok, N=a.screen_scaling), h, indent=1)
        print(','.join(map(str, json.load(open(fn))['seeds']))); sys.exit()
    fs = os.path.join(OUT, 'summary.json')
    if os.path.exists(fs):   # resumed run: the summary is already written; never overwrite it
        print('summary exists, kept:', json.dumps({k: v for k, v in json.load(open(fs)).items() if k != 'edge_share_all'}, default=float)); sys.exit()
    with Pool(a.np, maxtasksperchild=1) as p: R = p.map(job, SEEDS, chunksize=1)
    ps = [r for r in R if r['passes']]; es = [r['edge_share'] for r in ps]
    S = dict(model=a.model, site_l=a.site_l, cal=R[0]['cal'], n_seeds=len(R), n_pass=len(ps), pass_seeds=[r['seed'] for r in ps],
             edge_share_median_passing=float(np.median(es)) if es else None, up_share_median_passing=float(np.median([r['up_share'] for r in ps])) if ps else None, up_excess_median_passing=float(np.median([r['up_excess_share'] for r in ps])) if ps else None, bc=os.environ.get('P2N_BC', 'edge'), edge_share_all=[r['edge_share'] for r in R], bar=0.10)
    fn = os.path.join(OUT, 'summary.json'); assert not os.path.exists(fn)
    with open(fn, 'x') as h: json.dump(S, h, indent=1)
    print(json.dumps({k: v for k, v in S.items() if k != 'edge_share_all'}, default=float))
