"""Post-hoc (4 Dec 2026, 16:15, after seeing the maps): share of radial dissipation within 2 m, 2-10 m and > 10 m of the source,
all six sources, held-out realisations, R = 20 m, pre and post (targeted). Linear (x) shares by distance to the same source for comparison."""
import os, sys, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE]
import radial_upscaling_v9 as RU
import scipy.sparse as sp, scipy.sparse.linalg as spl
from scipy.sparse.csgraph import connected_components
SS = RU.SS; src = open(os.path.join(HERE, 'dissipation_upscaling_v9.py')).read(); exec(src[src.index('def solve'):src.index('def state')])
BINS = [(0, 2), (2, 10), (10, 1e9)]; rows = []
for sd in range(27, 51):
    S = SS.setup(sd); dl, _ = SS.v8_solve(S); net = S['model'].net
    C0 = RU.cond(S, SS.insitu(S, S['bz'])[0]); C1 = RU.cond(S, SS.insitu(S, SS.v8_apply(S, dl, 'real', upto='HS1'))[0])
    x = net.nodes[:, 0]; o = np.asarray(net.outer_nodes); lo, hi = o[x[o] < 1e-6], o[x[o] > SS.L - 1e-6]; dn = np.r_[lo, hi]; dv = np.r_[np.ones(len(lo)), np.zeros(len(hi))]
    lin = {}
    for st, C in (('pre', C0), ('post', C1)): dp = solve(net, C, dn, dv); E = C * dp ** 2; lin[st] = E / E.sum()
    mid = 0.5 * (net.nodes[net.seg_i] + net.nodes[net.seg_j])
    for k in SS.INJ.values():
        s0 = net.wells[k]; r = np.hypot(*(mid - net.nodes[s0]).T)
        for st, C in (('pre', C0), ('post', C1)):
            Q, keep, E = RU.solve_rad(net, C, s0, 20.0)
            if Q <= 0: continue
            w = np.zeros(len(r)); np.add.at(w, keep, E / E.sum())
            for kind, ww in (('radial', w), ('linear', lin[st])):
                rows.append(dict(seed=sd, src=k, state=st, kind=kind, **{f'r{a}_{b if b < 1e9 else "inf"}': float(ww[(r >= a) & (r < b)].sum()) for a, b in BINS}))
    print(sd, flush=True)
D = pd.DataFrame(rows); D.to_csv('out/concept_campaign/radial_nearsource_v9.csv', index=False)
T = D.groupby(['kind', 'state'])[['r0_2', 'r2_10', 'r10_inf']].median().mul(100).round(0); print(T)
print('radial pre, share r<2 m by source (median):'); print(D[(D.kind == 'radial') & (D.state == 'pre')].groupby('src').r0_2.median().mul(100).round(0))
print('fraction of cases with r<2 m share > 50 %:', (D[(D.kind == 'radial') & (D.state == 'pre')].r0_2 > 0.5).mean().round(2))
