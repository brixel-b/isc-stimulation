"""Post-hoc illustration (4 Dec 2026, 16:20): why many interval pairs change little in v9 although local changes are large.
Steady two-point flow between the two intervals of each usable pair (head 1 / 0), held-out 27-50, targeted zones:
G = two-point conductance; dlogG; dissipation share of changed segments (pre); largest local dlog10 C within 3 m of either interval.
Compared with the transient model dlogD of the same pair (archived v9 runs, site_v9_test). Proxy only: steady G is not t_c."""
import os, sys, glob, re, pickle, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE]
import radial_upscaling_v9 as RU
import scipy.sparse as sp, scipy.sparse.linalg as spl
from scipy.sparse.csgraph import connected_components
import analyse_v7 as V
SS = RU.SS; src = open(os.path.join(HERE, 'dissipation_upscaling_v9.py')).read(); exec(src[src.index('def solve'):src.index('def state')])
K = [k for k, u in zip(V.K, V.U) if u]; rows = []
for sd in range(27, 51):
    f = f'out/concept_campaign/site_v9_test_parts/patch_{sd}.pkl'; P = pickle.load(open(f, 'rb')); L0, L1 = P['links0'], P['snaps']['HS1']['links']
    S = SS.setup(sd); dl, _ = SS.v8_solve(S); net = S['model'].net
    C0 = RU.cond(S, SS.insitu(S, S['bz'])[0]); C1 = RU.cond(S, SS.insitu(S, SS.v8_apply(S, dl, 'real', upto='HS1'))[0])
    dlc = np.log10(C1 / C0); ch = np.abs(dlc) > 0.01; mid = 0.5 * (net.nodes[net.seg_i] + net.nodes[net.seg_j])
    for k in K:
        a, b = net.wells[k[0]], net.wells[k[1]]; out = dict(seed=sd, pair=f'{k[1]}->{k[0]}')
        for st, C in (('0', C0), ('1', C1)):
            dp = solve(net, C, np.r_[a, b], np.r_[1.0, 0.0]); E = C * dp ** 2; out['G' + st] = E.sum(); out['w' + st] = E / max(E.sum(), 1e-300)
        if out['G0'] <= 0 or out['G1'] <= 0: continue
        near = (np.hypot(*(mid - net.nodes[a]).T) < 3) | (np.hypot(*(mid - net.nodes[b]).T) < 3)
        dD = np.log10(L1[k][1] / L0[k][1]) if (L0[k][0] and L1[k][0] and L0[k][1] > 0 and L1[k][1] > 0) else np.nan
        rows.append(dict(seed=sd, pair=out['pair'], dlogD=dD, dlogG=np.log10(out['G1'] / out['G0']), R_lin=float(np.sum(out['w0'] * dlc)),
                         diss_changed_pre=float(out['w0'][ch].sum()), diss_changed_post=float(out['w1'][ch].sum()),
                         max_local_dlogC=float(dlc[near].max()) if near.any() else 0.0, n_changed_near=int((ch & near).sum())))
    print(sd, flush=True)
D = pd.DataFrame(rows); D.to_csv('out/concept_campaign/pair_dissipation_v9.csv', index=False)
m = D.dlogD.notna(); from scipy.stats import spearmanr
print('n', m.sum(), 'spearman dlogG vs dlogD', spearmanr(D.dlogG[m], D.dlogD[m]))
big = m & (D.max_local_dlogC > 1); print('pairs with local dlogC > 1 near an interval:', big.sum(), '; of those dlogD < 0.2:', (big & (D.dlogD < 0.2)).sum())
print(D[big].groupby(D.dlogD[big] < 0.2)[['dlogD', 'dlogG', 'diss_changed_pre', 'max_local_dlogC']].median().round(2))
