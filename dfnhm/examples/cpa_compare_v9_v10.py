"""Compare CPA measures v9 vs v10 (definitions rev 291-303)."""
import pandas as pd, numpy as np, ast, warnings; warnings.filterwarnings('ignore')
from scipy.stats import spearmanr
OC = 'out/concept_campaign'; O = ['pre', 'HS2', 'HS4', 'HS5', 'HS3', 'HS8', 'HS1']
INJ = {'HS2': 'inj1p1', 'HS4': 'inj1p4', 'HS5': 'inj1p3', 'HS3': 'inj1p2', 'HS8': 'inj1p5', 'HS1': 'inj2p1'}
for m in ('v9', 'v10'):
    print('=====', m)
    D = pd.read_csv(f'{OC}/{m}_percolation.csv')
    for c, n in (('pair_med', 'dpair'), ('logTstar', 'dT'), ('p_len', 'dp')): D[n] = D[c] - D.groupby('seed')[c].transform('first')
    D['dp'] *= 100; g = D.groupby('state')
    print('pair bottleneck median', g.dpair.median().loc[O].round(2).tolist()); print('k_c dlogT*', g.dT.median().loc[O].round(2).tolist(), ' p-pc pp after HS1', round(g.dp.median()['HS1'], 3))
    L = pd.read_csv(f'{OC}/{m}_bottleneck_location.csv')
    L['cls'] = np.where(L.logT.isna(), 'no path', np.where(L.d_pair <= 1.5, 'at pair', np.where(L.d_other <= 1.5, 'at other', 'along path')))
    for st in ('pre', 'HS1'): print(' loc', st, L[L.state == st].cls.value_counts(normalize=True).round(2).to_dict())
    L['k'] = L.state.map(O.index); L = L.sort_values(['seed', 'pair', 'k']); L['pl'] = L.groupby(['seed', 'pair']).logT.shift(); L['pn'] = L.groupby(['seed', 'pair'])['near'].shift()
    E = L[(L.state != 'pre') & (L.logT - L.pl > 0.1)].copy(); E['at'] = [isinstance(a, str) and INJ[s] in ast.literal_eval(a) for a, s in zip(E.pn, E.state)]
    F = L[(L.state != 'pre') & (L.logT - L.pl < -0.1)]
    print(' rises >0.1', len(E), 'at stimulated interval', round(E['at'].mean(), 2), '| falls < -0.1', len(F))
    C = pd.read_csv(f'{OC}/{m}_cpa_decomp.csv'); C['k'] = C.state.map(O.index); C = C.sort_values(['seed', 'pair', 'k'])
    for c in ('logB', 'logBL', 'logG'): C['d' + c] = C[c] - C.groupby(['seed', 'pair'])[c].transform('first')
    for c in ('dD', 'dlogB', 'dlogBL', 'dlogG'): C['s' + c] = C.groupby(['seed', 'pair'])[c].diff()
    Ee = C[C.state != 'pre']
    for lab, pre, y in (('cum', 'd', 'dD'), ('step', 'sd', 'sdD')):
        s = []
        for c in ('logB', 'logBL', 'logG'):
            x = pre + c; G = Ee[Ee[x].notna() & Ee[y].notna()]; w = [spearmanr(gg[x], gg[y])[0] for _, gg in G.groupby('seed') if gg[x].nunique() > 1]
            s.append(f'{c} {spearmanr(G[x], G[y])[0]:+.2f}/{np.nanmedian(w):+.2f}')
        print(' ', lab, ' | '.join(s))
    Fq = C[C.state.isin(['pre', 'HS1'])].groupby(['seed', 'state']).f90.median().unstack(); print(' f90 pre', round(Fq.pre.median(), 4), 'HS1', round(Fq.HS1.median(), 4), 'falling share', round((Fq.HS1 < Fq.pre).mean(), 2))
