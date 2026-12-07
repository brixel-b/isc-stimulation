"""v11 and v12 added (7 Dec 2026). Held-out yardsticks (as fig_v9_vs_v10) for v6, v7, v8a, v9, v10 on realisations 27-50. Descriptive; v6-v8 did not formally hold these out."""
import glob, re, pickle, numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
from scipy.stats import spearmanr
import analyse_v7 as V
OUT = 'out/concept_campaign'; U = V.U; K = V.K; fD = V.F.dlogD_theis.values; fS = V.F.dlogS_theis.values
RUNS = {'v6': ('_v6', 'events'), 'v7': ('_v7_main', 'events'), 'v8': ('_v8a', 'patch'), 'v9': ('_v9_test', 'patch'), 'v10': ('_v10', 'patch'), 'v9Ua': ('_v9Ua', 'patch'), 'v9Ub': ('_v9Ub', 'patch'), 'v11': ('_v11_test', 'patch'), 'v11Ua': ('_v11Ua', 'patch'), 'v11Ub': ('_v11Ub', 'patch'), 'v12': ('_v12_test', 'patch')}
i58 = [j for j, k in enumerate(K) if U[j] and 'inj1p5' in k]; j45 = K.index(('inj1p4', 'inj1p5')); jc = [K.index(('prp1p2', 'inj1p3')), K.index(('inj2p4', 'prp1p2'))]
rows = {}
for nm, (tag, mode) in RUNS.items():
    X = {int(re.findall(r"_(\d+)\.pkl", f)[0]): pickle.load(open(f, 'rb')) for f in glob.glob(f'{OUT}/site{tag}_parts/{mode}_[0-9]*.pkl')}
    X = {s: X[s] for s in sorted(X) if 27 <= s <= 50}; s = list(X)
    A = V.arr(X, s, 'HS1', 1); AS = V.arr(X, s, 'HS1', 2); med = np.nanmedian(A, 0); ok = U & np.isfinite(med) & np.isfinite(fD)
    path = [round(float(np.nanmedian(np.nanmean(V.arr(X, s, h, 1)[:, U], 1))), 2) for h in V.ORDER]
    ivt = []
    A0 = pd.read_csv('/home/claude/isc_in/src/data/aperture_all_intervals.csv', index_col=0); MON = ['inj2p2', 'inj2p3', 'inj2p5', 'prp1p1', 'prp1p2', 'prp1p3', 'prp2p1', 'prp2p2', 'prp3p1', 'prp3p2']
    for iv in MON:
        d = [np.log10(X[q]['snaps']['HS1']['ivT'][iv] / X[q]['ivT0'][iv]) for q in s if X[q].get('ivT0') and iv in X[q]['ivT0'] and X[q]['snaps']['HS1'].get('ivT') and iv in X[q]['snaps']['HS1']['ivT']]
        ivt.append(np.median(d) if d else np.nan)
    ivt = np.array(ivt); okm = np.isfinite(ivt)
    rows[nm] = {'n': len(s), 'fitted pairs': int(ok.sum()), 'coverage': float(np.isfinite(A[:, U]).mean()), 'pair rho': spearmanr(med[ok], fD[ok])[0],
                'mean dlogD': np.nanmedian(np.nanmean(A[:, U], 1)), 'mean dlogS': np.nanmedian(np.nanmean(AS[:, U], 1)),
                'inj1p5 share': np.nanmedian([np.nansum(A[a, i58]) / np.nansum(A[a, U]) for a in range(len(s))]), 'inj1p4-inj1p5': np.nanmedian(A[:, j45]),
                'closed-end err': np.nanmean([abs(np.nanmedian(A[:, j]) - fD[j]) for j in jc]),
                'monitoring rho': spearmanr(ivt[okm], A0.loc[MON, 'dlogk'].values[okm])[0] if okm.sum() > 3 else np.nan, 'path': path}
R = pd.DataFrame(rows).T; pd.set_option('display.width', 250); print(R.drop(columns='path').round(3).to_string()); print(R[['path']].to_string())
print('field: mean dlogD', round(np.nanmean(fD[U]), 3), 'mean dlogS', round(np.nanmean(fS[U]), 3), 'inj1p5 share', round(np.nansum(fD[i58]) / np.nansum(fD[U]), 3), 'inj1p4-inj1p5', round(fD[j45], 2))
R.drop(columns='path').to_csv('/home/claude/audited/figures_out/compare_versions_v12.csv')
