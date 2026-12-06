"""Common-pair comparison and coverage (pre-registered in the Docs log, 6 Dec 2026, rev 323). Descriptive; models unchanged.
Seven models, realisations 27-50, after HS1. C = usable pairs with finite ensemble-median model dlog D in all seven models.
Model and field D are both the Theis (n = 2) D of protocol v1.3 (links tuple: resp, D_theis, S, T; D_theis is NaN when the fit grade is C).
Writes figures_out/compare_common_pairs.csv and figures_out/coverage_missing_pairs.csv (never overwrites)."""
import os, glob, re, pickle, warnings, numpy as np, pandas as pd; warnings.filterwarnings('ignore')
from scipy.stats import spearmanr
import analyse_v7 as V
OUT = 'out/concept_campaign'; FO = '/home/claude/audited/figures_out'
RUNS = {'v6': ('_v6', 'events'), 'v7': ('_v7_main', 'events'), 'v8a': ('_v8a', 'patch'), 'v9': ('_v9_test', 'patch'), 'v10': ('_v10', 'patch'),
        'v9-U(a)': ('_v9Ua', 'patch'), 'v9-U(b)': ('_v9Ub', 'patch')}
U = V.U; K = V.K; KU = [k for k, u in zip(K, U) if u]; fD = V.fD[U]; fS = np.log10(V.F.S1 / V.F.S0).values[U]
def load(tag, mode):
    X = {int(re.findall(r'_(\d+)\.pkl', f)[0]): f for f in glob.glob(f'{OUT}/site{tag}_parts/{mode}_[0-9]*.pkl')}
    return {s: pickle.load(open(X[s], 'rb')) for s in sorted(X) if 27 <= s <= 50}
D, S, MED, DIAG = {}, {}, {}, []
for nm, (tag, mode) in RUNS.items():
    X = load(tag, mode); s = list(X)
    D[nm] = V.arr(X, s, 'HS1', 1)[:, U]; S[nm] = V.arr(X, s, 'HS1', 2)[:, U]; MED[nm] = np.nanmedian(D[nm], 0)
    for j, k in enumerate(KU):                                   # why a realisation-pair has no D
        c = dict(model=nm, source=k[0], obs=k[1], field=round(float(fD[j]), 2), n=len(s))
        for st, get in (('pre', lambda q: X[q]['links0'][k]), ('post', lambda q: X[q]['snaps']['HS1']['links'][k])):
            L = [get(q) for q in s]
            c[f'{st}_not_detected'] = sum(not l[0] for l in L); c[f'{st}_detected_noD'] = sum(bool(l[0]) and not (l[1] > 0) for l in L)
        c['with_D'] = int(np.isfinite(D[nm][:, j]).sum()); DIAG.append(c)
C = np.all([np.isfinite(MED[m]) for m in RUNS], 0); CS = C & np.isfinite(fS)
print('common pairs C:', int(C.sum()), 'of', len(KU), '| missing from C:', [KU[j] for j in np.where(~C)[0]])
rows = {}
for nm in RUNS:
    ok = np.isfinite(MED[nm]) & np.isfinite(fD)
    mD = np.nanmedian(np.nanmean(D[nm][:, C], 1)); mS = np.nanmedian(np.nanmean(S[nm][:, CS], 1))
    rows[nm] = {'pairs with D (of 23)': int(ok.sum()), 'realisation-pairs with D': round(float(np.isfinite(D[nm]).mean()), 2),
                'rho own pairs': spearmanr(MED[nm][ok], fD[ok])[0], 'rho on C': spearmanr(MED[nm][C], fD[C])[0], '1-rho on C': 1 - spearmanr(MED[nm][C], fD[C])[0],
                'mean dlogD on C': mD, '|dD| on C': abs(mD - fD[C].mean()), 'mean dlogS on C': mS, '|dS| on C': abs(mS - np.nanmean(fS[CS]))}
R = pd.DataFrame(rows).T; pd.set_option('display.width', 250); print(R.round(3).to_string())
print('field on C: mean dlogD', round(fD[C].mean(), 3), '| mean dlogS', round(np.nanmean(fS[CS]), 3), f'({int(CS.sum())} pairs)')
Dg = pd.DataFrame(DIAG); miss = Dg[Dg.with_D < Dg.n / 2]
print(miss[['model', 'source', 'obs', 'field', 'with_D', 'pre_not_detected', 'pre_detected_noD', 'post_not_detected', 'post_detected_noD']].to_string(index=False))
for f, d in (('compare_common_pairs.csv', R), ('coverage_missing_pairs.csv', Dg)):
    p = f'{FO}/{f}'; assert not os.path.exists(p), p; d.to_csv(p)
