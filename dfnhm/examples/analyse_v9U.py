"""v9-U analysis (log rev 318). 'cal': lambda grid; 'test': held-out comparison with v9 incl. interval-gain predictions."""
import sys, glob, re, pickle, numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
from scipy.stats import spearmanr
import analyse_v7 as V
OUT = 'out/concept_campaign'
def load(tag, lo=0, hi=99):
    X = {int(re.findall(r"_(\d+)\.pkl", f)[0]): pickle.load(open(f, 'rb')) for f in glob.glob(f'{OUT}/site{tag}_parts/patch_[0-9]*.pkl')}
    return {s: X[s] for s in sorted(X) if lo <= s <= hi}
mean = lambda X: pd.Series({s: np.nanmean(V.arr(X, [s], 'HS1', 1)[0, V.U]) for s in X})
if sys.argv[1] == 'cal':
    for L in (3, 5, 7, 9):
        X = load(f'_v9Ucal{L}')
        if X: m = mean(X); d = [X[s]['qc']['v8']['delta_um']['HS2'] for s in X]; print(f'lambda {L}: n {len(m)}  median dlogD {m.median():.3f} (IQR {m.quantile(.25):.3f}-{m.quantile(.75):.3f})  median delta_U {np.median(d):.1f} um')
else:
    U = V.U; fD = V.F.dlogD_theis.values
    for nm, tg in (('v9', '_v9_test'), ('v9Ua', '_v9Ua'), ('v9Ub', '_v9Ub')):
        X = load(tg, 27, 50)
        if not X: continue
        s = list(X); A = V.arr(X, s, 'HS1', 1); AS = V.arr(X, s, 'HS1', 2); med = np.nanmedian(A, 0); ok = U & np.isfinite(med) & np.isfinite(fD)
        per = []
        for a in range(len(s)):
            q = ok & np.isfinite(A[a]); per.append(spearmanr(A[a, q], fD[q])[0] if q.sum() >= 3 else np.nan)
        Sm = np.nanmean(AS[:, U], 1); e = [X[q]['qc']['v8'].get('logT_err') for q in s]
        ie = pd.DataFrame([x for x in e if x]).abs().median().round(2).to_dict() if any(e) else {}
        print(f"{nm}: n {len(s)} pair rho {spearmanr(med[ok], fD[ok])[0]:+.2f} (per-real p16 {np.nanpercentile(per, 16):+.2f}, median {np.nanmedian(per):+.2f}) | mean dlogD {np.nanmedian(np.nanmean(A[:, U], 1)):.3f} | S_app {np.nanmedian(Sm):+.3f} (|err| p84 {np.nanpercentile(np.abs(Sm + 0.1905), 84):.3f}) | median |interval logT err| {ie}")
