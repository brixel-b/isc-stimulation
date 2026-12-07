"""Bootstrap of the v12 pair-pattern comparison (pre-registered 7 Dec 2026, Docs log rev 344; descriptive, decision rule unchanged).
Pairs with finite medians in v12 and the random-target control; 2000 replicates resampling pairs and realisations (27-50) independently with replacement."""
import os, sys, json, glob, re, pickle, warnings, numpy as np; warnings.filterwarnings('ignore')
import analyse_v7 as V
from scipy.stats import spearmanr
OUT = 'out/concept_campaign'; FO = '/home/claude/audited/figures_out/v12_bootstrap.json'; assert not os.path.exists(FO)
def A(tag):
    X = {int(re.findall(r'_(\d+)\.pkl', f)[0]): pickle.load(open(f, 'rb')) for f in glob.glob(f'{OUT}/site{tag}_parts/patch_[0-9]*.pkl')}
    s = [k for k in sorted(X) if 27 <= k <= 50]; return V.arr(X, s, 'HS1', 1)[:, V.U]
fD = V.fD[V.U]; M = {k: A(t) for k, t in (('v12', '_v12_test'), ('ctrl', '_v12_ctrl'), ('nopath', '_v12_nopath'))}
med = {k: np.nanmedian(a, 0) for k, a in M.items()}; P = np.where(np.isfinite(med['v12']) & np.isfinite(med['ctrl']) & np.isfinite(med['nopath']))[0]
rng = np.random.default_rng(20261207); R = {k: [] for k in ('v12', 'd_ctrl', 'd_nopath')}
def rho(m, p): ok = np.isfinite(m[p]); return spearmanr(m[p][ok], fD[p][ok])[0] if ok.sum() > 3 else np.nan
for _ in range(2000):
    p = rng.choice(P, len(P)); r = rng.integers(0, 24, 24); mm = {k: np.nanmedian(a[r], 0) for k, a in M.items()}
    a, b, c = rho(mm['v12'], p), rho(mm['ctrl'], p), rho(mm['nopath'], p); R['v12'].append(a); R['d_ctrl'].append(a - b); R['d_nopath'].append(a - c)
q = lambda x: [float(np.nanpercentile(x, v)) for v in (5, 50, 95)]
res = dict(n_pairs=int(len(P)), point=dict(v12=rho(med['v12'], P), ctrl=rho(med['ctrl'], P), nopath=rho(med['nopath'], P)),
           rho_v12_5_50_95=q(R['v12']), diff_ctrl_5_50_95=q(R['d_ctrl']), diff_nopath_5_50_95=q(R['d_nopath']),
           P_diff_ctrl_ge_0p10=float(np.nanmean(np.array(R['d_ctrl']) >= 0.10)), P_diff_ctrl_gt_0=float(np.nanmean(np.array(R['d_ctrl']) > 0)),
           P_diff_nopath_gt_0=float(np.nanmean(np.array(R['d_nopath']) > 0)))
json.dump(res, open(FO, 'w'), indent=1); print(json.dumps(res, indent=1))
