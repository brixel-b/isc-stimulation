"""Bootstrap of the pair rho for all models (pre-registered 7 Dec 2026, Docs log rev 348; descriptive). 2000 replicates resampling pairs and
realisations 27-50 independently with replacement (seed 20261207). Writes figures_out/bootstrap_rho_all.json (never overwrites)."""
import os, glob, re, json, pickle, warnings, numpy as np; warnings.filterwarnings('ignore')
import analyse_v7 as V
from scipy.stats import spearmanr
OUT = 'out/concept_campaign'; FO = '/home/claude/audited/figures_out/bootstrap_rho_all.json'; assert not os.path.exists(FO)
RUNS = {'v6': ('_v6', 'events'), 'v7': ('_v7_main', 'events'), 'v8a': ('_v8a', 'patch'), 'v9': ('_v9_test', 'patch'), 'v10': ('_v10', 'patch'), 'v9-U(a)': ('_v9Ua', 'patch'),
        'v9-U(b)': ('_v9Ub', 'patch'), 'v11': ('_v11_test', 'patch'), 'v11-U(a)': ('_v11Ua', 'patch'), 'v11-U(b)': ('_v11Ub', 'patch'), 'v12': ('_v12_test', 'patch')}
fD = V.fD[V.U]
def A(tag, mode):
    X = {int(re.findall(r'_(\d+)\.pkl', f)[0]): f for f in glob.glob(f'{OUT}/site{tag}_parts/{mode}_[0-9]*.pkl')}
    s = [k for k in sorted(X) if 27 <= k <= 50]; R = {k: pickle.load(open(X[k], 'rb')) for k in s}; return V.arr(R, s, 'HS1', 1)[:, V.U]
M = {k: A(*v) for k, v in RUNS.items()}
def rho(med, p):
    ok = np.isfinite(med[p]); return spearmanr(med[p][ok], fD[p][ok])[0] if ok.sum() > 3 else np.nan
rng = np.random.default_rng(20261207); res = {}
q = lambda x: [float(np.nanpercentile(x, v)) for v in (5, 50, 95)]
for nm, a in M.items():
    med = np.nanmedian(a, 0); P = np.where(np.isfinite(med))[0]; P9 = np.where(np.isfinite(med) & np.isfinite(np.nanmedian(M['v9'], 0)))[0]
    r, d = [], []
    for _ in range(2000):
        rr = rng.integers(0, a.shape[0], a.shape[0]); m = np.nanmedian(a[rr], 0); p = rng.choice(P, len(P)); r.append(rho(m, p))
        if nm != 'v9':
            r9 = rng.integers(0, M['v9'].shape[0], M['v9'].shape[0]); m9 = np.nanmedian(M['v9'][r9], 0); p9 = rng.choice(P9, len(P9)); d.append(rho(m, p9) - rho(m9, p9))
    res[nm] = dict(n_pairs=int(len(P)), rho=float(rho(med, P)), rho_5_50_95=q(r))
    if nm != 'v9': res[nm].update(n_common_v9=int(len(P9)), diff_vs_v9_5_50_95=q(d), P_better_than_v9=float(np.nanmean(np.array(d) > 0)))
    print(nm, res[nm], flush=True)
json.dump(res, open(FO, 'w'), indent=1)
