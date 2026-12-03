"""PROTOCOL v8 analysis (criteria fixed 3 Dec 2026 before any run). Field: link table v12, 23 usable links (Theis, v1.3).
P1 v8a > C1 in >= 90 % of paired networks and paired Wilcoxon p < 0.01 (also reported for C2); statistic = mean Theis dlogD over usable links.
P2 ensemble median of v8a within the field 95 % bootstrap CI [0.28, 0.58] (logged before the runs).
P3 Spearman rho(per-link ensemble-median model dlogD, field dlogD) > 0 with permutation p < 0.05.
Reported: dn (GRF n from saved curves, v1.3), per-link RMS v8a vs v7 main, solver QC."""
import os, sys, glob, re, pickle, warnings, numpy as np, pandas as pd
from scipy.stats import spearmanr, wilcoxon
warnings.filterwarnings('ignore'); os.environ['FIT_PROTO'] = 'v13'
import analyse_v7 as V
OUT = 'out/concept_campaign'; U, fD = V.U, V.fD; CI = (0.28, 0.58)
def load(tag, mode): return {int(re.findall(r'_(\d+)\.pkl', f)[0]): pickle.load(open(f, 'rb')) for f in glob.glob(f'{OUT}/site{tag}_parts/{mode}_[0-9]*.pkl')}
def netmean(R, seeds): A = V.arr(R, seeds, 'HS1', 1); return A, np.nanmean(A[:, U], 1)
def perm_rho(med, n=10000, seed=1):
    ok = U & np.isfinite(med); x, y = med[ok], fD[ok]; r = spearmanr(x, y)[0]; rng = np.random.default_rng(seed)
    null = np.array([spearmanr(x, rng.permutation(y))[0] for _ in range(n)]); return r, float(np.mean(null >= r)), int(ok.sum())
ENS = [('_v8a', 'patch'), ('_v8_C1', 'patch_mis'), ('_v8_C2', 'patch_prox'), ('_v8_lam1', 'patch'), ('_v8_lam2', 'patch'), ('_v8_lam4', 'patch'), ('_v8_half', 'patch'), ('_v8_hs1z', 'patch')]
R = {t: load(t, m) for t, m in ENS}; rows = []; NM = {}
for t, m in ENS:
    if len(R[t]) < 2: continue
    s = sorted(R[t]); A, x = netmean(R[t], s); NM[t] = dict(zip(s, x)); med = np.nanmedian(A, 0); r, p, n = perm_rho(med)
    qc = [R[t][k]['qc'].get('v8', {}) for k in s]; res = [abs(v) for q in qc for v in q.get('resid_um', {}).values() if v is not None]
    rows.append(dict(tag=t, n=len(s), median=np.nanmedian(x), q16=np.nanpercentile(x, 16), q84=np.nanpercentile(x, 84), in_CI=CI[0] <= np.nanmedian(x) <= CI[1], rho=r, perm_p=p, nlinks=n,
                     max_resid_um=max(res) if res else np.nan, n_unsolved=sum(len(q.get('unsolved', [])) for q in qc), dlogT=np.nanmean(V.arr(R[t], s, 'HS1', 3)[:, U]), dlogS=np.nanmean(V.arr(R[t], s, 'HS1', 2)[:, U])))
T = pd.DataFrame(rows)
def paired(a, b):
    s = sorted(set(NM.get(a, {})) & set(NM.get(b, {}))); x = np.array([NM[a][k] for k in s]); y = np.array([NM[b][k] for k in s]); ok = np.isfinite(x) & np.isfinite(y)
    return int(np.sum(x[ok] > y[ok])), int(ok.sum()), (float(wilcoxon(x[ok], y[ok])[1]) if ok.sum() > 5 else np.nan)
P1 = {c: paired('_v8a', c) for c in ('_v8_C1', '_v8_C2')}
print(T.round(3).to_string(index=False))
for c, (k, n, p) in P1.items(): print(f'P1 v8a > {c}: {k}/{n} ({k / max(n, 1):.0%}), Wilcoxon p = {p:.2g} -> {"PASS" if c == "_v8_C1" and n and k / n >= 0.9 and p < 0.01 else ("(reported)" if c != "_v8_C1" else "FAIL")}')
if '_v8a' in set(T.tag):
    a = T.set_index('tag').loc['_v8a']; print(f"P2 v8a median {a['median']:.2f} in CI {CI}: {'PASS' if a.in_CI else 'FAIL'}"); print(f"P3 rho {a.rho:+.2f}, permutation p {a.perm_p:.3f}: {'PASS' if a.rho > 0 and a.perm_p < 0.05 else 'FAIL'}")
    E7 = load('_v7_main', 'events'); s7 = sorted(E7); A7 = V.arr(E7, s7, 'HS1', 1); s8 = sorted(R['_v8a']); A8 = V.arr(R['_v8a'], s8, 'HS1', 1)
    rms = lambda A: float(np.sqrt(np.nanmean((np.nanmedian(A, 0)[U] - fD[U]) ** 2)))
    print(f'per-link RMS (ensemble median vs field): v7 main {rms(A7):.2f}, v8a {rms(A8):.2f}')
T.to_csv(f'{OUT}/v8_results_table.csv', index=False)
