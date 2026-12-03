"""PROTOCOL v9 held-out analysis (criteria registered 3 Dec 2026 before the run). Seeds 27-50, field link table v12 (23 usable links, Theis v1.3).
T1 ensemble median of network-mean dlogT (usable links) within field 95 % CI [0.155, 0.309].
T2 ensemble median of network-mean dlogS within [-0.315, -0.061].
T3 flow dimension: fraction of usable links with per-link ensemble-median dn > 0 within [0.43, 0.84], and median dn over links > 0
   (dn = n_post - n_pre from v1.3 GRF fits on the same network, quality A/B only).
T4 v9 > C1 (network-mean dlogD) in >= 90 % of paired networks and paired Wilcoxon p < 0.01.
Reported: held-out dlogD, per-link Spearman rho (permutation p), per-link RMS, m14_iv diagnostic, solver QC."""
import os, glob, re, pickle, warnings, numpy as np, pandas as pd
from scipy.stats import spearmanr, wilcoxon
warnings.filterwarnings('ignore'); os.environ['FIT_PROTO'] = 'v13'
import proto_domain as PD
from dfnhm import derivfit as DF
import analyse_v7 as V
OUT = 'out/concept_campaign'; U, fD = V.U, V.fD
CI_T, CI_S, CI_N = (0.155, 0.309), (-0.315, -0.061), (0.43, 0.84)
F = V.F.set_index(['source', 'obs'])
def load(tag, mode): return {int(re.findall(r'_(\d+)\.pkl', f)[0]): pickle.load(open(f, 'rb')) for f in glob.glob(f'{OUT}/site{tag}_parts/{mode}_[0-9]*.pkl')}
def netmean(R, s, i): return np.nanmean(V.arr(R, s, 'HS1', i)[:, U], 1)
def grf_n(R, s, camp, src, obs, r):
    c = R[s]['curves'].get({'pre': 'pre', 'post': 'HS1'}[camp], {}).get(src)
    if c is None or obs not in c[1]: return np.nan
    t, dp = np.asarray(c[0]), np.asarray(c[1][obs]) / 1e3; w = PD.WINDOWS.get((src, obs)); k = t <= w * (1 + 1e-9) if w else np.ones(len(t), bool)
    g = DF.diagnose(t[k], dp[k], float(t[k][-1]), sigma=PD.SIGMA.get((src, obs, camp), 0.03))
    if not g['ok']: return np.nan
    f = DF.fit_curve(g['tb'], g['pb'], g['ts'], g['te'], r, True)
    return f['n'] if f and DF.quality(f) in ('A', 'B') else np.nan
def main(tag='_v9_test', ctag='_v9_testC1', out='v9'):
    R, C = load(tag, 'patch'), load(ctag, 'patch_mis'); s = sorted(R); sc = sorted(C)
    D, T, S = netmean(R, s, 1), netmean(R, s, 3), netmean(R, s, 2); A = V.arr(R, s, 'HS1', 1); med = np.nanmedian(A, 0)
    ok = U & np.isfinite(med); r = spearmanr(med[ok], fD[ok])[0]; rng = np.random.default_rng(1)
    pr = float(np.mean([spearmanr(med[ok], rng.permutation(fD[ok]))[0] >= r for _ in range(10000)]))
    rms = float(np.sqrt(np.nanmean((med[ok] - fD[ok]) ** 2)))
    dn = []
    for (src, obs), l in F[U.astype(bool)].iterrows():
        v = [grf_n(R, k, 'post', src, obs, l.r) - grf_n(R, k, 'pre', src, obs, l.r) for k in s]; v = np.array(v)
        dn.append(dict(source=src, obs=obs, dn_med=np.nanmedian(v) if np.isfinite(v).sum() >= 5 else np.nan, nnet=int(np.isfinite(v).sum())))
    dn = pd.DataFrame(dn); dv = dn.dn_med.dropna(); frac = float(np.mean(dv > 0)) if len(dv) else np.nan
    DC = dict(zip(sc, netmean(C, sc, 1))); DR = dict(zip(s, D)); pp = sorted(set(DC) & set(DR))
    x = np.array([DR[k] for k in pp]); y = np.array([DC[k] for k in pp]); g = np.isfinite(x) & np.isfinite(y)
    k4, n4, p4 = int(np.sum(x[g] > y[g])), int(g.sum()), float(wilcoxon(x[g], y[g])[1])
    iv = [R[k]['qc'].get('m14_iv', {}) for k in s]
    res = [abs(v) for k in s for v in R[k]['qc'].get('v8', {}).get('resid_um', {}).values() if v is not None]
    L = [f'held-out networks: {len(s)} ({s[0]}-{s[-1]}); C1 networks: {len(sc)}',
         f'dlogD (reported): median {np.nanmedian(D):.2f} [16-84 %: {np.nanpercentile(D, 16):.2f}, {np.nanpercentile(D, 84):.2f}]  field 0.427',
         f'T1 dlogT median {np.nanmedian(T):.2f} [{np.nanpercentile(T, 16):.2f}, {np.nanpercentile(T, 84):.2f}] in {CI_T}: {"PASS" if CI_T[0] <= np.nanmedian(T) <= CI_T[1] else "FAIL"}',
         f'T2 dlogS median {np.nanmedian(S):.2f} [{np.nanpercentile(S, 16):.2f}, {np.nanpercentile(S, 84):.2f}] in {CI_S}: {"PASS" if CI_S[0] <= np.nanmedian(S) <= CI_S[1] else "FAIL"}',
         f'T3 links with dn > 0: {int((dv > 0).sum())}/{len(dv)} = {frac:.2f} in {CI_N}; median dn {np.nanmedian(dv):+.2f}: {"PASS" if CI_N[0] <= frac <= CI_N[1] and np.nanmedian(dv) > 0 else "FAIL"}  (field 15/23 = 0.65, median +0.17)',
         f'T4 v9 > C1 in {k4}/{n4} ({k4 / max(n4, 1):.0%}), Wilcoxon p = {p4:.2g}; C1 dlogD median {np.nanmedian(y):.2f}: {"PASS" if n4 and k4 / n4 >= 0.9 and p4 < 0.01 else "FAIL"}',
         f'per-link rho {r:+.2f} (permutation p {pr:.3f}, {int(ok.sum())} links); per-link RMS {rms:.2f}',
         f'solver QC: max |aperture residual| {max(res) if res else float("nan"):.2f} um']
    print('\n'.join(L)); open(f'{OUT}/{out}_heldout.txt', 'w').write('\n'.join(L) + '\n'); dn.to_csv(f'{OUT}/{out}_heldout_dn.csv', index=False)
    pickle.dump(dict(D=D, T=T, S=S, DC=y, med=med, iv=iv, dn=dn), open(f'{OUT}/{out}_heldout.pkl', 'wb'))
if __name__ == '__main__':
    import sys
    main(*sys.argv[1:4]) if len(sys.argv) >= 4 else main()
