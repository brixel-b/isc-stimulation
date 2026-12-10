"""B4: pair-scale diffusivity change split into transmissivity and storage. Implements the Docs-log entry
'2026-12-11 - PRE-REGISTRATION (not yet run): bridges B1-B4, B6 to the fault-zone review', section B4 (approved by Bernard 11 Dec 00:30).
Choices the entry leaves open, fixed here before running (tag b4-prereg-2026-12-11):
  - pairs: cri_paired_D_v12.csv, usable == True (23 pairs); Theis dlogD/dlogT/dlogS (protocol v1.3, derivative-checked)
  - identity check: dlogD = dlogT - dlogS must hold to 1e-6 per pair (assert)
  - share = mean(-dlogS) / mean(dlogD)
  - bootstrap: 10000 resamples of pairs, seed 1, percentile 95 % CI (main); sensitivity: cluster bootstrap over source intervals
    (pairs share sources and are not independent), reported, not part of the reading
  - 'source is an injection interval' = source is one of the six HS-stimulated intervals (inj1p1-p5, inj2p1); here inj1p1, inj1p4.
    Rest = inj2p4, prp1p2, prp1p3 (not stimulated)
  - reading: storage-dominated if share > 0.5 with CI lower > 0.5; transmissivity-dominated if share < 0.5 with CI upper < 0.5; else mixed.
    Applied to all pairs (main) and reported per subgroup.
  python b4_split.py -> figures_out/b4_summary[_k].json"""
import os, json, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE)
d = pd.read_csv('../../data/cri_paired_D_v12.csv'); d = d[d.usable.astype(bool)].reset_index(drop=True)
assert len(d) == 23
assert np.allclose(d.dlogD_theis, d.dlogT_theis - d.dlogS_theis, atol=1e-6), 'D = T/S identity fails'
STIM = {'inj1p1', 'inj1p2', 'inj1p3', 'inj1p4', 'inj1p5', 'inj2p1'}
NB = 10000

def stats(x):
    D, T, S = x.dlogD_theis.values, x.dlogT_theis.values, x.dlogS_theis.values
    return dict(mean_dlogD=D.mean(), mean_dlogT=T.mean(), mean_dlogS=S.mean(), sd_dlogD=D.std(ddof=1), sd_dlogT=T.std(ddof=1),
                sd_dlogS=S.std(ddof=1), var_dlogT=T.var(ddof=1), var_dlogS=S.var(ddof=1), minus2cov_TS=-2 * np.cov(T, S, ddof=1)[0, 1],
                var_dlogD=D.var(ddof=1), corr_TS=np.corrcoef(T, S)[0, 1], share_S=(-S.mean()) / D.mean() if D.mean() != 0 else np.nan,
                frac_pairs_S_down=float(np.mean(S < 0)), frac_pairs_T_up=float(np.mean(T > 0)))

def boot(x, cluster=False, seed=1):
    rng = np.random.default_rng(seed); out = []
    if cluster: groups = [g for _, g in x.groupby('source')]
    for _ in range(NB):
        if cluster: xb = pd.concat([groups[i] for i in rng.integers(0, len(groups), len(groups))])
        else: xb = x.iloc[rng.integers(0, len(x), len(x))]
        out.append(stats(xb))
    B = pd.DataFrame(out)
    return {k: [float(np.nanpercentile(B[k], 2.5)), float(np.nanpercentile(B[k], 97.5))] for k in
            ('mean_dlogD', 'mean_dlogT', 'mean_dlogS', 'share_S', 'corr_TS')}

def reading(s, ci):
    if s['share_S'] > 0.5 and ci['share_S'][0] > 0.5: return 'STORAGE-DOMINATED'
    if s['share_S'] < 0.5 and ci['share_S'][1] < 0.5: return 'TRANSMISSIVITY-DOMINATED'
    return 'MIXED'

res = {}
for name, x in (('all', d), ('stimulated_source', d[d.source.isin(STIM)]), ('other_source', d[~d.source.isin(STIM)])):
    s = {k: float(v) for k, v in stats(x).items()}; ci = boot(x)
    res[name] = dict(n=int(len(x)), sources=sorted(x.source.unique()), **s, ci=ci, reading=reading(s, ci))
    if x.source.nunique() >= 3: res[name]['ci_cluster_by_source'] = boot(x, cluster=True)
res['pairs'] = d[['source', 'obs', 'r', 'dlogD_theis', 'dlogT_theis', 'dlogS_theis']].round(4).to_dict('records')
st = 'figures_out/b4_summary'; k = 1
while os.path.exists(st + '.json'): st = f'figures_out/b4_summary_{k}'; k += 1
json.dump(res, open(st + '.json', 'w'), indent=1); print('written', st)
print(json.dumps({k: v for k, v in res.items() if k != 'pairs'}, indent=1))
