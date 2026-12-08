"""Pre-registered evaluation (Docs log 8 Dec 02:10) of storage_capture_v12 output -> figures_out/storcap_v12_tests[_k].json"""
import glob, json, os, numpy as np, pandas as pd
from scipy.stats import spearmanr
D = pd.concat([pd.read_csv(f) for f in sorted(glob.glob('out/concept_campaign/storcap_v12/rows_*.csv'))]); seeds = sorted(D.seed.unique()); C = D[D.state != 'pre']
F = pd.read_csv('../../data/cri_paired_D_v12.csv')
def rho(d, a, b):
    m = np.isfinite(d[a]) & np.isfinite(d[b]); return spearmanr(d[a][m], d[b][m])[0] if m.sum() > 4 else np.nan
out = {'n_seeds': len(seeds), 'n_pair_states': int(np.isfinite(C.dS).sum())}
for v in ('dVacc', 'dVbb', 'dVde'):
    out[f'SC1_within_{v}'] = float(np.nanmedian([rho(C[C.seed == s], 'dS', v) for s in seeds])); out[f'SC1_pooled_{v}'] = rho(C, 'dS', v)
rng = np.random.default_rng(20261208); G = {s: C[C.seed == s] for s in seeds}; bt = {v: [] for v in ('dVacc', 'dVbb', 'dVde')}
for _ in range(2000):
    d = pd.concat([G[s] for s in rng.choice(seeds, len(seeds))])
    for v in bt: bt[v].append(rho(d, 'dS', v))
out['SC1_bootstrap_5_50_95'] = {v: [round(float(x), 3) for x in np.nanpercentile(b, [5, 50, 95])] for v, b in bt.items()}
out['SC1_supported'] = bool(np.nanpercentile(bt['dVacc'], 5) > 0)
m = np.isfinite(C.dD) & np.isfinite(C.dVde); neg = m & (C.dD < -0.1)
out['SC2_share_dVde_up_given_dD_neg'] = float((C.dVde[neg] > 0.05).mean()); out['SC2_share_dVde_up_otherwise'] = float((C.dVde[m & ~neg] > 0.05).mean())
fpos = {f'{r.source}-{r.obs}' for r in F.itertuples() if np.isfinite(r.dlogS_theis) and r.dlogS_theis > 0}
L = C[C.state == 'HS1']; out['SC3_model_dVde_HS1_on_field_dS_pos_pairs'] = {p: round(float(L[L.pair == p].dVde.median()), 3) for p in sorted(fpos) if p in set(L.pair)}
out['SC3_model_dVde_HS1_other_pairs_median'] = round(float(L[~L.pair.isin(fpos)].dVde.median()), 3)
out['item4_union_backbone'] = {h: dict(storage_share=round(float(g.groupby('seed').union_storage_share.first().median()), 3), length_share=round(float(g.groupby('seed').union_length_share.first().median()), 3))
                               for h, g in D.groupby('state')}
fo = 'figures_out/storcap_v12_tests.json'; k = 1
while os.path.exists(fo): fo = f'figures_out/storcap_v12_tests_{k}.json'; k += 1
json.dump(out, open(fo, 'w'), indent=1); print(json.dumps(out, indent=1)); print('written', fo)
