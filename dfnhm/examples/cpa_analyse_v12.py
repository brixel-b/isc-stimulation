"""Pre-registered evaluation of cpa_tests_v12 output (Docs log 8 Dec 01:55). Writes figures_out/cpa_v12_tests.json (never overwritten) and prints a summary."""
import glob, json, os, numpy as np, pandas as pd
from scipy.stats import spearmanr
D = pd.concat([pd.read_csv(f) for f in sorted(glob.glob('out/concept_campaign/cpa_v12/rows_*.csv'))]); seeds = sorted(D.seed.unique())
P = D[D.state == 'pre']; C = D[D.state != 'pre'].copy(); C['dtau2'] = -2 * C.dtau
def rho(d, a, b):
    m = np.isfinite(d[a]) & np.isfinite(d[b]); return spearmanr(d[a][m], d[b][m])[0] if m.sum() > 4 else np.nan
out = dict(n_seeds=len(seeds), dup_parallel_segments_median=float(D.groupby('seed').dup.first().median()))
out['T1_level_within'] = float(np.nanmedian([rho(P[P.seed == s], 'lceff', 'lgc') for s in seeds]))
out['T1_change_within'] = float(np.nanmedian([rho(C[C.seed == s], 'dC', 'dB') for s in seeds]))
out['T1_level_pooled'] = rho(P, 'lceff', 'lgc'); out['T1_CPA_supported'] = bool(out['T1_level_within'] >= 0.7)
for nm, col in (('gc', 'dB'), ('Ceff', 'dC'), ('tau', 'dtau2')):
    out[f'T2_within_{nm}'] = float(np.nanmedian([rho(C[C.seed == s], 'dD', col) for s in seeds])); out[f'T2_pooled_{nm}'] = rho(C, 'dD', col)
rng = np.random.default_rng(20261208); bt = {'tau-gc': [], 'Ceff-gc': [], 'gc': [], 'tau': [], 'Ceff': []}
G = {s: C[C.seed == s] for s in seeds}
for _ in range(2000):
    d = pd.concat([G[s] for s in rng.choice(seeds, len(seeds))]); r = {k: rho(d, 'dD', c) for k, c in (('gc', 'dB'), ('Ceff', 'dC'), ('tau', 'dtau2'))}
    for k in ('gc', 'tau', 'Ceff'): bt[k].append(r[k])
    bt['tau-gc'].append(r['tau'] - r['gc']); bt['Ceff-gc'].append(r['Ceff'] - r['gc'])
out['bootstrap_5_50_95'] = {k: [round(float(x), 3) for x in np.nanpercentile(v, [5, 50, 95])] for k, v in bt.items()}
out['T2_tau_better'] = bool(np.nanpercentile(bt['tau-gc'], 5) > 0)
fo = 'figures_out/cpa_v12_tests.json'; k = 1
while os.path.exists(fo): fo = f'figures_out/cpa_v12_tests_{k}.json'; k += 1
json.dump(out, open(fo, 'w'), indent=1); print(json.dumps(out, indent=1)); print('written', fo)
