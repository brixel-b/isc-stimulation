"""FS5: what controls the change of the field-type cross-hole observable (Theis diffusivity, i.e. response timing)? Diffusive
path vs single-hole end changes vs steady overlap (user-approved 9 Dec 2026 03:41; pre-registered before any run). No new simulation.
Builds on cpa_tests_v12 (8 Dec; dD vs dtau rho 0.55 pooled over stages) - here final state only, with the FS4 predictors added.
Data (all frozen): out/concept_campaign/cpa_v12/rows_*.csv, state HS1 (= after all six HS = FS4 POST):
  dD = simulated Theis dlogD (same fit as the field), dtau = dlog10 of the minimum diffusive time of flight sum L/sqrt(T/S) (Dijkstra);
  figures_out/fs4_summary_rows.csv: dlogGs, dlogGo (single-hole), lin_overlap and dlog_g (steady overlap; g = Q/dp_obs).
  Join on (seed, source, obs); the 23 usable field pairs x 24 seeds.
Rules (pooled; network-block bootstrap 2000, seed 42):
  F5a: rho(dD, -dtau) >= 0.7 PATH HOLDS; 0.4-0.7 PARTIAL; < 0.4 FAILS.
  F5b: drho = rho(dD, -dtau) - max(rho(dD, dG_min), rho(dD, dG_mean)) >= 0.1 with CI > 0 -> TIMING FOLLOWS THE PATH, NOT THE ENDS;
       <= -0.1 with CI < 0 -> ENDS BETTER; else NOT DISTINGUISHED.   (dG_min/mean of dlogGs, dlogGo)
  F5c: rho(dD, dG_min) < 0.4 -> MODEL REPRODUCES THE WEAK SINGLE-TO-CROSS LINK FOR THE FIELD OBSERVABLE; else MODEL PREDICTS A LINK.
  Descriptive: rho(dD, -lin_overlap), rho(dD, -dlog_g) (sign: lower g = larger cross-hole response); per-pair median model dD vs field
  dlogD (n = 23; v12 openings were response-weighted by field data, so this is NOT an independent validation).
  python fs5_timing.py -> figures_out/fs5_summary[_k].json + _rows.csv"""
import os, glob, json, numpy as np, pandas as pd
from scipy.stats import spearmanr
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE)
C = pd.concat(pd.read_csv(f) for f in sorted(glob.glob('out/concept_campaign/cpa_v12/rows_*.csv')))
C = C[C.state == 'HS1'].copy(); C[['source', 'obs']] = C.pair.str.split('-', n=1, expand=True)
F4 = pd.read_csv('figures_out/fs4_summary_rows.csv')
D = C.merge(F4, on=['seed', 'source', 'obs'], how='inner')
D['dG_min'] = np.minimum(D.dlogGs, D.dlogGo); D['dG_mean'] = 0.5 * (D.dlogGs + D.dlogGo); D['ntau'] = -D.dtau
D['nover'] = -D.lin_overlap; D['ng'] = -D.dlog_g
D = D[np.isfinite(D[['dD', 'ntau', 'dG_min']]).all(1)]
rho = lambda q, c: spearmanr(q[c], q.dD)[0]
def stats(q):
    r = {c: rho(q, c) for c in ('ntau', 'dG_min', 'dG_mean', 'dlogGs', 'dlogGo', 'nover', 'ng')}
    r['drho'] = r['ntau'] - max(r['dG_min'], r['dG_mean']); return r
r0 = stats(D); rng = np.random.default_rng(42); seeds = D.seed.unique()
bs = pd.DataFrame([stats(pd.concat([D[D.seed == s] for s in rng.choice(seeds, len(seeds))])) for _ in range(2000)])
ci = {c: np.percentile(bs[c], [2.5, 97.5]).tolist() for c in bs}
Fd = pd.read_csv('../../data/cri_paired_D_v12.csv'); Fd = Fd[Fd.usable.astype(bool)][['source', 'obs', 'dlogD_theis']]
P = D.groupby(['source', 'obs']).dD.median().reset_index().merge(Fd, on=['source', 'obs'])
out = dict(n=len(D), n_seeds=int(D.seed.nunique()), n_pairs=int(D.groupby(['source', 'obs']).ngroups), rho=r0, ci=ci,
           F5a='PATH HOLDS' if r0['ntau'] >= 0.7 else ('PARTIAL' if r0['ntau'] >= 0.4 else 'FAILS'),
           F5b=('TIMING FOLLOWS THE PATH, NOT THE ENDS' if (r0['drho'] >= 0.1 and ci['drho'][0] > 0) else
                'ENDS BETTER' if (r0['drho'] <= -0.1 and ci['drho'][1] < 0) else 'NOT DISTINGUISHED'),
           F5c='MODEL REPRODUCES THE WEAK SINGLE-TO-CROSS LINK FOR THE FIELD OBSERVABLE' if r0['dG_min'] < 0.4 else 'MODEL PREDICTS A LINK',
           descriptive=dict(pair_model_vs_field=dict(n=len(P), rho=float(spearmanr(P.dD, P.dlogD_theis)[0]),
                                                     note='not independent: v12 openings response-weighted by field data')))
st_ = 'figures_out/fs5_summary'; k = 1
while os.path.exists(st_ + '.json'): st_ = f'figures_out/fs5_summary_{k}'; k += 1
json.dump(out, open(st_ + '.json', 'w'), indent=1, default=float); D.to_csv(st_ + '_rows.csv', index=False)
print(json.dumps(out, indent=1, default=float)); print('written', st_)
