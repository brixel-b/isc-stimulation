"""B2: fault-rock type at intervals that lost permeability. Implements the Docs-log entry '2026-12-11 - PRE-REGISTRATION
(not yet run): bridges B1-B4, B6', section B2 (approved by Bernard 11 Dec 00:30). Choices the entry leaves open, fixed here
before running (tag b2-prereg-2026-12-11):
  - intervals: the 16 FS9 intervals; packer top/bottom along-hole depths from ISC_interval_coordinates.csv (Brixel 2020b Table 1);
    a feature belongs to an interval if top <= depth <= bottom (along-hole depth of the structure log)
  - structure logs: <BH>_structures.txt (copied unchanged to data/b2/); ductile = 'S1 Shear-zone', 'S3 Shear-zone',
    'Minor ductile Shear-zone', 'Biotite Band'; brittle = 'Fracture' with aperture > 0 mm; Quartz and Foliation ignored
  - ductile fraction = n_ductile / (n_ductile + n_brittle); undefined (excluded from tests, reported) if the sum is 0
  - significant decrease: dlogT < -2 sqrt(se0^2 + se1^2) from the FS9 frozen rows (recomputed here)
  - Mann-Whitney: one-sided (decreasing intervals higher), exact p by full enumeration of all group assignments (ties handled
    by mid-ranks); Spearman rho of dlogT with ductile fraction, all defined intervals and monitoring only, exact permutation
    p (two-sided) by 100000 random permutations, seed 1
  - reading: 'consistent with the lab rule' if every decreasing interval ranks strictly above the median ductile fraction of the
    defined intervals AND Mann-Whitney p < 0.05; otherwise 'not supported'
  python b2_faultrock.py -> figures_out/b2_summary[_k].json"""
import os, json, itertools, numpy as np, pandas as pd
from scipy.stats import rankdata, spearmanr
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE)
D = '../../data'
T = pd.read_csv('figures_out/fs9_inputs_rows.csv', index_col=0)
C = pd.read_csv(f'{D}/ISC_interval_coordinates.csv'); C = C[C.kind == 'monitoring']
C['key'] = C.interval.str.replace('.', '', regex=False).str.lower(); C = C.set_index('key')
DUC = {'S1 Shear-zone', 'S3 Shear-zone', 'Minor ductile Shear-zone', 'Biotite Band'}
logs = {}
for bh in ('INJ1', 'INJ2', 'PRP1', 'PRP2', 'PRP3'):
    L = pd.read_csv(f'{D}/b2/{bh}_structures.txt', sep='\t', skiprows=[1]); L.columns = [c.strip() for c in L.columns]
    L['Type'] = L.Type.astype(str).str.strip(); logs[bh.lower()] = L
rows = []
for iv, r in T.iterrows():
    top, bot = C.loc[iv, 'top_m'], C.loc[iv, 'bottom_m']; L = logs[iv[:4]]; w = L[(L.Depth >= top) & (L.Depth <= bot)]
    nd = int(w.Type.isin(DUC).sum()); nb = int(((w.Type == 'Fracture') & (w.Aperture > 0)).sum())
    se = np.sqrt(r.se0 ** 2 + r.se1 ** 2); dl = r.logT1 - r.logT0
    rows.append(dict(interval=iv, role=r.role, top=top, bottom=bot, n_ductile=nd, n_brittle=nb,
                     ductile_types=';'.join(sorted(w.Type[w.Type.isin(DUC)].unique())), n_all_logged=int(len(w)),
                     ductile_fraction=nd / (nd + nb) if nd + nb > 0 else np.nan, dlogT=dl, two_se=2 * se,
                     sig_decrease=bool(dl < -2 * se), sig_increase=bool(dl > 2 * se)))
R = pd.DataFrame(rows).set_index('interval'); Rd = R.dropna(subset=['ductile_fraction'])
dec = list(Rd.index[Rd.sig_decrease]); k = len(dec); n = len(Rd)
ranks = rankdata(Rd.ductile_fraction.values); obs_U = ranks[Rd.sig_decrease.values].sum()
Us = [ranks[list(c)].sum() for c in itertools.combinations(range(n), k)]
p_mw = float(np.mean(np.array(Us) >= obs_U - 1e-12))
med = float(Rd.ductile_fraction.median()); all_above = bool((Rd.loc[dec, 'ductile_fraction'] > med).all()) if k else False
def sp(x):
    rho = spearmanr(x.dlogT, x.ductile_fraction).statistic; rng = np.random.default_rng(1); y = x.ductile_fraction.values
    perm = np.array([spearmanr(x.dlogT.values, rng.permutation(y)).statistic for _ in range(100000)])
    return dict(n=int(len(x)), rho=float(rho), p_two_sided=float(np.mean(np.abs(perm) >= abs(rho) - 1e-12)))
res = dict(rows=R.reset_index().to_dict('records'), excluded_undefined=list(R.index[R.ductile_fraction.isna()]),
           sig_decreases=dec, sig_increases=list(Rd.index[Rd.sig_increase]), median_ductile_fraction=med,
           decreases_all_above_median=all_above, mannwhitney_rank_sum=float(obs_U), mannwhitney_p_one_sided_exact=p_mw,
           mannwhitney_n_assignments=len(Us), spearman_all=sp(Rd), spearman_monitoring=sp(Rd[Rd.role == 'monitoring']))
res['reading'] = 'CONSISTENT WITH THE LAB RULE' if (all_above and p_mw < 0.05) else 'NOT SUPPORTED'
st = 'figures_out/b2_summary'; j = 1
while os.path.exists(st + '.json'): st = f'figures_out/b2_summary_{j}'; j += 1
json.dump(res, open(st + '.json', 'w'), indent=1, default=float); print('written', st)
print(R.round(3).to_string()); print(json.dumps({k: v for k, v in res.items() if k != 'rows'}, indent=1, default=float))
