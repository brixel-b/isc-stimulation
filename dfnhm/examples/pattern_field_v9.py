"""Pre-registered 4 Dec 2026 14:10: field vs v9 connectivity pattern. (2) per-pair Spearman, (4) field percentile within realisations,
(5) panel-b mechanism: dlog S_app vs corridor seismicity N (field events within 3 m of the source-monitoring line, 3D) and vs the model
stimulation proxy P (sum over the six stimulations of the rule's weight at the line, view plane), after source fixed effects + log D0 + log r
(+ realisation fixed effects for pooled model values). Targeted zones and control. Writes out/concept_campaign/pattern_field_v9.{txt,csv}."""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]
import json, glob, re, pickle, numpy as np, pandas as pd
from scipy import stats
OUT = 'out/concept_campaign'; W = 3.0
F = pd.read_csv(_ROOT / 'data' / 'cri_paired_D_v12.csv'); FU = F[F.usable.astype(bool)].reset_index(drop=True)
G = json.load(open(_ROOT / 'dfnhm' / 'field' / 'site_geom.json')); XY = {k: np.array(v) for k, v in G['intervals'].items()}
INJ = dict(HS2='inj1p1', HS3='inj1p2', HS5='inj1p3', HS4='inj1p4', HS8='inj1p5', HS1='inj2p1')
M = pd.read_csv(_ROOT / 'data' / 'interval_midpoints.csv', index_col=0)
cat = pd.read_csv(_ROOT / 'data' / 'seismic_catalogue_viewer.csv').dropna(subset=['MA']); X = cat[['x', 'y', 'z']].values.astype(float)
def seg_dist(P, A, B):
    v = B - A; s = np.clip((P - A) @ v / (v @ v), 0, 1); return np.linalg.norm(P - (A + s[..., None] * v), axis=-1)
def corridor_n(a, b): return int((seg_dist(X, M.loc[a, ['x', 'y', 'z']].values.astype(float), M.loc[b, ['x', 'y', 'z']].values.astype(float)) < W).sum())
def proxy(a, b):
    w = 0.0
    for h, iv in INJ.items():
        d = float(seg_dist(XY[iv][None, :], XY[a], XY[b])[0]); w += 1.0 if d <= 1.5 else np.exp(-(d - 1.5) / 5.0)
    return w
FU['N'] = [corridor_n(a, b) for a, b in zip(FU.source, FU.obs)]; FU['P'] = [proxy(a, b) for a, b in zip(FU.source, FU.obs)]
FU['dS'], FU['dT'], FU['dD'] = np.log10(FU.S1 / FU.S0), np.log10(FU.T1 / FU.T0), np.log10(FU.D1 / FU.D0)
def model_vals(tag, mode):
    rows = []
    for f in glob.glob(f'{OUT}/site{tag}_parts/{mode}_[0-9]*.pkl'):
        s = int(re.findall(r'_(\d+)\.pkl', f)[0]); R = pickle.load(open(f, 'rb'))
        for _, l in FU.iterrows():
            a, b = R['links0'].get((l.source, l.obs)), R['snaps']['HS1']['links'].get((l.source, l.obs))
            if a is None or b is None or not (a[0] and b[0]) or not all(np.isfinite([a[1], b[1], a[2], b[2]])) or min(a[1], b[1], a[2], b[2]) <= 0: continue
            rows.append(dict(seed=s, source=l.source, obs=l.obs, dS=np.log10(b[2] / a[2]), dT=np.log10(b[1] * b[2] / (a[1] * a[2])), dD=np.log10(b[1] / a[1]), lgD0=np.log10(a[1])))
    return pd.DataFrame(rows)
MV = {'targeted': model_vals('_v9_test', 'patch'), 'control': model_vals('_v9_testC1', 'patch_mis')}
L = []; rng = np.random.default_rng(11); out_rows = []
L.append(f'field: {len(FU)} usable pairs; corridor N median {FU.N.median():.0f}; proxy P median {FU.P.median():.2f}')
for nm, D in MV.items():
    g = D.groupby(['source', 'obs']); med = g[['dS', 'dT', 'dD']].median(); cnt = g.size().rename('n')
    J = FU.merge(med, left_on=['source', 'obs'], right_index=True, suffixes=('', '_m')).merge(cnt, left_on=['source', 'obs'], right_index=True)
    J5 = J[J.n >= 5]
    L.append(f'\n== v9 {nm}: {len(D)} realisation x pair values; pairs with >= 5 realisations: {len(J5)} ({", ".join(a.upper() + "-" + b.upper() for a, b in zip(J5.source, J5.obs))})')
    for y in ('dS', 'dT', 'dD'):   # (2) pair correlation
        r = stats.spearmanr(J5[y], J5[y + '_m'])[0]; perm = np.array([stats.spearmanr(J5[y], rng.permutation(J5[y + '_m'].values))[0] for _ in range(10000)])
        L.append(f'(2) {y}: Spearman field vs v9 median {r:+.2f}, permutation p (two-sided) {np.mean(np.abs(perm) >= abs(r)):.3f}; '
                 f'median field {J5[y].median():+.2f}, v9 {J5[y + "_m"].median():+.2f}')
    for y in ('dS', 'dT', 'dD'):   # (4) percentile of the field value
        pc = []
        for _, l in J5.iterrows():
            v = D[(D.source == l.source) & (D.obs == l.obs)][y].values; pc.append(100 * (np.sum(v < l[y]) + 0.5 * np.sum(v == l[y])) / len(v))
        pc = np.array(pc); L.append(f'(4) {y}: field percentile within realisations, median {np.median(pc):.0f}; outside 5-95 %: {np.mean((pc < 5) | (pc > 95)):.0%} ({np.sum((pc < 5) | (pc > 95))}/{len(pc)}); values {np.round(pc).astype(int).tolist()}')
        for (_, l), p in zip(J5.iterrows(), pc): out_rows.append(dict(set=nm, source=l.source, obs=l.obs, var=y, field=l[y], v9_median=l[y + '_m'], n=l.n, pct=p))
# (5) mechanism regressions
def av(P, y, x, fe):
    Z = np.c_[np.ones(len(P)), P[['lgD0', 'lgr']].values] if 'lgr' in P else None
    cols = [np.ones(len(P)), P['lgD0'].values, P['lgr'].values] + [pd.get_dummies(P[c], drop_first=True).astype(float).values for c in fe]
    Z = np.column_stack(cols)
    def res(v): b, *_ = np.linalg.lstsq(Z, v, rcond=None); return v - Z @ b
    xr, yr = res(P[x].values), res(P[y].values); b = (xr @ yr) / (xr @ xr); e = yr - b * xr; dof = len(yr) - Z.shape[1] - 1
    se = np.sqrt((e @ e) / dof / (xr @ xr)); return b, 2 * stats.t.sf(abs(b / se), dof), len(yr)
FU['lgD0'], FU['lgr'], FU['lgN'], FU['lgP'] = np.log10(FU.D0), np.log10(FU.r), np.log10(1 + FU.N), np.log10(1 + FU.P)
L.append('\n== (5) mechanism (slope, p, n): dlog S_app and dlog T vs log(1+N) [field seismicity corridor] and vs log(1+P) [stimulation-rule proxy]')
for y in ('dS', 'dT'):
    for x in ('lgN', 'lgP'):
        b, p, n = av(FU, y, x, ['source']); L.append(f'field     {y} vs {x}: slope {b:+.2f}, p {p:.3f}, n {n}')
for nm, D in MV.items():
    P = D.merge(FU[['source', 'obs', 'r', 'lgN', 'lgP']], on=['source', 'obs']); P['lgr'] = np.log10(P.r)
    for y in ('dS', 'dT'):
        for x in ('lgN', 'lgP'):
            b, p, n = av(P, y, x, ['source', 'seed']); L.append(f'v9 {nm:9s} {y} vs {x}: slope {b:+.2f}, p {p:.3g}, n {n} (pooled, realisation FE)')
open(f'{OUT}/pattern_field_v9.txt', 'w').write('\n'.join(L) + '\n'); pd.DataFrame(out_rows).to_csv(f'{OUT}/pattern_field_v9.csv', index=False)
FU.to_csv(f'{OUT}/pattern_field_pairs.csv', index=False); print('\n'.join(L))
