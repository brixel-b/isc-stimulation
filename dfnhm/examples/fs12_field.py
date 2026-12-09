"""FS1/FS2: field-only links between local changes and inter-well connectivity changes (user-approved 9 Dec 2026 03:10;
pre-registered before any run). No model. Data: data/cri_paired_D_v12.csv (usable pairs: field Theis dlogD), data/aperture_all_intervals.csv
(single-hole dlogk pre->post, all intervals except inj2p4), data/interval_midpoints.csv (local x,y,z), data/seismic_catalogue_viewer.csv
(all HS1-HS8 events, same local coordinates). Sample sizes are small and stated; results are evidence, not proof.
FS1 (scales): for each usable pair with dlogk at both ends: dk_min = min(dlogk_src, dlogk_obs) (series / weakest-end, critical-path
  analogue), dk_mean (continuum average), dk_src, dk_obs.
  Rule FS1: Spearman rho(dlogD, dk_min) >= 0.4 and one-sided permutation p < 0.05 -> LINKED (weakest end); else NOT LINKED.
  Permutation: shuffle dlogk across the 16 intervals (pair structure kept), 10000 permutations (seed 1).
  Reported with the same test: dk_mean, dk_src, dk_obs (descriptive comparison; no verdict beyond the primary).
FS2 (seismicity): connecting zone = cylinder of radius r around the 3D segment joining the two interval midpoints; N = events in it;
  density = N / pair length. Primary r = 2 m, secondary r = 4 m.
  Rule FS2: rho(dlogD, log10(1 + density)) at r = 2 m >= 0.4 and one-sided permutation p < 0.05 -> SEISMICITY-LINKED; else NOT LINKED.
  Permutation: shuffle dlogD across pairs, 10000 (seed 2) - ignores pair dependence (shared intervals); stated limitation.
  Descriptive: tunnel capture (3 sources, TQ1) vs dlogk of the source interval.
  python fs12_field.py -> figures_out/fs12_summary[_k].json + _rows.csv"""
import os, json, numpy as np, pandas as pd
from scipy.stats import spearmanr
HERE = os.path.dirname(os.path.abspath(__file__)); DATA = os.path.join(HERE, '..', '..', 'data'); FIG = os.path.join(HERE, 'figures_out')
F = pd.read_csv(f'{DATA}/cri_paired_D_v12.csv'); F = F[F.usable.astype(bool)].copy()
A = pd.read_csv(f'{DATA}/aperture_all_intervals.csv', index_col=0); M = pd.read_csv(f'{DATA}/interval_midpoints.csv', index_col=0)
E = pd.read_csv(f'{DATA}/seismic_catalogue_viewer.csv')[['x', 'y', 'z']].dropna().values


def cyl_count(p, q, r):
    v = q - p; L = np.linalg.norm(v); u = v / L; w = E - p; s = w @ u
    d = np.linalg.norm(w - np.outer(s, u), axis=1); return int(np.sum((s >= 0) & (s <= L) & (d <= r))), L


rows = []
for x in F.itertuples():
    p, q = M.loc[x.source, ['x', 'y', 'z']].values.astype(float), M.loc[x.obs, ['x', 'y', 'z']].values.astype(float)
    n2, L = cyl_count(p, q, 2.0); n4, _ = cyl_count(p, q, 4.0)
    ks = A.dlogk.get(x.source, np.nan); ko = A.dlogk.get(x.obs, np.nan)
    rows.append(dict(source=x.source, obs=x.obs, dlogD=x.dlogD_theis, L=L, n2=n2, n4=n4, dens2=n2 / L, dens4=n4 / L,
                     dk_src=ks, dk_obs=ko, dk_min=np.nanmin([ks, ko]) if np.isfinite(ks) and np.isfinite(ko) else np.nan,
                     dk_mean=np.nanmean([ks, ko]) if np.isfinite(ks) and np.isfinite(ko) else np.nan))
R = pd.DataFrame(rows)
IV = sorted(A.index)


def perm_fs1(col, B=10000):
    q = R[np.isfinite(R[col])]; r0 = spearmanr(q.dlogD, q[col])[0]; rng = np.random.default_rng(1); cnt = 0
    for _ in range(B):
        sh = dict(zip(IV, rng.permutation(A.loc[IV, 'dlogk'].values)))
        ks, ko = q.source.map(sh).values, q.obs.map(sh).values
        v = {'dk_min': np.minimum(ks, ko), 'dk_mean': 0.5 * (ks + ko), 'dk_src': ks, 'dk_obs': ko}[col]
        cnt += spearmanr(q.dlogD, v)[0] >= r0
    return float(r0), float((cnt + 1) / (B + 1)), int(len(q))


fs1 = {c: dict(zip(('rho', 'p', 'n'), perm_fs1(c))) for c in ('dk_min', 'dk_mean', 'dk_src', 'dk_obs')}
fs1['verdict'] = 'LINKED (weakest end)' if fs1['dk_min']['rho'] >= 0.4 and fs1['dk_min']['p'] < 0.05 else 'NOT LINKED'


def perm_fs2(col, B=10000):
    y = np.log10(1 + R[col].values); r0 = spearmanr(R.dlogD, y)[0]; rng = np.random.default_rng(2)
    cnt = sum(spearmanr(rng.permutation(R.dlogD.values), y)[0] >= r0 for _ in range(B)); return float(r0), float((cnt + 1) / (B + 1)), int(len(R))


fs2 = {c: dict(zip(('rho', 'p', 'n'), perm_fs2(c))) for c in ('dens2', 'dens4')}
fs2['verdict'] = 'SEISMICITY-LINKED' if fs2['dens2']['rho'] >= 0.4 and fs2['dens2']['p'] < 0.05 else 'NOT LINKED'
fs2['pairs_with_events_r2'] = int((R.n2 > 0).sum())
TQ = json.load(open(f'{FIG}/tq1_summary.json'))['per_source']
tun = {k: dict(capture_delta_field=v['field_delta'], dlogk_src=float(A.dlogk.get(k, np.nan))) for k, v in TQ.items()}
Sm = dict(n_usable_pairs=len(R), FS1=fs1, FS2=fs2, tunnel_descriptive=tun)
st_ = os.path.join(FIG, 'fs12_summary'); k = 1
while os.path.exists(st_ + '.json'): st_ = os.path.join(FIG, f'fs12_summary_{k}'); k += 1
json.dump(Sm, open(st_ + '.json', 'w'), indent=1, default=float); R.to_csv(st_ + '_rows.csv', index=False)
print(json.dumps(Sm, indent=1, default=float)); print('written', st_)
