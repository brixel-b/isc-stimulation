"""Descriptive, post hoc (13 Dec 2026, requested by Bernard): reciprocity of the POST cross-hole responses.
For each existing link tested in both directions (cri_paired_D, cross-borehole), asymmetry index
  a_dpQ = log10(dpQ600(A->B) / dpQ600(B->A))   (dp/Q at 600 s from the raw POST records, existing_kinematics.csv)
  a_D   = log10(D1(A->B) / D1(B->A))           (post diffusivity of the paired fits)
Linear diffusion is reciprocal (a = 0 for any heterogeneity); |a| > log10(2) is flagged as beyond the typical test scatter.
Covariates: source pressure ratio log10(src_dp_post(A)/src_dp_post(B)) and whether an end is an S1-stimulated interval."""
import os, numpy as np, pandas as pd
from scipy import stats
OUT = 'out/fld3_gained_kin/reciprocity.csv'; assert not os.path.exists(OUT)
E = pd.read_csv('out/fld3_gained_kin/existing_kinematics.csv'); P = pd.read_csv('../../data/cri_paired_D.csv')
E = E.merge(P[['source', 'obs', 'D1', 'src_dp_post']], on=['source', 'obs'])
S1 = {'inj1p1': 'HS2', 'inj1p2': 'HS3', 'inj1p5': 'HS8', 'inj2p1': 'HS1'}
d = {(r.source, r.obs): r for r in E.itertuples()}; rows = []; seen = set()
for (a, b), r in d.items():
    if (b, a) not in d or (b, a) in seen or a[:4] == b[:4]: continue
    seen.add((a, b)); s = d[(b, a)]
    adq = np.log10(r.dpQ600 / s.dpQ600) if r.dpQ600 > 0 and s.dpQ600 > 0 else (np.inf if r.dpQ600 > 0 else -np.inf)
    rows.append(dict(A=a, B=b, dpQ_AB=r.dpQ600, dpQ_BA=s.dpQ600, a_dpQ=adq, a_D=np.log10(r.D1 / s.D1), Q_A=r.Qpost, Q_B=s.Qpost,
                     p_src_A_kPa=r.src_dp_post, p_src_B_kPa=s.src_dp_post, a_psrc=np.log10(r.src_dp_post / s.src_dp_post),
                     S1_end=('A:' + S1[a]) if a in S1 else (('B:' + S1[b]) if b in S1 else '')))
R = pd.DataFrame(rows); R['strong'] = (R.a_dpQ.abs() > np.log10(2)) | (R.a_D.abs() > np.log10(2)); R.to_csv(OUT, index=False)
print(R.round(3).to_string())
f = np.isfinite(R.a_dpQ)
print('n =', len(R), '| |a_dpQ| > log 2:', int((R.a_dpQ.abs() > np.log10(2)).sum()), '| |a_D| > log 2:', int((R.a_D.abs() > np.log10(2)).sum()))
print('Spearman a_D vs a_psrc: rho %.2f p %.2f' % stats.spearmanr(R.a_D, R.a_psrc))
print('|a_D| with S1-stimulated end: %s ; without: %s' % (R[R.S1_end != ''].a_D.abs().round(2).tolist(), R[R.S1_end == ''].a_D.abs().round(2).tolist()))
