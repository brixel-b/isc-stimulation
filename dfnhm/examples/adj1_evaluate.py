"""ADJ1 evaluation: applies the rules L1-L4 exactly as pre-registered in adjoint_loc_v1.py (tag adj1-prereg-2026-12-08).
  python adj1_evaluate.py -> figures_out/adj1_summary[_k].json and adj1_metrics[_k].png"""
import os, sys, glob, json, numpy as np
from scipy.stats import spearmanr
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import inv1_core as I, run_inv1_field as RF
OUT = os.path.join(HERE, 'out', 'adj1'); FIG = os.path.join(HERE, 'figures_out')
used = json.load(open(os.path.join(FIG, 'inv1_field_summary_3.json')))['G1']['used']
E = I.ELEM; iS31, iINT = E.index('S3.1'), E.index('interval')
O0, O1 = RF.field_obs(False), RF.field_obs(True)
dfield = {k[0]: O1[k][0] - O0[k][0] for k in O0 if k[1] == 'logdp' and k in O1}


def load(seed):
    Z = np.load(os.path.join(OUT, f'adj1_r{seed}.npz')); f = Z['felem'].astype(float); ln = Z['seg_len']; P = {}
    for k in Z.files:
        if k.endswith('|KT'):
            st, s, o, tk, _ = k.split('|'); KT = Z[k].astype(float); KS = Z[k[:-2] + 'KS'].astype(float)
            P[(st, (s, o), tk)] = dict(KT=KT, KS=KS, J=KT @ f, r=float(Z[k[:-2] + 'r'][0]))
    return P, ln, Z


def leff(K, ln): a = np.abs(K); return a.sum() ** 2 / np.sum(K ** 2 / np.maximum(ln, 1e-9))


R = {}
for seed in used:
    P, ln, _ = load(seed); res = {}
    for st in ('pre', 'post'):
        pairs = sorted({p for (s_, p, tk) in P if s_ == st and tk == 'te'})
        J = np.array([P[(st, p, 'te')]['J'] for p in pairs])
        a, b = J[:, iS31], J[:, iINT]; res[f'L1_cos_{st}'] = float(abs(a @ b) / (np.linalg.norm(a) * np.linalg.norm(b)))
        if st == 'pre':
            y = np.array([dfield.get(p, np.nan) for p in pairs]); ok = np.isfinite(y)
            res['L2_rho'] = {E[j]: float(spearmanr(J[ok, j], y[ok])[0]) for j in range(len(E))}; res['L2_n'] = int(ok.sum())
            sh = np.array([np.abs(P[(st, p, 'te')]['J'][:len(E)]).sum() / np.abs(P[(st, p, 'te')]['KT']).sum() for p in pairs])
            prp = np.array([p[1].startswith('prp') for p in pairs])
            res['L4_share_prp'] = float(np.median(sh[prp])); res['L4_share_other'] = float(np.median(sh[~prp])); res['L4_n_prp'] = int(prp.sum())
    both = sorted({p for (s_, p, tk) in P if s_ == 'pre' and tk == 'te'} & {p for (s_, p, tk) in P if s_ == 'post' and tk == 'te'})
    lr = [np.log10(leff(P[('post', p, 'te')]['KT'], ln) / leff(P[('pre', p, 'te')]['KT'], ln)) for p in both]
    res['L3_median_log_ratio'] = float(np.median(lr)); res['L3_n_pairs'] = len(both); R[seed] = res

S = dict(used=used, per_realisation=R)
c_pre = np.median([R[s]['L1_cos_pre'] for s in used]); c_post = np.median([R[s]['L1_cos_post'] for s in used])
v = lambda c: 'INSEPARABLE' if c >= 0.9 else ('SEPARABLE' if c <= 0.6 else 'PARTIAL')
S['L1'] = dict(median_abs_cos_pre=float(c_pre), median_abs_cos_post=float(c_post), verdict_pre=v(c_pre), verdict_post=v(c_post))
S['L2'] = {e: dict(median_rho=float(np.median([R[s]['L2_rho'][e] for s in used])), CONSISTENT=bool(np.median([R[s]['L2_rho'][e] for s in used]) >= 0.4)) for e in E}
l3 = np.array([R[s]['L3_median_log_ratio'] for s in used]); m3 = float(np.median(l3))
S['L3'] = dict(median=m3, frac_negative=float(np.mean(l3 < 0)),
               verdict='CHANNELISED' if (m3 < -0.05 and np.mean(l3 < 0) >= 0.8) else ('BROADENED' if (m3 > 0.05 and np.mean(l3 > 0) >= 0.8) else 'NO CLEAR CHANGE'))
sp, so = np.median([R[s]['L4_share_prp'] for s in used]), np.median([R[s]['L4_share_other'] for s in used])
S['L4'] = dict(median_share_prp=float(sp), median_share_other=float(so), verdict='PRP SAMPLE MAINLY BACKGROUND' if so - sp > 0.1 else 'NO DIFFERENCE > 0.1')
stem = os.path.join(FIG, 'adj1_summary'); k = 1
while os.path.exists(stem + '.json'): stem = os.path.join(FIG, f'adj1_summary_{k}'); k += 1
json.dump(S, open(stem + '.json', 'w'), indent=1)
print(json.dumps({k: S[k] for k in ('L1', 'L2', 'L3', 'L4')}, indent=1)); print('written', stem)
