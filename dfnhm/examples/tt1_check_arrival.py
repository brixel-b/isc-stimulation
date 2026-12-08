"""TT1 sanity check (pre-registered 8 Dec 2026 ~20:00, Docs log; committed before running): does the diffusive travel time tau rank the
pairs like the model's own arrival times?
Arrival time t_a of pair (A, B) in the INV1 state and test design of each campaign (the same forward model as INV1): the first time at which
dp_B reaches 10 % of dp_B at the field window end t_e (log-time interpolation); pairs with dp_B(t_e) < 0.03 kPa are excluded.
Rule: Spearman rho between log tau^2 and log t_a over the pairs of each realisation and state; median over realisations and states
    >= 0.7 -> CONSISTENT; < 0.4 -> INCONSISTENT; else WEAK. Descriptive: median t_a / tau^2.
  python tt1_check_arrival.py -> figures_out/tt1_arrival_check[_k].json"""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from scipy.stats import spearmanr
import inv1_core as I, adjoint_loc_v1 as J
FIG = os.path.join(HERE, 'figures_out'); used = json.load(open(os.path.join(FIG, 'inv1_field_summary_3.json')))['G1']['used']; ne = I.NE
out = {}; rhos = []; ratios = []
for seed in used:
    x1, x2 = J.load_state(seed); fw = I.Forward(seed); T = np.load(os.path.join(HERE, 'out', 'tt1', f'tt1_r{seed}.npz'))
    for st in ('pre', 'post'):
        post = st == 'post'; mT, mS = x1[:ne] + (x2[:ne] if post else 0), x1[ne:2 * ne] + (x2[ne:2 * ne] if post else 0)
        sim = fw.simulate(mT, mS, x1[2 * ne], post); te_c = 'te_post' if post else 'te_pre'; lt, la = [], []
        for r in fw.F.itertuples():
            p = (r.source, r.obs); key = f'{st}|{p[0]}|{p[1]}|tau'
            if p not in sim or key not in T.files: continue
            t, dp, Q, rr = sim[p]; pos = t > 0; te = float(getattr(r, te_c)); dpe = float(np.interp(np.log(te), np.log(t[pos]), dp[pos]))
            if dpe < I.DP_MIN_KPA: continue
            k = np.where(pos & (dp >= 0.1 * dpe))[0]
            if len(k) == 0: continue
            k = k[0]; ta = t[k] if k == 0 or t[k - 1] <= 0 else float(np.exp(np.interp(np.log(0.1 * dpe), np.log(np.maximum(dp[k - 1:k + 1], 1e-30)), np.log(t[k - 1:k + 1]))))
            tau = float(T[key]); lt.append(2 * np.log10(tau)); la.append(np.log10(ta)); ratios.append(ta / tau ** 2)
        rho = float(spearmanr(lt, la)[0]); rhos.append(rho); out[f'{seed}|{st}'] = dict(rho=rho, n=len(lt))
m = float(np.median(rhos))
S = dict(per=out, median_rho=m, verdict='CONSISTENT' if m >= 0.7 else ('INCONSISTENT' if m < 0.4 else 'WEAK'), median_ta_over_tau2=float(np.median(ratios)),
         ta_over_tau2_p10_p90=[float(np.percentile(ratios, 10)), float(np.percentile(ratios, 90))])
st_ = os.path.join(FIG, 'tt1_arrival_check'); k = 1
while os.path.exists(st_ + '.json'): st_ = os.path.join(FIG, f'tt1_arrival_check_{k}'); k += 1
json.dump(S, open(st_ + '.json', 'w'), indent=1); print(json.dumps({k: v for k, v in S.items() if k != 'per'}, indent=1)); print('rho range', min(rhos), max(rhos)); print('written', st_)
