"""POST-HOC diagnostic (definition logged and approved by Bernard, 3 Dec 2026 14:15, before computing): backbone share of the stimulation openings.
Backbone (amended 14:25, steady state undefined for isolated source clusters): transient cross-hole tests as run on the pre-stimulation network;
segment on the backbone if the volume passing through it >= THR x injected volume in any source test; borehole segments excluded. Thresholds 0.01 (main), 0.001, 0.1.
Share: sum over sub-cells of l x (zero-stress aperture increase) on backbone segments / total, after all six stimulations (upto HS1).
Networks rebuilt from seeds 27-50 (checked identical to the saved runs). Compared with network-mean dlogD from analyse_v9 (v9 real, C1 misplaced)."""
import os, sys, pickle, numpy as np
os.environ.update(dict(SITE_L='80', SITE_DX='0.5', SUB='1', R_INT='0.5', SS_M='1e-7', FIT_WINDOWS='1', TAPER_R='0', SEG_RULES='1', BC='edge', MATCH_SRC_DP='0',
                       FIT_PROTO='v13', TSTRUCT='m14', DSCALE='1', HS1Z='', M14_SHIFT='4.0', RATE_FAC='4.0', LINE='1', LAM='5', OPEN_MODE='patch', TAG='_bb'))
sys.argv = ['backbone_v9.py']
import sitesec as SS
from dfnhm.flow import solve
from scipy.stats import spearmanr
THR = (0.01, 0.001, 0.1); OUT = 'out/concept_campaign'
def backbone(S):
    # amended 14:25: steady state is undefined where a source cluster has no boundary node, so use the transient tests as run
    # (field rate and duration, backward Euler): fraction of the injected volume that passes through each segment during the test
    from dfnhm.model import LinearTransient, decade_grid
    m = S['model']; net = m.net; b, st = SS.insitu(S, S['bz']); T = b ** 3 / (12 * m.fluid.mu); C = T / np.maximum(net.seg_len, 1e-6)
    sol = LinearTransient(m, b=b, s=st); qmax = np.zeros(len(T))
    for src, (nm, q0, q1, dur) in SS.SRC.items():
        Q = q0 * SS.PD.MLMIN / SS.cc.H; t = decade_grid(1.0, dur, 12); x = np.zeros(len(sol.free)); qv = np.zeros(len(sol.free)); qv[sol.pos[net.wells[src]]] = Q; vol = np.zeros(len(T))
        for k in range(1, len(t)):
            dt = t[k] - t[k - 1]; x = sol.solve(dt, sol.Cf / dt * x + qv); p = np.zeros(len(net.nodes)); p[sol.free] = x
            vol += dt * np.abs(C * (p[net.seg_i] - p[net.seg_j]))
        qmax = np.maximum(qmax, vol / (Q * t[-1]))
    return qmax, S['bh']
rows = []
for sd in range(27, 51):
    S = SS.setup(sd); qmax, bh = backbone(S); u = S['sub']; deltas, _ = SS.v8_solve(S)
    r = dict(seed=sd, n_seg=len(qmax))
    for thr in THR: r[f'bbfrac_{thr}'] = float(np.mean((qmax >= thr) & ~bh))
    for place, key in (('real', 'v9'), ('misplaced', 'C1')):
        inc = (SS.v8_apply(S, deltas, place, upto='HS1') - S['bz']) * u['l']; inc = np.where(u['bh'], 0.0, inc)
        for thr in THR: on = ((qmax >= thr) & ~bh)[u['sid']]; r[f'{key}_share_{thr}'] = float(inc[on].sum() / inc.sum())
    rows.append(r); print(sd, {k: round(v, 3) for k, v in r.items() if 'share_0.01' in k}, flush=True)
import pandas as pd
B = pd.DataFrame(rows); H = pickle.load(open(f'{OUT}/v9_heldout.pkl', 'rb')); B['D_v9'] = H['D']; B['D_C1'] = H['DC']
B.to_csv(f'{OUT}/v9_backbone.csv', index=False)
L = []
for thr in THR:
    a, c = B[f'v9_share_{thr}'], B[f'C1_share_{thr}']
    x = np.r_[a, c]; y = np.r_[B.D_v9, B.D_C1]; lab = np.r_[np.ones(len(a)), np.zeros(len(c))]
    X = np.column_stack([np.ones_like(x), x, lab]); beta, *_ = np.linalg.lstsq(X, y, rcond=None); res = y - X @ beta
    cov = (res @ res / (len(y) - 3)) * np.linalg.inv(X.T @ X); se = np.sqrt(np.diag(cov))
    from scipy.stats import t as tdist; pv = 2 * tdist.sf(np.abs(beta / se), len(y) - 3)
    L += [f'threshold {thr:g} of injected rate (backbone = {B[f"bbfrac_{thr}"].median():.1%} of segments, median)',
          f'  backbone share of added aperture: v9 median {a.median():.2f} [{a.quantile(.16):.2f}, {a.quantile(.84):.2f}]; C1 {c.median():.2f} [{c.quantile(.16):.2f}, {c.quantile(.84):.2f}]',
          f'  Spearman share vs dlogD: v9 {spearmanr(a, B.D_v9)[0]:+.2f} (p {spearmanr(a, B.D_v9)[1]:.2g}); C1 {spearmanr(c, B.D_C1)[0]:+.2f} (p {spearmanr(c, B.D_C1)[1]:.2g}); pooled {spearmanr(x, y)[0]:+.2f} (p {spearmanr(x, y)[1]:.2g})',
          f'  dlogD ~ share + label: share {beta[1]:+.2f} (p {pv[1]:.2g}), real-zone label {beta[2]:+.2f} (p {pv[2]:.2g}); raw v9-C1 difference {np.median(B.D_v9 - B.D_C1):+.2f}']
print('\n'.join(L)); open(f'{OUT}/v9_backbone.txt', 'w').write('\n'.join(L) + '\n')
