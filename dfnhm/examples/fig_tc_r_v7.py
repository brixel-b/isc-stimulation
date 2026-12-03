"""t_c vs distance (Brixel et al. 2020b Fig. 14a style): field arrival times (Brixel), field Theis t_c (v1.3, pre/post), DFN model Theis t_c
(48 networks, _v7_main, pre/post), and walk dimension d_w = 2 + theta per network (OLS of log t_c on log r, and RMA)."""
import numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, analyse_v7 as A
plt.rcParams.update({'font.size': 8, 'axes.spines.top': False, 'axes.spines.right': False})
F = A.F; K = A.K; R = dict(zip(K, F.r))
B = pd.read_csv('/home/claude/rawcri/brixel2020/preHS_tc_radialDis_allObs.txt', sep='\t', na_values=['#N/A']).dropna(subset=['r', 't1'])
def dw(r, t, how='ols'):
    ok = np.isfinite(r) & np.isfinite(t) & (t > 0); x, y = np.log10(r[ok]), np.log10(t[ok])
    if ok.sum() < 6: return np.nan
    b = np.polyfit(x, y, 1)[0]
    return b if how == 'ols' else np.sign(b) * np.std(y) / np.std(x)          # RMA slope = sign(r) * sd_y / sd_x
X = A.load('_v7_main', 'events'); seeds = sorted(X)
M0 = np.array([[R[k] ** 2 / 4 / X[s]['links0'][k][1] if X[s]['links0'][k][0] and X[s]['links0'][k][1] > 0 else np.nan for k in K] for s in seeds])
M1 = np.array([[R[k] ** 2 / 4 / X[s]['snaps']['HS1']['links'][k][1] if X[s]['snaps']['HS1']['links'][k][0] and X[s]['snaps']['HS1']['links'][k][1] > 0 else np.nan for k in K] for s in seeds])
r = np.array([R[k] for k in K]); u = F.usable.values.astype(bool)
f0, f1 = (r ** 2 / 4 / F.D0.values), (r ** 2 / 4 / F.D1.values)
res = {}
for how in ('ols', 'rma'):
    res[how] = dict(model_pre=[dw(r, m, how) for m in M0], model_post=[dw(r, m, how) for m in M1], field_pre=dw(r[u], f0[u], how), field_post=dw(r[u], f1[u], how),
                    brixel_t1=dw(B.r.values, B.t1.values.astype(float), how))
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.3), gridspec_kw=dict(width_ratios=[1.25, 1]))
a = ax[0]; rg = np.geomspace(1, 1000, 50)
for D, g in ((1e-2, '#888'), (1e-1, '#bbb'), (1, '#ddd')): a.loglog(rg, rg ** 2 / 4 / D, '--', c=g, lw=1); a.text(1.15, 1.2 ** 2 / 4 / D * 1.6, f'D = {D:g} m²/s', fontsize=6, color='#666')
a.loglog(B.r, B.t1, 'o', ms=3.5, mfc='none', mec='#999', label='field arrival times (Brixel et al. 2020b)')
med0, med1 = np.nanmedian(M0, 0), np.nanmedian(M1, 0); q0 = np.nanpercentile(M0, [10, 90], 0)
okm = np.isfinite(med0)
a.errorbar(r[okm], med0[okm], yerr=[med0[okm] - q0[0][okm], q0[1][okm] - med0[okm]], fmt='s', ms=3.5, c='#1f5fc9', elinewidth=.6, capsize=0, label='model pre (median, 10–90 %, 48 networks)')
a.loglog(r[np.isfinite(med1)], med1[np.isfinite(med1)], 's', ms=3.5, mfc='none', mec='#1f5fc9', label='model post')
a.loglog(r[u], f0[u], 'o', ms=4, c='k', label='field Theis $t_c$ pre (v1.3)'); a.loglog(r[u], f1[u], 'o', ms=4, mfc='none', mec='k', label='field Theis $t_c$ post')
a.set_xlim(1, 100); a.set_ylim(1, 1e6); a.set_xlabel('Distance r (m)'); a.set_ylabel('Characteristic time $t_c$ (s)'); a.legend(fontsize=5.8, frameon=False, loc='upper left')
b = ax[1]
for i, (how, off) in enumerate((('ols', -0.12), ('rma', 0.12))):
    d = res[how]; c = '#1f5fc9'
    for j, key in enumerate(('model_pre', 'model_post')):
        v = np.array(d[key]); v = v[np.isfinite(v)]; x = j + off
        b.plot([x] * 2, np.percentile(v, [10, 90]), c=c, lw=1.2, alpha=.6 if how == 'rma' else 1); b.plot(x, np.median(v), 'D' if how == 'ols' else 'o', c=c, ms=4)
    b.plot(0 + off, d['field_pre'], 'D' if how == 'ols' else 'o', c='k', ms=5, mfc='k'); b.plot(1 + off, d['field_post'], 'D' if how == 'ols' else 'o', c='k', ms=5, mfc='none')
    b.plot(-0.6, d['brixel_t1'], 'D' if how == 'ols' else 'o', c='#999', ms=5)
b.axhline(3.4, c='#999', ls='-.', lw=.8); b.text(1.45, 3.45, 'published 3.4', fontsize=6, color='#666', ha='right'); b.axhline(2, c='#ccc', lw=.6)
b.set_xticks([-0.6, 0, 1]); b.set_xticklabels(['Brixel t1\n(pre)', 'pre', 'post']); b.set_xlim(-1, 1.5)
b.set_ylabel('$d_w = 2 + \\theta$'); b.plot([], [], 'D', c='#555', ms=4, label='OLS (log $t_c$ on log r)'); b.plot([], [], 'o', c='#555', ms=4, label='RMA'); b.plot([], [], c='#1f5fc9', label='model (median, 10–90 %)'); b.plot([], [], 'o', c='k', label='field (v1.3, 23 links)')
b.legend(fontsize=5.8, frameon=False, loc='upper right')
fig.tight_layout(); fig.savefig('/home/claude/audited/figures_out/tc_r_v7.png', dpi=170)
for how in res: print(how, {k: (round(float(np.nanmedian(v)), 2) if isinstance(v, list) else round(float(v), 2)) for k, v in res[how].items()})
