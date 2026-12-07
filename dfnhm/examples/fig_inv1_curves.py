"""INV1: field vs modelled pressure responses for one source test (display only).
  python fig_inv1_curves.py SEED SOURCE [pre|post]  -> figures_out/inv1_curves_{SOURCE}_{camp}_r{SEED}[_k].png/.pdf
Model: best stage-1 start (pre) or stage 1 + best stage-2 start (post) of that realisation; grey dashed = v11 (no inversion).
Field: binned curves of protocol v1.3 (data/rawcri_v12/v12_diag.pkl). Shaded: field fit window [ts, te]; vertical line: te (where dp_end is taken)."""
import os, sys, json, glob, pickle, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import run_inv1_field as RF, inv1_core as I
sd, src = int(sys.argv[1]), sys.argv[2]; camp = sys.argv[3] if len(sys.argv) > 3 else 'pre'; post = camp == 'post'; LIN = 'lin' in sys.argv[4:]; DER = 'deriv' in sys.argv[4:]   # lin: linear axes (time in h); deriv: log-log with Bourdet derivatives (L = 0.2)
OUT = os.path.join(HERE, 'out', 'inv1_field'); best = lambda pre: min((json.load(open(f)) for f in glob.glob(os.path.join(OUT, pre + '_*.json'))), key=lambda r: r['cost'])
b1 = best(f'main1_r{sd}'); fw = RF.fwd(sd); F = fw.F
pairs = [(s, o) for s, o in zip(F.source, F.obs) if s == src]
if post:
    b2 = best(f'main2_r{sd}'); x1 = np.array(b1['x']); d = np.array(b2['x']); mT, mS, tun = x1[:I.NE] + d[:I.NE], x1[I.NE:2 * I.NE] + d[I.NE:], x1[2 * I.NE]
else: x1 = np.array(b1['x']); mT, mS, tun = x1[:I.NE], x1[I.NE:2 * I.NE], x1[2 * I.NE]
simI = fw.simulate(mT, mS, tun, post, pairs); simV = fw.simulate(np.zeros(I.NE), np.zeros(I.NE), 0.0, post, pairs)
diag = pickle.load(open(os.path.join(HERE, '..', '..', 'data', 'rawcri_v12', 'v12_diag.pkl'), 'rb'))
NM = lambda k: k[:4].upper() + '.' + k[4:].upper()
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
n = len(pairs); nc = 4; nr = int(np.ceil(n / nc)); fig, ax = plt.subplots(nr, nc, figsize=(7.2, 1.75 * nr + 0.4), squeeze=False)
for i, p in enumerate(sorted(pairs, key=lambda q: (q[1].startswith('prp'), q[1]))):
    a = ax[i // nc, i % nc]; r = F[(F.source == p[0]) & (F.obs == p[1])].iloc[0]; ts, te = (r.ts_post, r.te_post) if post else (r.ts_pre, r.te_pre)
    g = diag.get((f'{p[0]}-{p[1]}', camp))
    u = 3600.0 if LIN else 1.0
    if g is not None: a.plot(np.asarray(g['tb']) / u, g['pb'], 'o', ms=1.2 if LIN else 1.8, color='k', label='field')
    t, dp, _, _ = simI[p]; m = (t > 0) & (dp > 1e-4); a.plot(t[m] / u, dp[m], color='#d62728', lw=1.1, label=f'INV1 r{sd}')
    t, dp, _, _ = simV[p]; m = (t > 0) & (dp > 1e-4); a.plot(t[m] / u, dp[m], color='0.55', lw=0.8, ls='--', label='v11')
    if DER:
        from dfnhm import derivfit as DF
        if g is not None and len(g['td']): a.plot(g['td'], g['d'], 'o', ms=1.8, mfc='none', mec='k', mew=0.4, label="field dp/dln t")
        for sim_, col, ls in ((simI, '#d62728', ':'), (simV, '0.55', ':')):
            t, dp, _, _ = sim_[p]; m = t > 0; tb, pb = DF.logbin(t[m], dp[m], 1.0, t[m][-1], model_grid=True); td, d = DF.bourdet(tb, pb)
            k_ = d > 1e-4; a.plot(td[k_], d[k_], color=col, lw=0.9, ls=ls, label=('INV1 deriv.' if col != '0.55' else 'v11 deriv.'))
    a.axvspan(ts / u, te / u, color='#1f77b4', alpha=0.08, lw=0); a.axvline(te / u, color='#1f77b4', lw=0.6)
    if LIN: a.set_xlim(0, None); a.set_ylim(0, None)
    else: a.set_xscale('log'); a.set_yscale('log'); a.set_xlim(1, None); a.set_ylim(1e-2, None)
    held = p[1].startswith('prp'); a.set_title(NM(p[1]) + ('  (held out)' if held else '') + (f'  r={r.r:.0f} m'), fontsize=6, color='#d62728' if held else 'k')
    a.tick_params(labelsize=5)
    if i % nc == 0: a.set_ylabel('$\\Delta$p (kPa)', fontsize=6)
    if i // nc == nr - 1 or i + nc >= n: a.set_xlabel('time (h)' if LIN else 'time (s)', fontsize=6)
for j in range(n, nr * nc): ax[j // nc, j % nc].axis('off')
ax[0, 0].legend(fontsize=4.5 if DER else 5, loc='upper left', ncol=1)
fig.suptitle(f'{camp}-stimulation constant-rate test from {NM(src)}: field vs model (realisation {sd}, display only); shaded = field fit window', fontsize=7)
fig.tight_layout(rect=(0, 0, 1, 0.97))
base = f'inv1_curves_{src}_{camp}_r{sd}' + ('_lin' if LIN else '') + ('_deriv' if DER else ''); stem = os.path.join(HERE, 'figures_out', base); k = 1
while os.path.exists(stem + '.png'): stem = os.path.join(HERE, 'figures_out', f'{base}_{k}'); k += 1
for e in ('png', 'pdf'): fig.savefig(f'{stem}.{e}', dpi=250)
print('written', stem + '.png', [ (p, F[(F.source==p[0])&(F.obs==p[1])].iloc[0].te_pre) for p in pairs][:2])
