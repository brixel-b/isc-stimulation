"""INV1: pre vs post per interval pair (cross-hole test), field vs model, for one realisation (display/preview).
  python fig_inv1_pairs_prepost.py SEED STAGE2_DIR -> figures_out/inv1_pairs_prepost_r{SEED}[_k].png/.pdf
Field: Theis T, S, D (protocol v1.3) pre and post. Model: the same Theis fit on simulated curves, stage-1 best start (pre) and stage 1 + best
stage-2 start (post). Grey: no-change reference (stage-1 state run with the post rates and windows)."""
import os, sys, json, glob, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import run_inv1_field as RF
sd, S2 = int(sys.argv[1]), sys.argv[2]
b1 = min((json.load(open(f)) for f in glob.glob(os.path.join(HERE, 'out', 'inv1_field', f'main1_r{sd}_*.json'))), key=lambda r: r['cost'])
b2 = min((json.load(open(f)) for f in glob.glob(os.path.join(S2, f'main2_r{sd}_*.json'))), key=lambda r: r['cost'])
f0n = RF.model_feats(sd, 'post2', np.zeros(18), np.array(b1['x']))
F = pd.read_csv(os.path.join(HERE, '..', '..', 'data', 'cri_paired_D_v12.csv')); F = F[np.isfinite(F.T0) & np.isfinite(F.T1)]
NM = lambda k: k[:4].upper() + '.' + k[4:].upper()
g = lambda d, q: d[q] if (d is not None and d.get(q) is not None and np.isfinite(d[q])) else np.nan
rows = []
for r in F.itertuples():
    k = f'{r.source}>{r.obs}'; a, b, c = b1['features'].get(k), b2['features'].get(k), f0n[(r.source, r.obs)]
    rows.append(dict(lab=f'{NM(r.source)} > {NM(r.obs)}', held=r.obs.startswith('prp'),
                     fT0=np.log10(r.T0), fT1=np.log10(r.T1), fS0=np.log10(r.S0), fS1=np.log10(r.S1), mT0=g(a, 'logT'), mT1=g(b, 'logT'), mS0=g(a, 'logS'), mS1=g(b, 'logS'),
                     nT1=c['logT'], nS1=c['logS']))
D = pd.DataFrame(rows); D['fD0'], D['fD1'] = D.fT0 - D.fS0, D.fT1 - D.fS1; D['mD0'], D['mD1'] = D.mT0 - D.mS0, D.mT1 - D.mS1; D['nD1'] = D.nT1 - D.nS1
D = D.sort_values(['held', 'lab']).reset_index(drop=True)
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fig = plt.figure(figsize=(7.2, 5.2)); gs = fig.add_gridspec(1, 5, width_ratios=[1, 1, 1, 0.32, 1.25], wspace=0.12)
y = np.arange(len(D)); off = 0.18
for j, (q, nm) in enumerate((('T', 'log T_app (m$^2$/s)'), ('S', 'log S_app'), ('D', 'log D (m$^2$/s)'))):
    a = fig.add_subplot(gs[0, j])
    for i, r in D.iterrows():
        a.annotate('', (r[f'f{q}1'], i - off), (r[f'f{q}0'], i - off), arrowprops=dict(arrowstyle='->', color='k', lw=0.9, shrinkA=0, shrinkB=0))
        a.plot(r[f'f{q}0'], i - off, 'o', mfc='w', mec='k', ms=3)
        if np.isfinite(r[f'm{q}0']) and np.isfinite(r[f'm{q}1']):
            a.annotate('', (r[f'm{q}1'], i + off), (r[f'm{q}0'], i + off), arrowprops=dict(arrowstyle='->', color='#d62728', lw=0.9, shrinkA=0, shrinkB=0))
            a.plot(r[f'm{q}0'], i + off, 'o', mfc='w', mec='#d62728', ms=3)
        if np.isfinite(r[f'n{q}1']): a.plot(r[f'n{q}1'], i + off, '|', color='0.55', ms=6, mew=1.2)
    a.set_yticks(y); a.set_yticklabels(D.lab if j == 0 else [], fontsize=5)
    for t, h in zip(a.get_yticklabels(), D.held): t.set_color('#d62728' if h else 'k')
    a.axhspan(D.held.values.argmax() - 0.5, len(D) - 0.5, color='#d62728', alpha=0.05, lw=0) if D.held.any() else None
    a.invert_yaxis(); a.set_xlabel(nm, fontsize=6); a.tick_params(labelsize=5.5); a.set_title('abc'[j] + f'  {q}: pre $\\rightarrow$ post', fontsize=7, loc='left')
a = fig.add_subplot(gs[0, 4]); fd, md, nd = D.fD1 - D.fD0, D.mD1 - D.mD0, D.nD1 - D.mD0
a.plot(fd, nd, '|', color='0.55', ms=6, mew=1.2, label='no change (rates/windows only)')
a.plot(fd[~D.held], md[~D.held], 'o', color='k', ms=3.5, label='INV1, fitted pairs'); a.plot(fd[D.held], md[D.held], 's', mfc='none', mec='#d62728', ms=4.5, label='INV1, held-out PRP pairs')
lim = [min(fd.min(), np.nanmin(md), np.nanmin(nd)) - 0.1, max(fd.max(), np.nanmax(md), np.nanmax(nd)) + 0.1]; a.plot(lim, lim, color='#1f77b4', lw=0.7)
a.axhline(0, color='0.85', lw=0.6, zorder=0); a.axvline(0, color='0.85', lw=0.6, zorder=0); a.set_xlim(lim); a.set_ylim(lim); a.set_aspect('equal')
a.set_xlabel('field $\\Delta$log D', fontsize=6); a.set_ylabel('model $\\Delta$log D', fontsize=6, labelpad=1); a.tick_params(labelsize=5.5); a.legend(fontsize=4.8, loc='upper left')
a.set_title('d  change in log D per pair', fontsize=7, loc='left')
fig.text(0.5, 0.955, f'Pre vs post stimulation per interval pair: field (black) vs INV1 (red), realisation {sd}, PRELIMINARY (stage 2 capped at 30 evaluations); '
         'grey tick = model with no stimulation change; red labels / shading = held-out PRP pairs', fontsize=5.3, ha='center')
stem = os.path.join(HERE, 'figures_out', f'inv1_pairs_prepost_r{sd}'); k = 1
while os.path.exists(stem + '.png'): stem = os.path.join(HERE, 'figures_out', f'inv1_pairs_prepost_r{sd}_{k}'); k += 1
for e in ('png', 'pdf'): fig.savefig(f'{stem}.{e}', dpi=250, bbox_inches='tight')
print('written', stem + '.png')
