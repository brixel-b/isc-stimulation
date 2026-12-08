"""INV1: prior vs (linearised Gaussian) posterior for selected parameters. Descriptive.
Prior N(0, 1) on log10 multipliers (stage 1) and log10 changes (stage 2). Posterior per realisation N(x_best, sd) from (J^T J)^-1 at the
lowest-cost start; ensemble = equal-weight mixture over the G1-passing realisations. Dashed: the same mixture with sd x 3 (model error
about 0.3 rather than the 0.1 floor used, see c4). -> figures_out/inv1_prior_posterior[_k].png/.pdf"""
import os, json, glob, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, 'out', 'inv1_field'); FIG = os.path.join(HERE, 'figures_out')
used = json.load(open(os.path.join(FIG, 'inv1_field_summary.json')))['G1']['used']
best = lambda pre: min((json.load(open(f)) for f in glob.glob(os.path.join(OUT, pre + '_*.json'))), key=lambda r: r['cost'])
B1 = {s: best(f'main1_r{s}') for s in used}; B2 = {s: best(f'main2_r{s}') for s in used}
N1, N2 = B1[used[0]]['names'] if 'names' in B1[used[0]] else None, B2[used[0]]['names']
if N1 is None:
    import sys; sys.path.insert(0, HERE); import inv1_core as I; N1 = I.NAMES1
SEL = [(1, 'logT_S3.1', 'stage 1: T multiplier, S3.1 core'), (1, 'logT_interval', 'stage 1: T multiplier, intervals'), (1, 'logS_S1.1', 'stage 1: S multiplier, S1.1 core'),
       (1, 'logT_S1.2', 'stage 1: T multiplier, S1.2 (blind spot)'), (2, 'dlogT_S3.1', 'stage 2: $\\Delta$log T, S3.1 core'), (2, 'dlogT_interval', 'stage 2: $\\Delta$log T, intervals'),
       (2, 'dlogT_dmg_S3', 'stage 2: $\\Delta$log T, S3 damage zone'), (2, 'dlogS_S3.1', 'stage 2: $\\Delta$log S, S3.1 core')]
x = np.linspace(-3.2, 3.2, 801); g = lambda m, s: np.exp(-0.5 * ((x - m) / s) ** 2) / (s * np.sqrt(2 * np.pi))
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'axes.edgecolor': '#8a8a8a', 'axes.linewidth': 0.7})
fig, ax = plt.subplots(2, 4, figsize=(7.4, 3.9), gridspec_kw=dict(hspace=0.55, wspace=0.12))
cm = plt.get_cmap('tab10'); stats = {}
for a, (st, nm, title) in zip(ax.flat, SEL):
    B, N = (B1, N1) if st == 1 else (B2, N2); j = list(N).index(nm)
    a.fill_between(x, g(0, 1), color='0.88', lw=0, label='prior N(0, 1)')
    mix = np.zeros_like(x); mix3 = np.zeros_like(x)
    for i, s in enumerate(used):
        m, sd = B[s]['x'][j], max(B[s]['sd'][j], 0.02); a.plot(x, g(m, sd) / len(used), color=cm(i), lw=0.6, alpha=0.8)
        mix += g(m, sd) / len(used); mix3 += g(m, 3 * sd) / len(used)
    a.plot(x, mix, color='k', lw=1.1, label='posterior, ensemble'); a.plot(x, mix3, color='k', lw=0.8, ls='--', label='same, sd $\\times$3')
    a.axvline(0, color='0.75', lw=0.5); a.set_xlim(-3.2, 3.2); a.set_ylim(0, None); a.set_yticks([]); a.tick_params(labelsize=5.5)
    a.set_title(title, fontsize=5.8, loc='left'); a.set_xlabel('log10 multiplier' if st == 1 else 'log10 change', fontsize=5.8)
    sds = np.array([B[s]['sd'][j] for s in used]); xs = np.array([B[s]['x'][j] for s in used])
    stats[nm] = dict(median=float(np.median(xs)), median_sd=float(np.median(sds)), shrink=float(1 - np.median(sds)))
    a.text(0.03, 0.95, f'median sd {np.median(sds):.2f}', transform=a.transAxes, fontsize=5, va='top')
h, l = ax[0, 0].get_legend_handles_labels(); fig.legend(h, l, fontsize=5.5, loc='upper center', ncol=3, frameon=False, bbox_to_anchor=(0.5, 1.02))
fig.text(0.5, -0.02, f'Thin coloured: linearised posterior of each of the {len(used)} G1-passing realisations (scaled 1/{len(used)}), lowest-cost start. '
         'Linearised Gaussian, data-error floor 0.1; dashed = sd inflated $\\times$3 for the ~0.3 model error found in c4.', fontsize=5, ha='center')
stem = os.path.join(FIG, 'inv1_prior_posterior'); k = 1
while os.path.exists(stem + '.png'): stem = os.path.join(FIG, f'inv1_prior_posterior_{k}'); k += 1
for e in ('png', 'pdf'): fig.savefig(f'{stem}.{e}', dpi=250, bbox_inches='tight')
json.dump(stats, open(stem + '.json', 'w'), indent=1); print('written', stem); print(json.dumps(stats, indent=0))
