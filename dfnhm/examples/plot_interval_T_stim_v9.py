"""Pre/post-stimulation interval transmissivity and permeability of the six stimulated intervals: pulse tests vs DFN (fixed conditioning)."""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]  # project root
import glob, re, pickle, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
BLK, BLU, GRY, INK, INK2 = '#1a1a1a', '#257de0', '0.6', '#222222', '#6b6b6b'
plt.rcParams.update({'font.size': 8, 'font.family': 'DejaVu Sans', 'axes.linewidth': 0.6, 'axes.edgecolor': INK2, 'xtick.color': INK2, 'ytick.color': INK2,
                     'axes.labelcolor': INK, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6, 'legend.frameon': False})
A = pd.read_csv(str(_ROOT / "data") + '/aperture_all_intervals.csv', index_col=0)
HS = [('HS2', 'inj1p1'), ('HS4', 'inj1p4'), ('HS5', 'inj1p3'), ('HS3', 'inj1p2'), ('HS8', 'inj1p5'), ('HS1', 'inj2p1')]   # stimulation order
iv = [k for _, k in HS]; lab = [f"{h} · {k[:4].upper()}.{k[4:].upper()}" for h, k in HS]
T0f, T1f = ((A.loc[iv, c] - A.loc[iv, 'dk']).values for c in ('logk0', 'logk1')); se0, se1, dk = A.loc[iv, 'se0'].values, A.loc[iv, 'se1'].values, A.loc[iv, 'dk'].values
def model(mode, tag):
    P = [pickle.load(open(f, 'rb')) for f in sorted(glob.glob(f'out/concept_campaign/site{tag}_parts/{mode}_[0-9]*.pkl'))]
    g = lambda d, k: np.log10(d[k]) if k in d else np.nan
    pre = np.array([[g(p['ivT0'], k) for k in iv] for p in P]); post = np.array([[g(p['snaps']['HS1']['ivT'], k) for k in iv] for p in P]); print(mode, 'realisations without a crossing fracture per interval:', dict(zip(iv, np.isnan(pre).sum(0))))
    return pre, post, len(P)
(preR, postR, nR), (preN, postN, nN) = model('patch', __import__('os').environ.get('V9TAG', '_v9_test')), model('patch_mis', __import__('os').environ.get('V9C1TAG', '_v9_testC1'))
assert np.all(np.abs(preR - T0f)[np.isfinite(preR)] < 0.01) and np.all(np.abs(preN - T0f)[np.isfinite(preN)] < 0.01), 'pre-stimulation conditioning check failed'
x = np.arange(len(iv)); fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.7), gridspec_kw=dict(wspace=0.42))
def stat(a):
    m, lo, hi = np.nanmedian(a, 0), np.nanpercentile(a, 10, 0), np.nanpercentile(a, 90, 0); return m, m - lo, hi - m
for a, off, ylab in ((ax[0], 0 * dk, 'log T (m²/s)'), (ax[1], dk, 'log k (m²)')):
    a.errorbar(x - 0.2, T0f + off, yerr=se0, fmt='o', mfc='white', mec=BLK, ecolor=BLK, ms=4, capsize=1.5, elinewidth=0.6, mew=0.8, label='pulse test, pre (= model pre)')
    a.errorbar(x - 0.07, T1f + off, yerr=se1, fmt='o', color=BLK, ms=4, capsize=1.5, elinewidth=0.6, label='pulse test, post')
    for xx, (pre, post), c, mk, nm in ((0.07, (preR, postR), BLU, 's', f'DFN post, targeted zones (n={nR})'), (0.2, (preN, postN), GRY, 'D', f'DFN post, control: other fault zone (n={nN})')):
        m, lo, hi = stat(post + off); a.errorbar(x + xx, m, yerr=[lo, hi], fmt=mk, color=c, ms=3.5, capsize=1.5, elinewidth=0.6, label=nm)
    for i in x: a.plot([i - 0.2, i - 0.07], [T0f[i] + off[i], T1f[i] + off[i]], color='0.8', lw=0.6, zorder=0)
    a.set_xticks(x); a.set_xticklabels(lab, fontsize=6, rotation=45, ha="right", rotation_mode="anchor"); a.set_ylabel(ylab)
    for s in ('top', 'right'): a.spines[s].set_visible(False)
c = ax[2]; c.axhline(0, color='0.85', lw=0.6)
c.errorbar(x - 0.15, T1f - T0f, yerr=np.hypot(se0, se1), fmt='o', color=BLK, ms=4, capsize=1.5, elinewidth=0.6)
for xx, post, cc, mk in ((0, postR, BLU, 's'), (0.15, postN, GRY, 'D')):
    m, lo, hi = stat(post - T0f); c.errorbar(x + xx, m, yerr=[lo, hi], fmt=mk, color=cc, ms=3.5, capsize=1.5, elinewidth=0.6)
c.set_xticks(x); c.set_xticklabels(lab, fontsize=6, rotation=45, ha="right", rotation_mode="anchor"); c.set_ylabel('Δ log T = Δ log k')
for s in ('top', 'right'): c.spines[s].set_visible(False)
for a, t in zip(ax, 'abc'): a.text(-0.3, 1.02, t + '.', transform=a.transAxes, fontweight='bold', fontsize=9)
h, l = ax[0].get_legend_handles_labels(); fig.legend(h, l, loc='lower center', ncol=2, fontsize=6.5, bbox_to_anchor=(0.5, -0.3))
for e in ('png', 'pdf'): fig.savefig(str(_ROOT / "figures_out") + f'/interval_T_prepost_v9.{e}', dpi=300, bbox_inches='tight')
print('field dlogT', np.round(T1f - T0f, 2), '\nDFN real median', np.round(np.nanmedian(postR - T0f, 0), 2), '\nDFN rot median ', np.round(np.nanmedian(postN - T0f, 0), 2))
