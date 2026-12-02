import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]  # project root
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, analyse_v4 as A
BLK, BLU, GRY, INK, INK2, ORG = '#1a1a1a', '#257de0', '0.6', '#222222', '#6b6b6b', '#d95f02'
plt.rcParams.update({'font.size': 8, 'font.family': 'DejaVu Sans', 'axes.linewidth': 0.6, 'axes.edgecolor': INK2, 'xtick.color': INK2, 'ytick.color': INK2, 'axes.labelcolor': INK, 'legend.frameon': False})
seeds = list(range(3, 19))
R = [('events', '_v6', 'events', BLU), ('rotated', '_v6', 'events_rot', GRY), ('A: events +\naseismic host', '_v6_A', 'events_host', ORG), ('A rotated', '_v6_A', 'events_host_rot', '#f2b27a'), ('B: pressure\nonly', '_v6_B', 'pressure', '#8c6bb1')]
fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.5), gridspec_kw=dict(wspace=0.45))
for j, (nm, tag, mode, col) in enumerate(R):
    X = A.load(tag, mode); s = [x for x in seeds if x in X]
    for q, (i, f) in enumerate(((1, A.fD), (2, None))):
        v = np.nanmean(A.arr(X, s, 'HS1', i), 1); ax[q].boxplot(v[np.isfinite(v)], positions=[j], widths=0.55, patch_artist=True, showfliers=False, boxprops=dict(facecolor=col, color=col, alpha=0.8), medianprops=dict(color=BLK), whiskerprops=dict(color=col), capprops=dict(color=col))
    sl = [A.slope(X, x) for x in s]; sl = np.array(sl)[np.isfinite(sl)]
    ax[2].boxplot(sl, positions=[j], widths=0.55, patch_artist=True, showfliers=False, boxprops=dict(facecolor=col, color=col, alpha=0.8), medianprops=dict(color=BLK), whiskerprops=dict(color=col), capprops=dict(color=col))
for q, fv, lab in ((0, A.fD.mean(), 'Δlog D (field links)'), (1, np.mean(A.fS) if hasattr(A, 'fS') else -0.16, 'Δlog S_app'), (2, -0.38, 'slope log(D/D₀) vs log D₀')):
    ax[q].axhline(fv, color=BLK, ls='--', lw=0.8); ax[q].axhline(0, color='0.85', lw=0.6); ax[q].set_ylabel(lab); ax[q].set_xticks(range(len(R))); ax[q].set_xticklabels([r[0] for r in R], fontsize=5.5, rotation=45, ha='right', rotation_mode='anchor')
    for s_ in ('top', 'right'): ax[q].spines[s_].set_visible(False)
ax[0].text(4.4, A.fD.mean(), 'field', fontsize=6, va='bottom', ha='right', color=INK2)
for q, t in zip(ax, 'abc'): q.text(-0.3, 1.04, t + '.', transform=q.transAxes, fontweight='bold', fontsize=9)
for e in ('png', 'pdf'): fig.savefig(str(_ROOT / "figures_out") + f'/dfn_rules_v6.{e}', dpi=300, bbox_inches='tight')
