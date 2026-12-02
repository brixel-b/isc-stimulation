"""Figure: correlation dimension D2 of the v6 site DFNs (corr_dim.py outputs)."""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]  # project root
import json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 7.5, "axes.linewidth": 0.6, "axes.edgecolor": "#5a5a5a", "axes.spines.top": False, "axes.spines.right": False})
VARS = ['sparse', 'short', 'baseline', 'long', 'dense']; D = {v: json.load(open(f'out/concept_campaign/corr_dim/{v}.json')) for v in VARS}
SETS = [('generated_bg', 'background only', '#9a9a9a'), ('generated_dz', 'fault damage zones only', '#d98c1f'),
        ('generated', 'generated DFN (all)', '#222222'), ('flow_network', 'flow network (isolated removed)', '#1f5fc9'), ('traces', 'flow-network traces', '#7fb2ea')]
r = np.array(D['baseline']['r']); fit = (r >= 2) & (r <= 16)
fig, ax = plt.subplots(1, 3, figsize=(7.4, 2.5), gridspec_kw=dict(wspace=0.45, width_ratios=[1, 1, 1.15]))
for k, lab, c in SETS:
    C = np.array(D['baseline']['C'][k]); m = np.exp(np.log(C).mean(0))
    ax[0].loglog(r, m, c=c, lw=1.2, label=lab)
    lr, lc = np.log10(r), np.log10(C); sl = np.diff(lc, axis=1) / np.diff(lr); rm = np.sqrt(r[1:] * r[:-1])
    ax[1].semilogx(rm, np.median(sl, 0), c=c, lw=1.2)
ax[0].loglog(r, 3e-4 * r**2, c='#bbbbbb', lw=0.6, ls=':'); ax[0].text(20, 3e-4 * 20**2 * 1.4, 'slope 2', fontsize=6.3, color='#999999')
for a in ax[:2]: a.axvspan(2, 16, color='#f3f3f3', lw=0, zorder=0)
ax[0].set(xlabel='r (m)', ylabel='correlation integral C(r)'); ax[0].set_title('a. baseline network', loc='left', fontsize=8)
ax[1].axhline(2, c='#bbbbbb', lw=0.6, ls=':'); ax[1].set(xlabel='r (m)', ylabel='local slope d log C / d log r', ylim=(1.0, 2.3))
ax[1].set_title('b. local slope (fit range shaded)', loc='left', fontsize=8)
a = ax[2]
for j, (k, lab, c) in enumerate(SETS):
    for i, v in enumerate(VARS):
        m, lo, hi = D[v][f'D2_{k}']; y = i + (j - 2) * 0.13
        a.plot([lo, hi], [y, y], c=c, lw=1); a.plot(m, y, 'o', c=c, ms=3.2)
a.axvline(2, c='#bbbbbb', lw=0.6, ls=':'); a.set_yticks(range(len(VARS))); a.set_yticklabels(VARS); a.invert_yaxis()
a.set(xlabel='D$_2$ (2–16 m; median, 10–90%)', xlim=(1.5, 2.08)); a.set_title('c. all network types (16 each)', loc='left', fontsize=8)
fig.legend(*ax[0].get_legend_handles_labels(), loc='upper center', bbox_to_anchor=(0.5, -0.03), ncol=5, frameon=False, fontsize=6.5)
fig.savefig(str(_ROOT / "figures_out") + '/corr_dim_v6.png', dpi=250, bbox_inches='tight'); fig.savefig(str(_ROOT / "figures_out") + '/corr_dim_v6.pdf', bbox_inches='tight')
