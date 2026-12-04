"""Pre-registered 4 Dec 09:30: interval pairs less connected after stimulation (log D/D0 < -0.16 and smaller dp at the last common time).
Plots pre vs post (after HS1) synthetic cross-hole curves (dp and log-derivative) for the one case found and two contrasting cases
(faster, D up, but weaker response). Held-out v9 targeted zones."""
import os, pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]
import pickle, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
LINLOG = os.environ.get('LINLOG') == '1'
INK, INK2, BLUE, GREY = '#222222', '#6b6b6b', '#257de0', '#9a9a9a'
plt.rcParams.update({'font.size': 8, 'font.family': 'DejaVu Sans', 'axes.linewidth': 0.6, 'axes.edgecolor': INK2, 'xtick.color': INK2, 'ytick.color': INK2})
D = pd.read_csv('out/concept_campaign/v9_less_connected.csv'); T = D[D.set == 'targeted']
cases = [(40, 'inj1p4', 'prp1p3'), (30, 'inj2p4', 'prp3p2'), (33, 'inj2p4', 'prp3p2')]
def deriv(t, p):
    m = (t > 0) & (p > 0); lt, lp = np.log(t[m]), p[m]; return t[m][1:-1], (lp[2:] - lp[:-2]) / (lt[2:] - lt[:-2])
fig, ax = plt.subplots(1, 3, figsize=(7.48, 2.9), constrained_layout=True)
for a, (sd, src, obs), l in zip(ax, cases, 'abc'):
    R = pickle.load(open(f'out/concept_campaign/site_v9_test_parts/patch_{sd}.pkl', 'rb')); r = T[(T.seed == sd) & (T.src == src) & (T.obs == obs)].iloc[0]
    for ph, c, nm in (('pre', GREY, 'pre-stimulation'), ('HS1', BLUE, 'after HS1')):
        t, o = R['curves'][ph][src]; t = np.asarray(t); p = np.asarray(o[obs]) / 1e3
        (a.semilogx if LINLOG else a.loglog)(t[t > 0], p[t > 0], c=c, lw=1.4, label=f'{nm}, Δp')
        td, dd = deriv(t, p); (a.semilogx if LINLOG else a.loglog)(td[dd > 0], dd[dd > 0], c=c, lw=0.9, ls='--', label=f'{nm}, dΔp/dln t')
    a.axvline(r.t_end, c='0.75', lw=0.6, ls=':')
    a.set_title(f'realisation {sd}: {src.upper()} → {obs.upper()}', fontsize=7.5, loc='left', color=INK)
    a.text(*((0.03, 0.97) if LINLOG else (0.30, 0.04)), f'log(D/D₀) {r.dlogD:+.2f}\nΔp at {r.t_end/3600:.1f} h: {r.dp_post/r.dp_pre:.0%} of pre', transform=a.transAxes, va='top' if LINLOG else 'bottom', fontsize=6.5, color=INK)
    a.set_xlabel('time (s)'); a.grid(True, lw=0.4, color='#e6e6e6', which='major'); a.set_axisbelow(True)
    for s in ('top', 'right'): a.spines[s].set_visible(False)
    a.annotate(l + '.', xy=(0, 1), xycoords='axes fraction', xytext=(-26, 6), textcoords='offset points', fontweight='bold', fontsize=9)
ax[0].set_ylabel('Δp at monitoring interval (kPa)'); h, lb = ax[0].get_legend_handles_labels(); fig.legend(h, lb, loc='outside lower center', ncol=4, fontsize=6.5, frameon=False)
for e in ('png', 'pdf'): fig.savefig(str(_ROOT / 'figures_out') + f'/v9_less_connected{"_linlog" if LINLOG else ""}.{e}', dpi=300, bbox_inches='tight', pad_inches=0.03)
