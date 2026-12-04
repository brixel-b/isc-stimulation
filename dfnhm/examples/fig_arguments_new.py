"""New supporting figures for the argument document (4 Dec 2026):
args_reach: cumulative distance of each stimulation's catalogue events to its injection interval (3D), with the v9 opening profile
            w(d) = 1 for d <= 1.5 m, exp(-(d - 1.5)/5) beyond, and R50 = 5.0 m / R10 = 13.0 m.
args_distributions: dlog T, dlog D, dlog S_app per interval pair, field (23 usable) vs v9 targeted (127) and control (133), with means and medians.
args_pairs: per-pair field value vs v9 (median, 16-84 % and 5-95 % of realisations), pairs fitted in >= 5 realisations, dlog S_app and dlog D."""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]
import sys, glob, re, pickle, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
OUT = 'out/concept_campaign'; FIG = str(_ROOT / 'figures_out'); INK, INK2, BLUE, ORANGE = '#222222', '#6b6b6b', '#257de0', '#f47230'
plt.rcParams.update({'font.size': 8, 'font.family': 'DejaVu Sans', 'axes.linewidth': 0.6, 'axes.edgecolor': INK2, 'xtick.color': INK2, 'ytick.color': INK2})
def tidy(a):
    for s in ('top', 'right'): a.spines[s].set_visible(False)
    a.grid(True, lw=0.4, color='#e6e6e6'); a.set_axisbelow(True)
# ---- reach
cat = pd.read_csv(sys.argv[1]); IC = pd.read_csv(_ROOT / 'data' / 'ISC_interval_coordinates.csv').set_index('interval')
INJ = dict(HS2='INJ1.P1', HS4='INJ1.P4', HS5='INJ1.P3', HS3='INJ1.P2', HS8='INJ1.P5', HS1='INJ2.P1')
def dseg(P, a, b):
    ab = b - a; t = np.clip((P - a) @ ab / (ab @ ab), 0, 1); return np.linalg.norm(P - (a + t[:, None] * ab), axis=1)
fig, ax = plt.subplots(figsize=(5.2, 3.2), constrained_layout=True); cols = plt.cm.viridis(np.linspace(0, 0.9, 6))
for (h, iv), c in zip(INJ.items(), cols):
    r = IC.loc[iv]; P = cat[cat.exp == h][['sx', 'sy', 'sz']].values.astype(float)
    d = np.sort(dseg(P, r[['x_top', 'y_top', 'z_top']].values.astype(float), r[['x_bot', 'y_bot', 'z_bot']].values.astype(float)))
    ax.step(d, np.arange(1, len(d) + 1) / len(d), where='post', c=c, lw=1.2, label=f'{h} ({iv}), n = {len(d)}')
dd = np.linspace(0, 20, 200); w = np.where(dd <= 1.5, 1.0, np.exp(-(dd - 1.5) / 5.0))
ax.plot(dd, w, c='#c58a1a', lw=2.0, ls='--', label='v9 opening profile w(d) (fraction of the interval gain)')
for R_, t_ in ((5.0, 'R50 = 5 m'), (13.0, 'R10 = 13 m')): ax.axvline(R_, c='#c58a1a', lw=0.7, ls=':'); ax.text(R_ + 0.2, 0.03, t_, fontsize=6.5, color='#9a6a10')
ax.set(xlim=(0, 20), ylim=(0, 1.02), xlabel='3D distance of event to the injection interval (m)', ylabel='cumulative fraction of events  /  w(d)'); tidy(ax)
ax.legend(fontsize=6, loc='upper left', bbox_to_anchor=(1.01, 1.0), frameon=False)
for e in ('png', 'pdf'): fig.savefig(f'{FIG}/args_reach.{e}', dpi=300, bbox_inches='tight', pad_inches=0.03)
plt.close(fig)
# ---- data
FU = pd.read_csv(f'{OUT}/pattern_field_pairs.csv')
def mvals(tag, mode):
    rows = []
    for f in glob.glob(f'{OUT}/site{tag}_parts/{mode}_[0-9]*.pkl'):
        s = int(re.findall(r'_(\d+)\.pkl', f)[0]); R = pickle.load(open(f, 'rb'))
        for _, l in FU.iterrows():
            a, b = R['links0'].get((l.source, l.obs)), R['snaps']['HS1']['links'].get((l.source, l.obs))
            if a is None or b is None or not (a[0] and b[0]) or not np.all(np.isfinite([a[1], b[1], a[2], b[2]])) or min(a[1], b[1], a[2], b[2]) <= 0: continue
            rows.append(dict(seed=s, source=l.source, obs=l.obs, dS=np.log10(b[2] / a[2]), dD=np.log10(b[1] / a[1]), dT=np.log10(b[1] * b[2] / (a[1] * a[2]))))
    return pd.DataFrame(rows)
MT, MC = mvals('_v9_test', 'patch'), mvals('_v9_testC1', 'patch_mis'); print('n model values', len(MT), len(MC))
# ---- distributions
fig, ax = plt.subplots(1, 3, figsize=(7.48, 2.9), constrained_layout=True)
for a, (y, nm) in zip(ax, (('dT', 'Δlog T'), ('dD', 'Δlog D'), ('dS', 'Δlog S_app'))):
    data = [FU[y].values, MT[y].values, MC[y].values]; cs = [INK, BLUE, ORANGE]
    vp = a.violinplot(data, positions=[0, 1, 2], showextrema=False, widths=0.8)
    for b_, c in zip(vp['bodies'], cs): b_.set_facecolor(c); b_.set_alpha(0.18); b_.set_edgecolor('none')
    rng = np.random.default_rng(3)
    for i, (v, c) in enumerate(zip(data, cs)):
        a.scatter(i + rng.uniform(-0.12, 0.12, len(v)), v, s=6 if i else 14, c=c, alpha=0.45 if i else 0.9, lw=0, zorder=3)
        a.plot([i - 0.3, i + 0.3], [np.mean(v)] * 2, c=c, lw=2.0, zorder=4); a.plot([i - 0.3, i + 0.3], [np.median(v)] * 2, c=c, lw=1.0, ls=':', zorder=4)
    a.axhline(0, c='0.5', lw=0.6); a.set_xticks([0, 1, 2]); a.set_xticklabels([f'{n_}\n{np.mean(v):+.2f} ({np.median(v):+.2f})' for n_, v in zip(['field (23)', 'targeted (127)', 'control (133)'], data)], fontsize=6)
    a.set_title(nm, fontsize=8, loc='left'); tidy(a)
ax[0].set_ylabel('change per interval pair (log), after HS1')
fig.text(0.5, -0.03, 'thick line: mean; dotted: median; under each group: mean (median)', ha='center', fontsize=6.5, color=INK2)
for e in ('png', 'pdf'): fig.savefig(f'{FIG}/args_distributions.{e}', dpi=300, bbox_inches='tight', pad_inches=0.03)
plt.close(fig)
# ---- per-pair
fig, ax = plt.subplots(1, 2, figsize=(7.0, 3.3), constrained_layout=True)
for a, (y, nm) in zip(ax, (('dS', 'Δlog S_app'), ('dD', 'Δlog D'))):
    for M, c, off in ((MT, BLUE, -0.012), (MC, ORANGE, 0.012)):
        for (s_, o_), g in M.groupby(['source', 'obs']):
            if len(g) < 5: continue
            fv = float(FU[(FU.source == s_) & (FU.obs == o_)][y].iloc[0]); q = np.percentile(g[y], [5, 16, 50, 84, 95])
            a.plot([fv + off] * 2, [q[0], q[4]], c=c, lw=0.6, alpha=0.6); a.plot([fv + off] * 2, [q[1], q[3]], c=c, lw=2.0, alpha=0.8)
            a.scatter(fv + off, q[2], s=16, c=c, edgecolor='white', lw=0.4, zorder=3)
    lo, hi = -1.2, 1.4; a.plot([lo, hi], [lo, hi], c='0.6', lw=0.7); a.set(xlim=(lo, hi), ylim=(lo, hi), xlabel=f'field {nm}', ylabel=f'v9 {nm} (median, 16–84 %, 5–95 %)')
    a.axhline(0, c='0.85', lw=0.5); a.axvline(0, c='0.85', lw=0.5); a.set_title(nm, fontsize=8, loc='left'); tidy(a)
ax[0].scatter([], [], c=BLUE, s=16, label='targeted zones'); ax[0].scatter([], [], c=ORANGE, s=16, label='control: other fault zone'); ax[0].legend(fontsize=6.5, frameon=False, loc='upper left')
for e in ('png', 'pdf'): fig.savefig(f'{FIG}/args_pairs.{e}', dpi=300, bbox_inches='tight', pad_inches=0.03)
print('ok')
