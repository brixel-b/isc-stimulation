"""FS9 figure v3 (v1, v2: overlapping labels): (a) log T1 vs log T0 with 1:1 and Deming lines; (b) noise-corrected variance ratio R; (c) Deming slope,
each with bootstrap 95 % CI against the 95 % range of the noise null. Reads the frozen FS9 outputs only (tag fs9-results-2026-12-10).
No gain-vs-T0 plot (pre-registration). -> figures_out/fs9_fig_1.png/.pdf"""
import os, json, numpy as np, pandas as pd, hashlib
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE)
OUT = 'figures_out/fs9_fig_3'
assert not any(os.path.exists(OUT + e) for e in ('.png', '.pdf')), 'output exists: use a new filename'
man = dict(l.split()[::-1] for l in open('figures_out/MANIFEST_fs9.sha256'))
for f in ('fs9_summary.json', 'fs9_inputs_rows.csv'):
    assert hashlib.sha256(open(f'figures_out/{f}', 'rb').read()).hexdigest() == man[f], f
S = json.load(open('figures_out/fs9_summary.json')); T = pd.read_csv('figures_out/fs9_inputs_rows.csv', index_col=0)
C_INJ, C_MON, INK, INK2, NUL = '#257de0', '#f47230', '#222222', '#6b6b6b', '#d9d9d6'
plt.rcParams.update({'font.size': 7, 'font.family': 'DejaVu Sans', 'axes.linewidth': 0.7, 'axes.edgecolor': '#8a8a8a',
                     'xtick.color': INK2, 'ytick.color': INK2, 'axes.labelcolor': INK, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6})
fig = plt.figure(figsize=(7.2, 2.6)); W = 0.235
ax = [fig.add_axes([0.06, 0.15, W, W * 7.2 / 2.6]), fig.add_axes([0.45, 0.15, W, W * 7.2 / 2.6]), fig.add_axes([0.725, 0.15, W, W * 7.2 / 2.6])]
# ---- a: log T1 vs log T0 -----------------------------------------------------------------
a = ax[0]; lo, hi = -10.4, -4.2
a.plot([lo, hi], [lo, hi], color='#b0b0b0', lw=0.8, ls='--', zorder=1)
a.text(-4.45, -4.75, '1:1', color=INK2, fontsize=5.5, ha='right')
for key, c, lab in (('step2_4_pooled', INK, 'all 16'), ('step2_4_injection', C_INJ, 'injection')):
    o = S[key]; x = T.loc[o['intervals'], 'logT0']; y = T.loc[o['intervals'], 'logT1']; b = o['deming']
    xx = np.array([x.min() - 0.2, x.max() + 0.2]); a.plot(xx, y.mean() + b * (xx - x.mean()), color=c, lw=1.0, zorder=2,
                                                         label=f'Deming, {lab}: {b:.2f}')
OFF = dict(inj1p5=(-4, 2), inj1p2=(4, -6), inj2p1=(-4, 3), inj1p3=(4, -6), inj1p4=(4, -7), inj1p1=(-4, 3), prp2p1=(-4, 2),
           prp1p1=(4, 2), prp2p2=(-4, 2), prp3p2=(4, -6), prp1p3=(4, -5), inj2p2=(-4, 2), inj2p3=(4, -5), inj2p5=(4, -5), prp1p2=(4, 3), prp3p1=(4, 1))
for iv, r in T.iterrows():
    c = C_INJ if r.role == 'injection' else C_MON; m = '^' if r.at_limit else 'o'
    a.errorbar(r.logT0, r.logT1, xerr=r.se0, yerr=r.se1, fmt='none', ecolor=c, elinewidth=0.6, alpha=0.6, zorder=3)
    a.scatter(r.logT0, r.logT1, s=20, marker=m, facecolor=c if r.role == 'injection' else 'white', edgecolor=c, lw=0.9, zorder=4)
    a.annotate(iv, (r.logT0, r.logT1), xytext=OFF.get(iv, (4, -2)), textcoords='offset points', fontsize=4.3, color=INK2, ha='left' if OFF.get(iv, (4,))[0] >= 0 else 'right')
h = [plt.Line2D([], [], marker='o', ls='', mfc=C_INJ, mec=C_INJ, ms=4, label='injection (stimulated)'),
     plt.Line2D([], [], marker='o', ls='', mfc='white', mec=C_MON, ms=4, label='monitoring'),
     plt.Line2D([], [], marker='^', ls='', mfc='white', mec=INK2, ms=4, label='at upper limit (post)')]
l1 = a.legend(handles=h, fontsize=5, loc='upper left', frameon=False, handletextpad=0.2); a.add_artist(l1)
a.legend(fontsize=5, loc='lower right', frameon=False, handlelength=1.4)
a.set_xlim(lo, hi); a.set_ylim(lo, hi); a.set_box_aspect(1)
a.set_xlabel('log T$_0$ before stimulation (m$^2$/s)'); a.set_ylabel('log T$_1$ after stimulation (m$^2$/s)')
a.set_title('a  Interval transmissivity, Jan vs Mar 2017', fontsize=6.5, loc='left')
# ---- b, c: R and Deming slope against the noise null ---------------------------------------
rows = [('All (16)', 'step2_4_pooled', INK), ('  excl. limits (10)', 'step5_pooled', INK),
        ('Injection (6)', 'step2_4_injection', C_INJ), ('  excl. limits (4)', 'step5_injection', C_INJ),
        ('Monitoring (10)', 'step2_4_monitoring', C_MON), ('  excl. limits (6)', 'step5_monitoring', C_MON)]
for p, (stat, cik, q, ttl, lim) in zip(ax[1:], (('R', 'R_ci', 'R', 'b  Spread ratio R', (-0.1, 3.0)),
                                               ('deming', 'deming_ci', 'deming', 'c  Deming slope', (-0.1, 2.0)))):
    for i, (lab, key, c) in enumerate(rows):
        yv = len(rows) - 1 - i; o = S[key]; nl = o['null']
        p.barh(yv, nl[f'{q}_q975'] - nl[f'{q}_q025'], left=nl[f'{q}_q025'], height=0.55, color=NUL, lw=0, zorder=1)
        p.plot([nl[f'{q}_median']] * 2, [yv - 0.27, yv + 0.27], color='#9a9a9a', lw=0.9, zorder=2)
        c0, c1 = o[cik]; c0c = max(c0, lim[0])
        p.plot([c0c, min(c1, lim[1])], [yv, yv], color=c, lw=1.2, zorder=3)
        if c0 < lim[0]: p.annotate('', (lim[0], yv), (lim[0] + 0.12, yv), arrowprops=dict(arrowstyle='->', color=c, lw=1.0))
        filled = 'limits' not in lab
        p.scatter(o[stat], yv, s=22, color=c if filled else 'white', edgecolor=c, lw=1.0, zorder=4)
        p.text(lim[1], yv + 0.32, f'p = {nl["p_R" if q == "R" else "p_deming"]:.3f}', fontsize=4.5, color=INK2, va='center', ha='right')
    p.axvline(1, color=INK2, lw=0.7, ls='--', zorder=0)
    p.set_yticks(range(len(rows))); p.set_yticklabels([r[0] for r in rows][::-1] if stat == 'R' else [], fontsize=5.5)
    if stat == 'deming': p.tick_params(axis='y', length=0)
    p.set_xlim(*lim); p.set_ylim(-0.6, len(rows) - 0.4); p.set_box_aspect(1); p.set_title(ttl, fontsize=6.5, loc='left')
    p.set_xlabel({'R': 'R = (Var T$_1$ \u2212 \u03c3$^2$)/(Var T$_0$ \u2212 \u03c3$^2$)\n< 1: convergence', 'deming': 'slope of log T$_1$ on log T$_0$\n< 1: convergence'}[stat], fontsize=6)
for s in ('top', 'right'):
    for p in ax: p.spines[s].set_visible(False)
fig.text(0.5, -0.07, 'b, c: dot = observed, line = bootstrap 95 % CI over intervals, grey bar = 95 % range of the noise null (σ = 0.16; tick = null median), '
         'p = one-sided null p; open dots = intervals at a resolution limit excluded.\nPre-stated reading (all 16): no convergence. Injection only: convergence with 6; with 4, slope misses the null criterion.', ha='center', fontsize=5.3, color=INK2)
for e in ('.png', '.pdf'): fig.savefig(OUT + e, dpi=300, bbox_inches='tight')
print('written', OUT)
