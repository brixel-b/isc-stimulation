"""Pair rho with bootstrap intervals for all models (7 Dec 2026; data figures_out/bootstrap_rho_all.json, pre-registered rev 348)."""
import json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size': 7, 'font.family': 'DejaVu Sans', 'axes.linewidth': 0.8, 'axes.edgecolor': '#8a8a8a'})
B = json.load(open('/home/claude/audited/figures_out/bootstrap_rho_all.json')); M = list(B)
EDGE = {'v6', 'v7', 'v8a', 'v9', 'v10', 'v9-U(a)', 'v9-U(b)'}; C = {True: '#1f77b4', False: '#d62728'}
fig, (a, b) = plt.subplots(1, 2, figsize=(180 / 25.4, 70 / 25.4), sharey=True); fig.subplots_adjust(left=0.1, right=0.98, top=0.86, bottom=0.2, wspace=0.08)
y = np.arange(len(M))[::-1]
for yi, m in zip(y, M):
    e = m in EDGE; r = B[m]; lo, md, hi = r['rho_5_50_95']
    a.plot([lo, hi], [yi, yi], c=C[e], lw=1.4, solid_capstyle='round'); a.plot(r['rho'], yi, 'o', ms=4.5, mfc=C[e], mec='white', mew=0.5, zorder=3)
    a.text(1.17, yi, f"n = {r['n_pairs']}", va='center', ha='right', fontsize=5.8, color='0.4')
    if m != 'v9':
        lo, md, hi = r['diff_vs_v9_5_50_95']; sig = hi < 0 or lo > 0
        b.plot([lo, hi], [yi, yi], c=C[e], lw=1.4, solid_capstyle='round'); b.plot(md, yi, 'o', ms=4.5, mfc=C[e] if sig else 'white', mec=C[e], mew=0.9, zorder=3)
        b.text(0.95, yi, f"{r['P_better_than_v9']:.2f}", va='center', ha='right', fontsize=5.8, color='0.4')
    else: b.text(0, yi, 'reference', va='center', ha='center', fontsize=6, color='0.4')
for ax in (a, b): ax.axvline(0, c='0.75', lw=0.6, zorder=0); [s.set_visible(False) for s in (ax.spines['top'], ax.spines['right'])]
a.set_yticks(y); a.set_yticklabels(M); a.set_xlim(-0.75, 1.18); b.set_xlim(-1.4, 1.0)
a.axhline(y[6] - 0.5, c='0.8', lw=0.6, ls=':'); b.axhline(y[6] - 0.5, c='0.8', lw=0.6, ls=':')
a.text(-0.73, y[6] - 0.5 + 0.15, 'edge BC', fontsize=5.8, color=C[True], va='bottom'); a.text(-0.73, y[6] - 0.5 - 0.15, 'tunnel BC', fontsize=5.8, color=C[False], va='top')
a.set_xlabel('pair ρ, model vs field (own pairs)'); b.set_xlabel('ρ(model) − ρ(v9) on the pairs common to both')
a.set_title('a.  pair pattern with 90 % bootstrap interval', loc='left', fontsize=7.5); b.set_title('b.  difference from v9 (filled: interval excludes 0)', loc='left', fontsize=7.5)
b.text(0.95, y[0] + 0.8, 'P(> v9)', ha='right', fontsize=5.8, color='0.4')
fig.text(0.1, 0.015, 'Held-out realisations 27–50; 2000 resamples of pairs and realisations. The 15–16 pairs common with v9 exclude the INJ1.1 pairs (v9 gives no D there).', fontsize=5.6, color='0.35')
for e in ('png', 'pdf'): fig.savefig(f'/home/claude/audited/figures_out/rho_intervals_all.{e}', dpi=300)
