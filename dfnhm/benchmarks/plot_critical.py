import json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
cs = json.load(open('critical_scaling.json')); xi = json.load(open('corr_length.json'))
import os
V6 = {v: json.load(open(f'../examples/out/concept_campaign/p_over_pc_{v}.json'))['bg'] for v in ['sparse', 'short', 'baseline', 'long', 'dense']}   # v6 background networks, 16 each
COL = {'sticks L=80': '#9aa5b1', 'sticks L=160': '#4a5562', 'power law a=2.3 L=80': '#f47230'}
LAB = {'sticks L=80': 'equal sticks, 80 m', 'sticks L=160': 'equal sticks, 160 m', 'power law a=2.3 L=80': 'power-law lengths (a = 2.3), 80 m'}
fig, axs = plt.subplots(1, 3, figsize=(16.5, 5.2), layout='constrained')
a = axs[0]
for k, d in cs.items():
    x = np.array(d['p']) / d['pc']
    a.plot(x, d['span'], 'o-', color=COL[k], ms=4, lw=1.8, label=f"{LAB[k]}: spanning probability")
    a.plot(x, d['P'], 's--', color=COL[k], ms=3.5, lw=1.2, alpha=0.8)
def v6marks(a, y):
    for v, xs in V6.items():
        m = np.median(xs); a.plot([min(xs), max(xs)], [y, y], color='#1f5fc9' if v == 'baseline' else '#9ecae1', lw=2.5 if v == 'baseline' else 1.5, solid_capstyle='butt')
        a.text(m, y + 0.035 * (1 if v in ('sparse', 'baseline', 'dense') else -1.6), v, ha='center', fontsize=7, color='#1f5fc9' if v == 'baseline' else '#6b8fb5')
v6marks(a, 0.45); a.plot([], [], color='#1f5fc9', lw=2.5, label='v6 networks, background (range of 16)')
a.axvline(1, color='k', ls=':', lw=1); a.set_xlim(0.3, 3.2); a.set_xlabel('p / p_c'); a.set_ylabel('probability  |  fraction of trace length in spanning cluster (dashed)')
a.set_title('a  A connectivity phase transition; power-law\n    lengths smear it out (width 0.71 vs 0.11–0.24)', loc='left', fontsize=10.5); a.legend(fontsize=7.5, loc='lower right')
a = axs[1]
for k, d in cs.items():
    p, K = np.array(d['p']), np.array(d['K']); m = (p > d['pc'] * 1.05) & (K > 0); e = (p[m] - d['pc']) / d['pc']
    a.loglog(e, K[m] / K[m].max(), 'o-', color=COL[k], ms=4, lw=1.8, label=f"{LAB[k]}: t = {d['t']:.2f}")
e = np.geomspace(0.15, 1.5, 10); a.loglog(e, 0.35 * (e / 1.5) ** 1.30 / (1.5 / 1.5) ** 1.30, color='k', ls='--', lw=1.2, label='2D theory, t = 1.30')
a.set_xlabel('(p − p_c) / p_c'); a.set_ylabel('effective network permeability (normalised)')
a.set_title('b  Network permeability grows as a power law\n    of distance to threshold (t ≈ 1.2, theory 1.3)', loc='left', fontsize=10.5); a.legend(fontsize=7.5, loc='lower right')
a = axs[2]
r = [float(k) for k in xi if k != 'nu']; m = [xi[k]['xi'] for k in xi if k != 'nu']; lo = [xi[k]['xi10'] for k in xi if k != 'nu']; hi = [xi[k]['xi90'] for k in xi if k != 'nu']
a.errorbar(r, m, yerr=[np.subtract(m, lo), np.subtract(hi, m)], fmt='o-', color='#f47230', ms=6, lw=1.8, capsize=3, label='correlation length ξ (median, 10–90%)')
for v, xs in V6.items(): a.axvspan(min(xs), max(xs), color='#1f5fc9' if v == 'baseline' else '#9ecae1', alpha=0.25 if v == 'baseline' else 0.12, lw=0)
a.text(0.99, 0.98, 'shaded: v6 networks\nsparse/short ≈ 0.5\nbaseline 0.82–1.13\nlong, dense > 1', fontsize=7.5, color='#1f5fc9', ha='right', va='top', transform=a.transAxes)
a.axvline(1, color='k', ls=':', lw=1); a.set_xlabel('p / p_c'); a.set_ylabel('ξ (m)'); a.set_ylim(0, 32)
a.set_title('c  Below threshold, connected clusters grow\n    from ~10 m (sparse/short) to the domain scale (baseline)', loc='left', fontsize=10.5); a.legend(fontsize=7.5, loc='lower right')
for a in axs:
    for s in ('top', 'right'): a.spines[s].set_visible(False)
fig.savefig('critical_scaling.png', dpi=140)
