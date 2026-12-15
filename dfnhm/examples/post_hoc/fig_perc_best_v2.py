"""v2: interval labels fixed (INJ1-1 style), shorter titles, footnote moved. DESCRIPTIVE figures (15 Dec 2026): critical path (backbone joining the 10 injection intervals) and invasion percolation from INJ1-1
and INJ2-4, pre-stimulation and after the full sequence (variants A and B), best network (36) of M-B and v15. Input out/perc_best_v2/*.npz.
Writes figures_out/perc_best_critpath.png and perc_best_ip.png (assert not existing)."""
import os, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
EX = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); F1 = os.path.join(EX, 'figures_out', 'perc_best_critpath_v2.png'); F2 = os.path.join(EX, 'figures_out', 'perc_best_ip_v2.png')
assert not os.path.exists(F1) and not os.path.exists(F2)
plt.rcParams.update({'font.size': 8, 'axes.edgecolor': '#8a8a8a', 'axes.linewidth': 0.7, 'axes.titleweight': 'bold', 'axes.titlesize': 8.5})
LAB = {'mb': 'M-B', 'v15': 'v15'}; COL = {'mb': '#8e44ad', 'v15': '#2a6fdb'}
ST = {'pre': 'pre-stimulation', 'A': 'after sequence, variant A', 'B': 'after sequence, variant B'}
SC = {'pre': '#333333', 'A': '#d95f02', 'B': '#1b9e77'}
D = {m: np.load(os.path.join(EX, 'out', 'perc_best_v2', f'{m}.npz'), allow_pickle=True) for m in LAB}
NM = lambda s: s[:-2].upper() + s[-2] .replace('p', '') + '-' + s[-1]
norm = matplotlib.colors.Normalize(-11, -5); cmap = plt.cm.Greys
def base(ax, d, st):
    seg, lt = d['seg'], d[f'{st}|logT']; iv = np.array([p for nme, p in zip(d['wells_names'], d['wells_xy']) if nme.startswith('inj')])
    c = 0.5 * (iv.min(0) + iv.max(0)); W = 19; mid = seg.mean(1)
    win = (np.abs(mid[:, 0] - c[0]) <= W + 2) & (mid[:, 1] >= c[1] - W - 2) & (mid[:, 1] <= c[1] + W + 14) & ~d['bh']
    ax.add_collection(LineCollection(seg[win & ~d['tun']], colors=cmap(0.15 + 0.45 * norm(np.clip(lt[win & ~d['tun']], -11, -5))), lw=0.45))
    ax.add_collection(LineCollection(seg[win & d['tun']], colors='#777777', lw=2.2))
    for nme, p in zip(d['wells_names'], d['wells_xy']):
        inj = nme.startswith('inj'); ax.scatter(*p, s=16 if inj else 9, facecolor='white' if inj else '#bbbbbb', edgecolor='black', lw=0.7, zorder=6)
        if nme in ('inj1p1', 'inj2p4', 'prp1p1', 'inj1p5', 'inj2p1'): ax.text(p[0] + 0.6, p[1] + 0.4, NM(nme), fontsize=5.8, zorder=7)
    ax.set_xlim(c[0] - W, c[0] + W); ax.set_ylim(c[1] - W, c[1] + W + 12); ax.set_aspect('equal'); ax.set_xticks([]); ax.set_yticks([]); return win
# ---- figure 1: critical path
fig, axs = plt.subplots(2, 3, figsize=(12.5, 10.6))
for i, m in enumerate(LAB):
    d = D[m]; seg = d['seg']; B0 = set(d['pre|backbone'].tolist())
    for j, st in enumerate(ST):
        ax = axs[i, j]; win = base(ax, d, st); bk = d[f'{st}|backbone']; same = np.array([k in B0 for k in bk], bool)
        if st != 'pre':
            op = win & d[f'{st}|opened']; ax.add_collection(LineCollection(seg[op], colors='#f4a3a3', lw=3.2, zorder=2))
        ax.add_collection(LineCollection(seg[bk[same]], colors=COL[m], lw=1.7, zorder=3))
        if st != 'pre': ax.add_collection(LineCollection(seg[bk[~same]], colors='#d95f02', lw=1.9, zorder=4))
        bn = int(d[f'{st}|bottleneck']); p = seg[bn].mean(0); ax.scatter(*p, marker='*', s=110, color='#ffd700', edgecolor='black', lw=0.6, zorder=8)
        ov = len(set(bk.tolist()) & B0) / len(B0)
        ax.set_title(f"{'abcdef'[3 * i + j]}  {LAB[m]} network {int(d['seed'])}: {ST[st]}\nT*(injection intervals) 10^{float(d[f'{st}|Tstar_inj']):.2f} m²/s"
                     + (f";  {100 * ov:.0f} % of pre backbone kept" if st != 'pre' else ''), loc='left', color=COL[m])
    axs[i, 0].plot([axs[i, 0].get_xlim()[0] + 2, axs[i, 0].get_xlim()[0] + 12], [axs[i, 0].get_ylim()[0] + 2] * 2, color='black', lw=2)
    axs[i, 0].text(axs[i, 0].get_xlim()[0] + 7, axs[i, 0].get_ylim()[0] + 3, '10 m', ha='center', fontsize=7)
h = [Line2D([], [], color='#8e44ad', lw=1.7, label='critical backbone (in pre backbone; M-B purple, v15 blue)'), Line2D([], [], color='#d95f02', lw=1.9, label='backbone segment new after stimulation'),
     Line2D([], [], color='#f4a3a3', lw=3.2, label='segments opened by the prescribed stimulation'), Line2D([], [], marker='*', ls='', ms=10, mfc='#ffd700', mec='black', label='bottleneck (weakest backbone segment = T*)'),
     Line2D([], [], color='#777777', lw=2.2, label='tunnel (drained)'), Line2D([], [], marker='o', ls='', mfc='white', mec='black', label='injection interval'), Line2D([], [], marker='o', ls='', ms=4, mfc='#bbbbbb', mec='black', label='monitoring interval')]
fig.legend(handles=h, loc='lower center', ncol=4, frameon=False, fontsize=7.5, bbox_to_anchor=(0.5, 0.005))
fig.suptitle('Critical-path analysis, best networks: max–min paths joining the 10 injection intervals, before and after the stimulation sequence', x=0.01, ha='left', fontweight='bold', fontsize=10.5)
fig.text(0.01, 0.95, 'Background fractures shaded by log T (light = low). Kinematic (prescribed) increments, field-equivalent units. T* over all 17 intervals is degenerate (10^-11.5, one sealed segment isolating PRP1-1) and is not shown. Descriptive, post hoc.', fontsize=7.2, color='#444444')
fig.subplots_adjust(left=0.01, right=0.99, top=0.9, bottom=0.08, wspace=0.03, hspace=0.14); fig.savefig(F1, dpi=200); plt.close(fig)
# ---- figure 2: invasion percolation
fig = plt.figure(figsize=(15, 9.6)); gs = fig.add_gridspec(2, 4, width_ratios=[1, 1, 1, 0.9], wspace=0.05, hspace=0.16)
nor = matplotlib.colors.Normalize(0, 1); cm2 = plt.cm.plasma_r
for i, m in enumerate(LAB):
    d = D[m]; seg = d['seg']
    for j, st in enumerate(ST):
        ax = fig.add_subplot(gs[i, j]); base(ax, d, st)
        for src, ls in (('inj1p1', '-'), ('inj2p4', '-')):
            sq = d[f'{st}|ip_{src}_seg']; o = np.linspace(0, 1, len(sq)); ax.add_collection(LineCollection(seg[sq], colors=cm2(nor(o)), lw=1.6, zorder=4))
            k = int(np.argmin(d[f'{st}|ip_{src}_T'])); p = seg[sq[k]].mean(0); ax.scatter(*p, marker='*', s=100, color='#ffd700', edgecolor='black', lw=0.6, zorder=8)
        for src in ('inj1p1', 'inj2p4'):
            p = d['wells_xy'][list(d['wells_names']).index(src)]; ax.add_patch(plt.Circle(p, 25, fill=False, ls=':', lw=0.7, color='#555555'))
        ax.set_title(f"{'abcdefgh'[4 * i + j]}  {LAB[m]} network {int(d['seed'])}: {ST[st]}\nT*_IP(25 m): INJ1-1 10^{float(d[f'{st}|ip_inj1p1_Tstar']):.2f}, INJ2-4 10^{float(d[f'{st}|ip_inj2p4_Tstar']):.2f}", loc='left', color=COL[m], fontsize=8)
    ax = fig.add_subplot(gs[i, 3])
    for src, ls in (('inj1p1', '-'), ('inj2p4', '--')):
        for st in ST:
            T, r = d[f'{st}|ip_{src}_T'], d[f'{st}|ip_{src}_r']; ax.plot(r, np.minimum.accumulate(T), ls=ls, color=SC[st], lw=1.3, label=f"{NM(src)} {st}")
    ax.axvline(25, color='#999999', lw=0.6, ls=':'); ax.set_xlabel('invaded radius r (m)'); ax.set_ylabel('lowest log T invaded so far (m²/s)'); ax.set_xlim(0, 26)
    for s in ('top', 'right'): ax.spines[s].set_visible(False)
    ax.set_title(f"{'dh'[i]}  {LAB[m]}: invasion curves", loc='left', color=COL[m]); ax.legend(fontsize=6.3, frameon=False, ncol=2, loc='lower left')
sm = plt.cm.ScalarMappable(norm=nor, cmap=cm2); cax = fig.add_axes([0.25, 0.045, 0.2, 0.012]); cb = fig.colorbar(sm, cax=cax, orientation='horizontal'); cb.set_label('invasion order (0 = first, 1 = reaches 25 m)'); cb.outline.set_visible(False)
fig.text(0.5, 0.02, 'Star = invaded segment with the lowest T (sets T*_IP); dotted circles = 25 m radius. Invasion: highest-T neighbour first, from the interval node, until 25 m.\nTunnel-independent metric (Phase 3 primary metric C = median over the 10 intervals of T*_IP(25 m)). Descriptive, post hoc.', fontsize=7.2, color='#444444', va='center')
fig.suptitle('Invasion percolation from INJ1-1 (HS2) and INJ2-4, best networks, before and after the stimulation sequence', x=0.01, ha='left', fontweight='bold', fontsize=10.5)
fig.subplots_adjust(left=0.01, right=0.99, top=0.91, bottom=0.1); fig.savefig(F2, dpi=200); print('saved', F1, F2)
