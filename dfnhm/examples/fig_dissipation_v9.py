"""Figures for the dissipation-weighted upscaling (4 Dec 2026), B1 permeameter flow along x, held-out v9, targeted zones.
(1) dissipation_explained: (a) share-weighted change R(t) along the path C(t) = C0^(1-t) C1^t for 8 realisations; R_N = area under the curve;
    (b) R_N vs first-order prediction R_lin, targeted and control, x and y; (c) length vs dissipation share of the changed fractures;
    (d) eta = R_N / R_lin. (2) dissipation_maps: 4 realisations (low to high eta): dissipation share per segment before and after
    stimulation (log scale) and the change in log share; changed segments outlined."""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]
import os, sys, json, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); src = open(os.path.join(HERE, 'dissipation_upscaling_v9.py')).read().split('rows = []')[0]; sys.argv = ['x']; exec(src)
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import LogNorm, TwoSlopeNorm
FIG = str(_ROOT / 'figures_out'); INK2, BLUE, ORANGE = '#6b6b6b', '#257de0', '#f47230'
plt.rcParams.update({'font.size': 7.5, 'font.family': 'DejaVu Sans', 'axes.linewidth': 0.6, 'axes.edgecolor': INK2, 'xtick.color': INK2, 'ytick.color': INK2})
D = pd.read_csv(f'{OUT}/dissipation_upscaling_v9.csv')
def fields(sd, place='real'):
    S = SS.setup(sd); dl, _ = SS.v8_solve(S); net = S['model'].net; m = S['model']
    b0, _ = SS.insitu(S, S['bz']); b1, _ = SS.insitu(S, SS.v8_apply(S, dl, place, upto='HS1'))
    C0 = b0 ** 3 / (12 * m.fluid.mu) / np.maximum(net.seg_len, LFLOOR); C1 = b1 ** 3 / (12 * m.fluid.mu) / np.maximum(net.seg_len, LFLOOR)
    x = net.nodes[:, 0]; o = np.asarray(net.outer_nodes); lo, hi = o[x[o] < 1e-6], o[x[o] > SS.L - 1e-6]; dn = np.r_[lo, hi]; dv = np.r_[np.ones(len(lo)), np.zeros(len(hi))]
    return S, net, C0, C1, dn, dv
def share(net, C, dn, dv): dp = solve(net, C, dn, dv); E = C * dp ** 2; return E / E.sum(), E.sum()
def tidy(a):
    for s in ('top', 'right'): a.spines[s].set_visible(False)
    a.grid(True, lw=0.4, color='#e6e6e6'); a.set_axisbelow(True)
# ---------- figure 1
PATH_SEEDS = [40, 35, 33, 38, 27, 30, 45, 29]; ts = np.linspace(0, 1, 21); curves = {}; MAPS = {}
for sd in PATH_SEEDS:
    S, net, C0, C1, dn, dv = fields(sd); dlc = np.log10(C1 / C0); R = []
    for t in ts:
        w, _ = share(net, C0 ** (1 - t) * C1 ** t, dn, dv); R.append(np.sum(w * dlc))
    curves[sd] = np.array(R)
    if sd in (40, 35, 33, 38): MAPS[sd] = (S, net, C0, C1, dn, dv)
    print('path', sd, flush=True)
fig, ax = plt.subplots(1, 4, figsize=(7.48, 2.4), constrained_layout=True, gridspec_kw=dict(width_ratios=[1.25, 1, 0.8, 0.8]))
a = ax[0]; cm = plt.cm.viridis(np.linspace(0, 0.9, len(PATH_SEEDS)))
for (sd, R), c in zip(curves.items(), cm):
    a.plot(ts, R, c=c, lw=1.1); a.plot(0, R[0], 'o', c=c, ms=3)
a.set(xlabel='path from pre (t = 0) to post (t = 1)', ylabel='Σ w(t) Δlog C  (= d log K / dt)'); tidy(a)
a.set_title('dot (t = 0): first-order prediction R_lin;\narea under curve: actual change R_N', fontsize=6, color=INK2, loc='left')
a = ax[1]
for key, c, mk in (('targeted', BLUE, 'o'), ('control', ORANGE, '^')):
    G = D[D.set == key]; a.scatter(G.R_lin, G.R_N, s=10, c=c, marker=mk, alpha=0.7, lw=0, label=key)
xx = np.linspace(0, 0.8, 10); a.plot(xx, xx, c='0.5', lw=0.7); a.plot(xx, 1.5 * xx, c='0.5', lw=0.7, ls='--')
a.text(0.55, 0.52, '1:1', fontsize=6, color=INK2); a.text(0.42, 0.66, '× 1.5', fontsize=6, color=INK2)
a.set(xlim=(0, 0.8), ylim=(0, 1.05), xlabel='first-order prediction R_lin (log)', ylabel='actual change R_N = Δlog K (log)'); a.legend(fontsize=6, frameon=False, loc='lower right'); tidy(a)
a = ax[2]; xs = np.arange(2); wdt = 0.36
for i, (key, c) in enumerate((('targeted', BLUE), ('control', ORANGE))):
    G = D[D.set == key]; a.bar(xs + (i - 0.5) * wdt, [100 * G.len_share_changed.median(), 100 * G.diss_share_changed_pre.median()], wdt, color=c, alpha=0.85, label=key)
a.set_xticks(xs); a.set_xticklabels(['length', 'dissipation'], fontsize=6.5); a.set_ylabel('share held by changed fractures (%)'); tidy(a)
a = ax[3]
for i, (key, c) in enumerate((('targeted', BLUE), ('control', ORANGE))):
    e = D[D.set == key].eta.dropna(); e = e[(e > 0) & (e < 5)]; a.boxplot([e], positions=[i], widths=0.5, showfliers=False, patch_artist=True, boxprops=dict(facecolor=c, alpha=0.35, lw=0.6), medianprops=dict(color=c, lw=1.5))
    a.scatter(np.full(len(e), i) + np.random.default_rng(1).uniform(-0.12, 0.12, len(e)), e, s=6, c=c, lw=0, alpha=0.7)
a.axhline(1, c='0.5', lw=0.7); a.set_xticks([0, 1]); a.set_xticklabels(['targeted', 'control']); a.set_ylabel('η = R_N / R_lin'); tidy(a)
for a_, l_ in zip(ax, 'abcd'): a_.annotate(l_ + '.', xy=(0, 1), xycoords='axes fraction', xytext=(-22, 4), textcoords='offset points', fontweight='bold', fontsize=9)
for e in ('png', 'pdf'): fig.savefig(f'{FIG}/dissipation_explained.{e}', dpi=300, bbox_inches='tight', pad_inches=0.03)
plt.close(fig)
# ---------- figure 2
def segs(net, m): return np.stack([net.nodes[net.seg_i[m]], net.nodes[net.seg_j[m]]], axis=1)
order = [40, 35, 33, 38]; eta_x = D[(D.set == 'targeted') & (D.dir == 'x')].set_index('seed').eta
fig, ax = plt.subplots(4, 3, figsize=(7.48, 9.6), gridspec_kw=dict(wspace=0.04, hspace=0.12))
nW = LogNorm(1e-6, 1e-1); cmW = plt.get_cmap('inferno_r'); nD = TwoSlopeNorm(0, -2, 2); cmD = plt.get_cmap('RdBu_r')
for row, sd in enumerate(order):
    S, net, C0, C1, dn, dv = MAPS[sd]; w0, _ = share(net, C0, dn, dv); w1, _ = share(net, C1, dn, dv); ch = np.abs(np.log10(C1 / C0)) > 0.01; bh = S['bh']
    W = np.array([net.nodes[net.wells[k]] for k in SS.IVS]); cen = W.mean(0); half = 24
    for col, a in enumerate(ax[row]):
        m = ~bh
        if col < 2:
            v = np.maximum((w0 if col == 0 else w1)[m], 1e-12); k = np.argsort(v)
            a.add_collection(LineCollection(segs(net, m)[k], array=v[k], cmap=cmW, norm=nW, lw=0.3 + 1.8 * np.clip((np.log10(v[k]) + 6) / 5, 0, 1)))
        else:
            d = np.log10(np.maximum(w1, 1e-14) / np.maximum(w0, 1e-14))[m]; sig = (w0[m] > 1e-5) | (w1[m] > 1e-5); k = np.argsort(np.abs(d) * sig)
            a.add_collection(LineCollection(segs(net, m)[k], array=np.where(sig[k], d[k], 0), cmap=cmD, norm=nD, lw=np.where(sig[k], 1.1, 0.25)))
        a.add_collection(LineCollection(segs(net, ch & m), colors='#16a34a', lw=0.5, alpha=0.9, zorder=3) if col == 1 else LineCollection(segs(net, bh), colors='k', lw=0.6))
        a.add_collection(LineCollection(segs(net, bh), colors='k', lw=0.6))
        a.set_xlim(cen[0] - half, cen[0] + half); a.set_ylim(cen[1] - half, cen[1] + half); a.set_aspect('equal'); a.set_xticks([]); a.set_yticks([])
        for s in a.spines.values(): s.set_color('#bbbbbb')
        if row == 0: a.set_title(['dissipation share, pre', 'dissipation share, post (green: opened)', 'change in share, log(post/pre)'][col], fontsize=7.5)
    dd = D[(D.set == 'targeted') & (D.dir == 'x') & (D.seed == sd)].iloc[0]
    ax[row, 0].text(-0.06, 0.5, f'realisation {sd}\nΔlog K {dd.R_N:+.2f}\nR_lin {dd.R_lin:+.2f}\nη {dd.eta:.2f}', transform=ax[row, 0].transAxes, ha='right', va='center', fontsize=7)
ax[3, 0].plot([0, 0], [0, 0]); sb = ax[3, 0]; x0, y0 = sb.get_xlim()[0] + 2, sb.get_ylim()[0] + 2; sb.plot([x0, x0 + 10], [y0, y0], c='k', lw=1.2); sb.text(x0 + 5, y0 + 1, '10 m', ha='center', fontsize=6.5)
c1 = fig.add_axes([0.16, 0.075, 0.45, 0.009]); fig.colorbar(plt.cm.ScalarMappable(norm=nW, cmap=cmW), cax=c1, orientation='horizontal').set_label('share of total energy dissipation (flow along x)', fontsize=7)
c2 = fig.add_axes([0.66, 0.075, 0.22, 0.009]); fig.colorbar(plt.cm.ScalarMappable(norm=nD, cmap=cmD), cax=c2, orientation='horizontal').set_label('log(share post / share pre)', fontsize=7)
for e in ('png', 'pdf'): fig.savefig(f'{FIG}/dissipation_maps.{e}', dpi=300, bbox_inches='tight', pad_inches=0.03)
print('done')
