"""Figures (4 Dec 2026): radial (Thiem, Sanchez-Vila 1997/1999) vs linear (B1 permeameter, de Dreuzy 2012) equivalent permeability.
(1) radial_vs_linear: (a) dlogK_rad(R) median and 16-84 % band, targeted and control, linear R_N as dashed lines;
    (b) per source interval (targeted), with the interval dlogT the calibration targets (ticks); (c) dissipation share of the
    changed segments vs R, pre and post, and their length share, linear values as lines; (d) eta vs R.
(2) radial_vs_linear_maps: realisations 40, 35, 33, 38: dissipation share pre and log(post/pre) for linear flow along x and for
    radial flow from INJ1.P3 to a 20 m circle."""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]
import os, sys, pickle, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); src = open(os.path.join(HERE, 'dissipation_upscaling_v9.py')).read().split('rows = []')[0]; sys.argv = ['x']; exec(src)
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import LogNorm, TwoSlopeNorm
FIG = str(_ROOT / 'figures_out'); INK2, BLUE, ORANGE = '#6b6b6b', '#257de0', '#f47230'
plt.rcParams.update({'font.size': 7.5, 'font.family': 'DejaVu Sans', 'axes.linewidth': 0.6, 'axes.edgecolor': INK2, 'xtick.color': INK2, 'ytick.color': INK2})
R_ = pd.read_csv(f'{OUT}/radial_upscaling_v9.csv'); L_ = pd.read_csv(f'{OUT}/dissipation_upscaling_v9.csv'); MP = pickle.load(open(f'{OUT}/radial_maps_v9.pkl', 'rb'))
LAB = dict(inj1p1='INJ1.P1', inj1p2='INJ1.P2', inj1p3='INJ1.P3', inj1p4='INJ1.P4', inj1p5='INJ1.P5', inj2p1='INJ2.P1')
def tidy(a):
    for s in ('top', 'right'): a.spines[s].set_visible(False)
    a.grid(True, lw=0.4, color='#e6e6e6'); a.set_axisbelow(True)
def fields(sd, place='real'):
    S = SS.setup(sd); dl, _ = SS.v8_solve(S); net = S['model'].net; m = S['model']
    b0, _ = SS.insitu(S, S['bz']); b1, _ = SS.insitu(S, SS.v8_apply(S, dl, place, upto='HS1'))
    C0 = b0 ** 3 / (12 * m.fluid.mu) / np.maximum(net.seg_len, LFLOOR); C1 = b1 ** 3 / (12 * m.fluid.mu) / np.maximum(net.seg_len, LFLOOR)
    x = net.nodes[:, 0]; o = np.asarray(net.outer_nodes); lo, hi = o[x[o] < 1e-6], o[x[o] > SS.L - 1e-6]
    return S, dl, net, C0, C1, np.r_[lo, hi], np.r_[np.ones(len(lo)), np.zeros(len(hi))]
def share(net, C, dn, dv): dp = solve(net, C, dn, dv); E = C * dp ** 2; return E / E.sum()
MAPS = {sd: fields(sd) for sd in (40, 35, 33, 38)}
S40, dl40 = MAPS[40][0], MAPS[40][1]; t0 = SS.interval_T(S40, S40['bz']); t1 = SS.interval_T(S40, SS.v8_apply(S40, dl40, 'real', upto='HS1'))
IVDT = {k: float(np.log10(t1[k] / t0[k])) for k in SS.INJ.values()}
# ---------- figure 1
q = lambda g, c: (g.groupby('R')[c].median(), g.groupby('R')[c].quantile(.16), g.groupby('R')[c].quantile(.84))
lin = {k: L_[L_.set == k] for k in ('targeted', 'control')}
fig, ax = plt.subplots(1, 4, figsize=(7.48, 2.5), constrained_layout=True)
a = ax[0]
for key, c in (('targeted', BLUE), ('control', ORANGE)):
    m, lo, hi = q(R_[R_.set == key], 'dlogK_rad'); a.fill_between(m.index, lo, hi, color=c, alpha=0.15, lw=0); a.plot(m.index, m, 'o-', c=c, ms=3, lw=1.2, label=f'radial, {key}')
    a.axhline(lin[key].R_N.median(), c=c, ls='--', lw=1)
a.set(xlabel='radius of the head-0 circle R (m)', ylabel='Δlog K_eq (post / pre)', xlim=(0, 34)); a.legend(fontsize=6, frameon=False, loc='upper right'); tidy(a)
a.set_title('dashed: linear (permeameter) Δlog K', fontsize=6, color=INK2, loc='left')
a = ax[1]; G = R_[R_.set == 'targeted']; cm = plt.cm.viridis(np.linspace(0, 0.9, 6))
for (k, g), c in zip(G.groupby('src'), cm):
    m = g.groupby('R').dlogK_rad.median(); a.plot(m.index, m, '-', c=c, lw=1.1, label=LAB[k]); a.plot(-1.2, IVDT[k], '<', c=c, ms=4, clip_on=False)
a.set(xlabel='R (m)', ylabel='Δlog K_eq,rad, targeted (median)', xlim=(-1.5, 31), ylim=(-0.75, 2.8)); a.legend(fontsize=5.5, frameon=False, ncol=3, loc='lower center', handlelength=1.2, columnspacing=0.8)
a.set_title('◂ calibrated interval Δlog T', fontsize=6, color=INK2, loc='left'); tidy(a)
a = ax[2]
for key, c in (('targeted', BLUE), ('control', ORANGE)):
    g = R_[R_.set == key].groupby('R'); a.plot(g.diss_changed_pre.median() * 100, 'o-', c=c, ms=3, lw=1.1, label=f'{key}, pre')
    a.plot(g.len_changed.median() * 100, 's:', c=c, ms=2.5, lw=0.9, label=f'{key}, length')
    a.axhline(100 * lin[key].diss_share_changed_pre.median(), c=c, ls='--', lw=0.9)
a.set(xlabel='R (m)', ylabel='share held by changed fractures (%)', ylim=(0, 100)); a.legend(fontsize=5.5, frameon=False, loc='upper right')
a.set_title('dashed: linear dissipation share', fontsize=6, color=INK2, loc='left'); tidy(a)
a = ax[3]
for key, c in (('targeted', BLUE), ('control', ORANGE)):
    g = R_[(R_.set == key) & R_.eta.between(0, 10)]; m, lo, hi = q(g, 'eta'); a.fill_between(m.index, lo, hi, color=c, alpha=0.15, lw=0); a.plot(m.index, m, 'o-', c=c, ms=3, lw=1.1)
    a.axhline(lin[key].eta.median(), c=c, ls='--', lw=0.9)
a.axhline(1, c='0.5', lw=0.7); a.set(xlabel='R (m)', ylabel='η = Δlog K / R_lin', ylim=(0.5, 3.5)); tidy(a)
for a_, l_ in zip(ax, 'abcd'): a_.annotate(l_ + '.', xy=(0, 1), xycoords='axes fraction', xytext=(-22, 4), textcoords='offset points', fontweight='bold', fontsize=9)
for e in ('png', 'pdf'): fig.savefig(f'{FIG}/radial_vs_linear.{e}', dpi=300, bbox_inches='tight', pad_inches=0.03)
plt.close(fig)
# ---------- figure 2
def segs(net, m): return np.stack([net.nodes[net.seg_i[m]], net.nodes[net.seg_j[m]]], axis=1)
fig, ax = plt.subplots(4, 5, figsize=(7.48, 7.4), gridspec_kw=dict(wspace=0.04, hspace=0.22, width_ratios=[1, 1, 1, 1, 0.62]))
BINS = [(0, 2, 'r < 2 m'), (2, 10, '2–10 m'), (10, 99, '> 10 m')]; BC = ['#3b0f70', '#de4968', '#fcd17a']
nW = LogNorm(1e-6, 1e-1); cmW = plt.get_cmap('inferno_r'); nD = TwoSlopeNorm(0, -2, 2); cmD = plt.get_cmap('RdBu_r')
TIT = ['linear (x)\nshare, pre', 'linear (x)\nlog(post/pre)', 'radial (INJ1.P3, R 20 m)\nshare, pre', 'radial\nlog(post/pre)']
for row, sd in enumerate((40, 35, 33, 38)):
    S, dl, net, C0, C1, dn, dv = MAPS[sd]; bh = S['bh']; ch = np.abs(np.log10(C1 / C0)) > 0.01; m = ~bh
    lw0, lw1 = share(net, C0, dn, dv), share(net, C1, dn, dv); rad = MP.get((sd, 'targeted'))
    c0 = net.nodes[net.wells['inj1p3']]; W = np.array([net.nodes[net.wells[k]] for k in SS.IVS]); cen = W.mean(0); half = 24
    for col, a in enumerate(ax[row][:4]):
        pair = (lw0, lw1) if col < 2 else ((rad['w0'], rad['w1']) if rad else None)
        if pair is None:
            a.text(0.5, 0.5, 'INJ1.P3 not connected to\nthe circle in this realisation\n(2D isolated cluster)', transform=a.transAxes, ha='center', va='center', fontsize=6.5, color=INK2, zorder=6, bbox=dict(fc='white', ec='none', alpha=0.9))
        elif col % 2 == 0:
            v = np.maximum(pair[0][m], 1e-12); k = np.argsort(v)
            a.add_collection(LineCollection(segs(net, m)[k], array=v[k], cmap=cmW, norm=nW, lw=0.3 + 1.8 * np.clip((np.log10(v[k]) + 6) / 5, 0, 1)))
        else:
            w0, w1 = pair; d = np.log10(np.maximum(w1, 1e-14) / np.maximum(w0, 1e-14))[m]; sig = (w0[m] > 1e-5) | (w1[m] > 1e-5); k = np.argsort(np.abs(d) * sig)
            a.add_collection(LineCollection(segs(net, m)[k], array=np.where(sig[k], d[k], 0), cmap=cmD, norm=nD, lw=np.where(sig[k], 1.1, 0.25)))
            a.add_collection(LineCollection(segs(net, ch & m), colors='#16a34a', lw=0.45, alpha=0.9, zorder=3))
        a.add_collection(LineCollection(segs(net, bh), colors='k', lw=0.6))
        if col >= 2:
            a.add_patch(plt.Circle(c0, 20, fill=False, ec='0.35', lw=0.7, ls='--')); a.plot(*c0, '*', c='#16a34a', ms=7, mec='k', mew=0.4, zorder=5)
        a.set_xlim(cen[0] - half, cen[0] + half); a.set_ylim(cen[1] - half, cen[1] + half); a.set_aspect('equal'); a.set_xticks([]); a.set_yticks([])
        for s in a.spines.values(): s.set_color('#bbbbbb')
        if row == 0: a.set_title(TIT[col], fontsize=6.8)
    mid = 0.5 * (net.nodes[net.seg_i] + net.nodes[net.seg_j]); rr_ = np.hypot(*(mid - c0).T)
    if rad:
        for col in (2, 3):
            ia = ax[row, col].inset_axes([0.0, 0.0, 0.38, 0.38]); mi = m & (rr_ < 4.5)
            if col == 2:
                v = np.maximum(rad['w0'][mi], 1e-12); k = np.argsort(v)
                ia.add_collection(LineCollection(segs(net, mi)[k], array=v[k], cmap=cmW, norm=nW, lw=0.6 + 2.4 * np.clip((np.log10(v[k]) + 6) / 5, 0, 1)))
            else:
                w0, w1 = rad['w0'], rad['w1']; d = np.log10(np.maximum(w1, 1e-14) / np.maximum(w0, 1e-14))[mi]; sig = (w0[mi] > 1e-5) | (w1[mi] > 1e-5); k = np.argsort(np.abs(d) * sig)
                ia.add_collection(LineCollection(segs(net, mi)[k], array=np.where(sig[k], d[k], 0), cmap=cmD, norm=nD, lw=np.where(sig[k], 2.0, 0.4)))
            ia.add_collection(LineCollection(segs(net, bh & (rr_ < 4.5)), colors='0.4', lw=0.7, linestyles=':')); ia.plot(*c0, '*', c='#16a34a', ms=5, mec='k', mew=0.3)
            ia.set_xlim(c0[0] - 3, c0[0] + 3); ia.set_ylim(c0[1] - 3, c0[1] + 3); ia.set_aspect('equal'); ia.set_xticks([]); ia.set_yticks([]); ia.patch.set_facecolor('white')
            for sp_ in ia.spines.values(): sp_.set_color('0.3'); sp_.set_lw(0.6)
            if row == 0 and col == 2: ia.text(0.5, 1.02, '±3 m', transform=ia.transAxes, ha='center', va='bottom', fontsize=5.5)
    a = ax[row, 4]; cols = [('lin\npre', lw0), ('lin\npost', lw1)] + ([('rad\npre', rad['w0']), ('rad\npost', rad['w1'])] if rad else [])
    for x_, (lab_, w_) in enumerate(cols):
        bot = 0
        for (lo_, hi_, _), cc in zip(BINS, BC):
            v_ = 100 * w_[(rr_ >= lo_) & (rr_ < hi_)].sum(); a.bar(x_, v_, 0.7, bottom=bot, color=cc, lw=0); bot += v_
    a.set_xticks(range(len(cols))); a.set_xticklabels([c_[0] for c_ in cols], fontsize=5.5); a.set_xlim(-0.6, 3.6); a.set_ylim(0, 100)
    a.yaxis.tick_right(); a.tick_params(labelsize=5.5); [a.spines[s_].set_visible(False) for s_ in ('top', 'left')]
    if row == 0: a.set_title('share of dissipation\nby distance from INJ1.P3', fontsize=6.3)
    if row == 0: a.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=cc) for cc in BC], labels=[b_[2] for b_ in BINS], fontsize=5, frameon=False, loc='upper left', bbox_to_anchor=(-0.05, -0.12), ncol=1) if False else None
    dl_ = L_[(L_.set == 'targeted') & (L_.dir == 'x') & (L_.seed == sd)].iloc[0]; rr = R_[(R_.set == 'targeted') & (R_.seed == sd) & (R_.src == 'inj1p3') & (R_.R == 20)]
    txt = f'realisation {sd}\nlinear Δlog K {dl_.R_N:+.2f}\n' + (f'radial Δlog K {rr.dlogK_rad.iloc[0]:+.2f}' if len(rr) else 'radial: n/a')
    ax[row, 0].text(-0.06, 0.5, txt, transform=ax[row, 0].transAxes, ha='right', va='center', fontsize=6.5)
sb = ax[3, 0]; x0, y0 = sb.get_xlim()[0] + 2, sb.get_ylim()[0] + 2; sb.plot([x0, x0 + 10], [y0, y0], c='k', lw=1.2); sb.text(x0 + 5, y0 + 1, '10 m', ha='center', fontsize=6.5)
c1 = fig.add_axes([0.16, 0.085, 0.36, 0.009])
ax[3, 4].legend(handles=[plt.Rectangle((0, 0), 1, 1, color=cc) for cc in BC], labels=[b_[2] for b_ in BINS], fontsize=5.5, frameon=False, loc='upper right', bbox_to_anchor=(1.02, 0.98), handlelength=1)
c2 = fig.add_axes([0.6, 0.085, 0.2, 0.009]); fig.colorbar(plt.cm.ScalarMappable(norm=nD, cmap=cmD), cax=c2, orientation='horizontal').set_label('log(share post / pre); green: opened', fontsize=7)
for e in ('png', 'pdf'): fig.savefig(f'{FIG}/radial_vs_linear_maps.{e}', dpi=300, bbox_inches='tight', pad_inches=0.03)
print('done', IVDT)
