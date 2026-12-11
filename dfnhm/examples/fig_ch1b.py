"""Figure for CH1b (descriptive figure of frozen results; recomputes the example flow field only for panels a-c).
a,b  steady flow from INJ1.P4, network 35, before/after the INV1 stage-2 changes (segments coloured by |q|, robust scale).
c    concentration curve per fracture (share of flow vs share of connected fracture length), with L90.
d    per-fracture d_Q after vs before, 14 networks x 7 sources.
e    per-network median dlog C (C = 1/d_Q) for POST and POST-S3.1 with the 5-95 % permutation range; +/-0.05 thresholds.
f    per-network median flow overlap O (1 = same fractures carry the same shares) with the permutation 5-95 % range.
  python fig_ch1b.py -> figures_out/ch1b_fig_1.png/.pdf"""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); os.chdir(HERE)
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import LogNorm
import ch1b_channeling as B
import inv1_core as I
from adjoint_loc_v1 import load_state
OUT = 'figures_out/ch1b_fig_1'
assert not os.path.exists(OUT + '.png') and not os.path.exists(OUT + '.pdf')
plt.rcParams.update({'font.size': 7, 'axes.linewidth': 0.7, 'axes.edgecolor': '#8a8a8a', 'xtick.color': '#555555', 'ytick.color': '#555555'})
SEED, SRC = 35, 'inj1p4'; SEEDS, SOURCES = B.SEEDS, B.SOURCES
Rs = [json.load(open(f'out/ch1b/ch1b_r{s}.json')) for s in SEEDS]; SUM = json.load(open('figures_out/ch1b_summary.json'))
R35 = Rs[SEEDS.index(SEED)]
fw = I.Forward(SEED); net = fw.m.net; mu = fw.m.fluid.mu; x1, x2 = load_state(SEED); NE = I.NE
dr = np.asarray(fw.S['drained']); tun = np.isin(net.seg_i, dr) & np.isin(net.seg_j, dr)
dn = np.r_[dr, net.wells[SRC]]; dv = np.r_[np.zeros(len(dr)), B.DP]
def Tof(mT): b, _ = fw.properties(mT, x1[NE:2 * NE], x1[2 * NE]); return b ** 3 / (12 * mu)
F = {}
for st, mT in (('Before', x1[:NE]), ('After', x1[:NE] + x2[:NE])):
    q, live = B.field(net, Tof(mT), dn, dv, tun); m, _ = B.frac_metrics(net, q, live)
    assert abs(m['dQ'] - (R35['PRE'] if st == 'Before' else R35['POST'])[SRC]['dQ']) < 1e-9; F[st] = (np.abs(q), live, m)
xy = net.nodes; seg = np.stack([xy[net.seg_i], xy[net.seg_j]], 1); W = {k: v for k, v in net.wells.items() if k in SOURCES}
fig, ax = plt.subplots(2, 3, figsize=(10.2, 6.9), gridspec_kw=dict(wspace=0.42, hspace=0.55))
allq = np.r_[F['Before'][0], F['After'][0]]; qmax = np.percentile(allq[allq > 0], 99.9); norm = LogNorm(vmin=qmax * 1e-3, vmax=qmax)
for j, st in enumerate(('Before', 'After')):
    a = ax[0, j]; aq, live, m = F[st]; r = aq / qmax
    a.add_collection(LineCollection(seg[live], colors='0.88', lw=0.25, zorder=0))
    k = r > 1e-3; o = np.argsort(r[k])
    lc = LineCollection(seg[k][o], cmap='viridis_r', norm=norm, lw=0.3 + 2.2 * np.clip(np.log10(np.clip(r[k][o], None, 1) * 1e3) / 3, 0, 1)); lc.set_array(np.clip(aq[k][o], None, qmax)); a.add_collection(lc)
    a.plot(*xy[dr].T, 's', ms=0.8, color='0.35', zorder=3)
    for kk, v in W.items():
        n = np.atleast_1d(v)[0]; a.plot(*xy[n], 'v' if kk == SRC else 'o', ms=4 if kk == SRC else 2.4, mfc='#c0392b' if kk == SRC else 'w', mec='k', mew=0.5, zorder=4)
    a.annotate('INJ1.P4', xy[np.atleast_1d(W[SRC])[0]], xytext=(4, 3), textcoords='offset points', fontsize=6, color='#c0392b')
    if j == 0: a.annotate('tunnel (drained)', xy[dr].mean(0), xytext=(-20, 10), textcoords='offset points', fontsize=5.5, color='0.35')
    a.set_xlim(0, 80); a.set_ylim(0, 80); a.set_aspect('equal'); a.tick_params(left=False, bottom=False, labelleft=False, labelbottom=False)
    ttl = f'$d_Q$ = {m["dQ"]:.3f}' + ('' if st == 'Before' else f',  overlap O = {R35["POST"][SRC]["O"]:.2f}')
    a.set_title(f'{"ab"[j]}  {st} stimulation (network {SEED})\n{ttl}', loc='left', fontsize=7.5)
pa = ax[0, 0].get_position(); pb = ax[0, 1].get_position(); cax = fig.add_axes([pa.x0 + 0.05, pa.y0 - 0.05, pb.x1 - pa.x0 - 0.1, 0.012])
cb = fig.colorbar(lc, cax=cax, orientation='horizontal'); cb.set_label('|q| (m$^2$/s), steady flow from INJ1.P4', fontsize=6.5); cb.outline.set_linewidth(0.5)
a = ax[0, 2]
for st, col, ls, lw in (('Before', '#555555', '-', 2.2), ('After', '#c0392b', '--', 1.2)):
    aq, live, m = F[st]; nf = int(net.seg_fid.max()) + 1; l = net.seg_len
    S = np.bincount(net.seg_fid[live], l[live], nf); Fl = np.bincount(net.seg_fid[live], (l * aq)[live], nf); kk = S > 0; S, Fl = S[kk], Fl[kk]
    o = np.argsort(-(Fl / S)); xl = np.r_[0, np.cumsum(S[o]) / S.sum()]; yf = np.r_[0, np.cumsum(Fl[o]) / Fl.sum()]
    a.plot(xl, yf, color=col, ls=ls, lw=lw, label=f'{st} (L90 = {m["L90"]:.3f})'); i90 = np.searchsorted(yf, 0.9); a.plot(xl[i90], 0.9, 'o', ms=3.5, color=col)
a.axhline(0.9, color='0.7', lw=0.6, ls=':'); a.set_xlim(0, 0.3); a.set_ylim(0, 1); a.set_box_aspect(1); a.legend(frameon=False, fontsize=6.5, loc='lower right')
a.set_xlabel('Share of connected fracture length'); a.set_ylabel('Cumulative share of flow')
a.set_title('c  Flow concentration, fractures ranked by flow\n(dot: 90 % of flow, L90)', loc='left', fontsize=7.5)
a = ax[1, 0]
P = np.array([[r['PRE'][k]['dQ'], r['POST'][k]['dQ']] for r in Rs for k in SOURCES]); P = P[np.isfinite(P).all(1)]
a.plot(P[:, 0], P[:, 1], 'o', ms=3, mfc='none', mec='#2c6e9b', mew=0.7); mx = P.max() * 1.08
a.plot([0, mx], [0, mx], color='0.5', lw=0.7); a.set_xlim(0, mx); a.set_ylim(0, mx); a.set_box_aspect(1)
a.set_xlabel('$d_Q$ before (per fracture)'); a.set_ylabel('$d_Q$ after (per fracture)')
a.set_title(f'd  Participation ratio, 14 networks × 7 sources\n(n = {len(P)}; on the line = no change)', loc='left', fontsize=7.5)
y = np.arange(len(SEEDS))
a = ax[1, 1]
for i, r in enumerate(Rs):
    pv = [np.nanmedian([B.lg(r['PRE'][k]['dQ'], pp[k]['dQ']) for k in SOURCES]) for pp in r['PERM']]
    a.plot(np.nanpercentile(pv, [5, 95]), [i, i], color='0.8', lw=4, solid_capstyle='butt', zorder=0)
a.plot([SUM['POST']['per_network_median_dlogC'][str(s)] for s in SEEDS], y, 'o', ms=4, color='#c0392b', label='After (all 9 changes)', zorder=3)
a.plot([SUM['POST_S31']['per_network_median_dlogC'][str(s)] for s in SEEDS], y, 'd', ms=3.5, mfc='w', mec='#2c6e9b', mew=0.8, label='S3.1 change only', zorder=3)
a.plot([], [], color='0.8', lw=4, label='Random reallocations (5–95 %)')
for v in (-0.05, 0.05): a.axvline(v, color='0.55', lw=0.6, ls='--')
a.axvline(0, color='0.3', lw=0.6); a.set_yticks(y); a.set_yticklabels(SEEDS, fontsize=6); a.set_ylabel('Network'); a.set_box_aspect(1)
a.set_xlabel('Δ log$_{10}$ C   (C = 1/$d_Q$; > 0 = more channelled)'); a.legend(frameon=False, fontsize=5.8, loc='upper center', bbox_to_anchor=(0.5, -0.2))
a.set_title(f'e  Concentration: median {SUM["POST"]["median"]:+.3f}, {SUM["POST"]["n_pos"]} up / {SUM["POST"]["n_neg"]} down\nNO CLEAR CHANGE (rule: ±0.05 in ≥ 11/14)', loc='left', fontsize=7.5)
a = ax[1, 2]
for i, r in enumerate(Rs):
    po = [np.nanmedian([pp[k]['O'] for k in SOURCES]) for pp in r['PERM']]
    a.plot(np.nanpercentile(po, [5, 95]), [i, i], color='0.8', lw=4, solid_capstyle='butt', zorder=0)
a.plot([SUM['POST']['overlap_per_network'][str(s)] for s in SEEDS], y, 'o', ms=4, color='#c0392b', label='After (all 9 changes)', zorder=3)
a.plot([np.nanmedian([r['POST_S31'][k]['O'] for k in SOURCES]) for r in Rs], y, 'd', ms=3.5, mfc='w', mec='#2c6e9b', mew=0.8, label='S3.1 change only', zorder=3)
a.plot([], [], color='0.8', lw=4, label='Random reallocations (5–95 %)')
a.axvline(1, color='0.3', lw=0.6); a.set_xlim(0.3, 1.02); a.set_yticks(y); a.set_yticklabels(SEEDS, fontsize=6); a.set_box_aspect(1)
a.set_xlabel('Flow overlap O before/after (1 = same fractures, same shares)'); a.legend(frameon=False, fontsize=5.8, loc='upper center', bbox_to_anchor=(0.5, -0.2))
a.set_title(f'f  Rerouting: median {SUM["POST"]["moved_share_median"]:.0%} of flow moved to other fractures\nnot beyond random (0/14 below 5 %)', loc='left', fontsize=7.5)
for a in ax.flat:
    for s in a.spines.values(): s.set_linewidth(0.7); s.set_color('#8a8a8a')
fig.savefig(OUT + '.png', dpi=220, bbox_inches='tight'); fig.savefig(OUT + '.pdf', bbox_inches='tight'); print('wrote', OUT)
