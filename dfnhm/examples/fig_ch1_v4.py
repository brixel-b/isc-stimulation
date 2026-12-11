"""Figure for CH1 (descriptive figure of frozen results; recomputes the two example flow fields only for the maps).
a,b  steady flow from INJ1.P4 in realisation 35, before and after (INV1 stage-2 changes): segments scaled by |q| relative to the max.
c    concentration curve for that field: cumulative share of flow vs share of connected length (L90 and d_Q marked).
d    d_Q after vs before, all 14 networks x 7 sources (1:1 line).
e    per-network median dlog C (C = 1/d_Q) for POST and POST-S3.1, with the 5-95 % range of 100 permutations; +/-0.05 thresholds.
f    secondary metrics: dlog C for the two permeameter fields and dlog L90 (sources), per network.
  python fig_ch1.py -> figures_out/ch1_fig_1.png/.pdf (asserts the outputs do not exist)"""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); os.chdir(HERE)
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import LogNorm
import ch1_channeling as C
import inv1_core as I
from adjoint_loc_v1 import load_state

OUT = 'figures_out/ch1_fig_4'  # v2: robust colour scale (99.9th pct), full section, legends outside
assert not os.path.exists(OUT + '.png') and not os.path.exists(OUT + '.pdf')
plt.rcParams.update({'font.size': 7, 'axes.linewidth': 0.7, 'axes.edgecolor': '#8a8a8a', 'xtick.color': '#555555', 'ytick.color': '#555555',
                     'xtick.major.width': 0.6, 'ytick.major.width': 0.6})
SEED, SRC = 35, 'inj1p4'
SEEDS, SOURCES = C.SEEDS, C.SOURCES
Rs = [json.load(open(f'out/ch1/ch1_r{s}.json')) for s in SEEDS]
SUM = json.load(open('figures_out/ch1_summary_1.json'))

# --- example field
fw = I.Forward(SEED); net = fw.m.net; mu = fw.m.fluid.mu; x1, x2 = load_state(SEED); NE = I.NE
dr = np.asarray(fw.S['drained']); dn = np.r_[dr, net.wells[SRC]]; dv = np.r_[np.zeros(len(dr)), C.DP]
def Tof(mT): b, _ = fw.properties(mT, x1[NE:2 * NE], x1[2 * NE]); return b ** 3 / (12 * mu)
qs = {}
for st, mT in (('Before', x1[:NE]), ('After', x1[:NE] + x2[:NE])):
    q, live = C.field(net, Tof(mT), dn, dv); qs[st] = (np.abs(q), live)
    d, l90 = C.metrics(net, q, live); assert abs(d - Rs[SEEDS.index(SEED)][('PRE' if st == 'Before' else 'POST')][SRC][0]) < 1e-9
xy = net.nodes; seg = np.stack([xy[net.seg_i], xy[net.seg_j]], 1)
W = {k: v for k, v in net.wells.items() if k in SOURCES}
pts = np.array([xy[np.atleast_1d(v)[0]] for v in W.values()]); lo, hi = pts.min(0) - 14, pts.max(0) + 14; cc = (lo + hi) / 2; h = (hi - lo).max() / 2

fig, ax = plt.subplots(2, 3, figsize=(10.2, 6.9), gridspec_kw=dict(wspace=0.42, hspace=0.55))
qmax = np.percentile(np.r_[qs['Before'][0], qs['After'][0]][np.r_[qs['Before'][0], qs['After'][0]] > 0], 99.9); norm = LogNorm(vmin=qmax * 1e-3, vmax=qmax)
for j, st in enumerate(('Before', 'After')):
    a = ax[0, j]; aq, live = qs[st]; r = aq / qmax
    a.add_collection(LineCollection(seg[live], colors='0.88', lw=0.25, zorder=0))
    m = r > 1e-3; o = np.argsort(r[m])
    lc = LineCollection(seg[m][o], cmap='viridis_r', norm=norm, lw=0.3 + 2.2 * np.clip(np.log10(r[m][o] * 1e3) / 3, 0, 1)); lc.set_array(np.clip(aq[m][o], None, qmax)); a.add_collection(lc)
    for k, v in W.items():
        n = np.atleast_1d(v)[0]; a.plot(*xy[n], 'v' if k == SRC else 'o', ms=4 if k == SRC else 2.4, mfc='#c0392b' if k == SRC else 'w', mec='k', mew=0.5, zorder=4)
    a.annotate(SRC.upper().replace('P', '.P'), xy[np.atleast_1d(W[SRC])[0]], xytext=(4, 3), textcoords='offset points', fontsize=6, color='#c0392b')
    a.set_xlim(0, 80); a.set_ylim(0, 80); a.set_aspect('equal'); a.plot(*xy[dr].T, 's', ms=0.8, color='0.35', zorder=3)
    if j == 0: a.annotate('drained tunnel nodes', xy[dr].mean(0), xytext=(-20, 10), textcoords='offset points', fontsize=5.5, color='0.35')
    a.tick_params(left=False, bottom=False, labelleft=False, labelbottom=False)
    dq = Rs[SEEDS.index(SEED)]['PRE' if st == 'Before' else 'POST'][SRC][0]
    a.set_title(f'{"ab"[j]}  {st} stimulation (network {SEED})\n$d_Q$ = {dq:.3f}', loc='left', fontsize=7.5)
pa = ax[0, 0].get_position(); pb = ax[0, 1].get_position(); cax = fig.add_axes([pa.x0 + 0.05, pa.y0 - 0.05, pb.x1 - pa.x0 - 0.1, 0.012])
cb = fig.colorbar(lc, cax=cax, orientation='horizontal'); cb.set_label('|q| (m$^2$/s), steady flow from INJ1.P4', fontsize=6.5); cb.outline.set_linewidth(0.5)

a = ax[0, 2]
for st, col in (('Before', '#555555'), ('After', '#c0392b')):
    aq, live = qs[st]; l = net.seg_len[live]; w = aq[live]; o = np.argsort(-w)
    xl = np.r_[0, np.cumsum(l[o]) / l.sum()]; yf = np.r_[0, np.cumsum((l * w)[o]) / np.sum(l * w)]
    a.plot(xl, yf, color=col, lw=1.2 if st == 'After' else 2.2, ls='-' if st == 'Before' else '--', label=st)
    i90 = np.searchsorted(yf, 0.9); a.plot(xl[i90], 0.9, 'o', ms=3.5, color=col)
a.axhline(0.9, color='0.7', lw=0.6, ls=':'); a.text(0.2, 0.86, '90 % of flow', fontsize=6, color='0.4')
a.set_xlim(0, 0.2); a.set_ylim(0, 1); a.set_box_aspect(1); a.legend(frameon=False, fontsize=6.5, loc='lower right')
a.set_xlabel('Share of connected fracture length'); a.set_ylabel('Cumulative share of flow (l·|q|)')
a.set_title('c  Flow concentration (same field)\nL90 = length carrying 90 % of flow', loc='left', fontsize=7.5)

a = ax[1, 0]
P = np.array([[r['PRE'][k][0], r['POST'][k][0]] for r in Rs for k in SOURCES]); P = P[np.isfinite(P).all(1)]
a.plot(P[:, 0], P[:, 1], 'o', ms=3, mfc='none', mec='#2c6e9b', mew=0.7)
mx = P.max() * 1.08; a.plot([0, mx], [0, mx], color='0.5', lw=0.7); a.set_xlim(0, mx); a.set_ylim(0, mx); a.set_box_aspect(1)
a.set_xlabel('$d_Q$ before'); a.set_ylabel('$d_Q$ after')
a.set_title(f'd  Participation ratio, 14 networks × 7 sources\n(n = {len(P)}; on the line = no change)', loc='left', fontsize=7.5)

a = ax[1, 1]; y = np.arange(len(SEEDS))
for i, r in enumerate(Rs):
    pv = [np.nanmedian([np.log10(r['PRE'][k][0] / pp[k]) if pp[k] == pp[k] and pp[k] > 0 else np.nan for k in SOURCES]) for pp in r['PERM_dQ']]
    lo_, hi_ = np.nanpercentile(pv, [5, 95]); a.plot([lo_, hi_], [i, i], color='0.8', lw=4, solid_capstyle='butt', zorder=0)
a.plot([SUM['POST']['per_network_median_dlogC'][str(s)] for s in SEEDS], y, 'o', ms=4, color='#c0392b', label='After (all 9 changes)', zorder=3)
a.plot([SUM['POST_S31']['per_network_median_dlogC'][str(s)] for s in SEEDS], y, 'd', ms=3.5, mfc='w', mec='#2c6e9b', mew=0.8, label='S3.1 change only', zorder=3)
a.plot([], [], color='0.8', lw=4, label='Random reallocations (5–95 %)')
for v in (-0.05, 0.05): a.axvline(v, color='0.55', lw=0.6, ls='--')
a.axvline(0, color='0.3', lw=0.6); a.set_yticks(y); a.set_yticklabels(SEEDS, fontsize=6); a.set_ylabel('Network'); a.set_box_aspect(1)
a.set_xlabel('Δ log$_{10}$ C   (C = 1/$d_Q$; > 0 = more channelled)'); a.legend(frameon=False, fontsize=5.8, loc='upper center', bbox_to_anchor=(0.5, -0.2), ncol=1)
a.set_title(f'e  Primary metric: median {SUM["POST"]["median"]:+.3f}, {SUM["POST"]["n_pos"]} up / {SUM["POST"]["n_neg"]} down\n(rule: > +0.05 in ≥ 11/14)', loc='left', fontsize=7.5)

a = ax[1, 2]
LR = [np.log10(r['PRE']['perm_LR'][0] / r['POST']['perm_LR'][0]) for r in Rs]; TB = [np.log10(r['PRE']['perm_TB'][0] / r['POST']['perm_TB'][0]) for r in Rs]
L9 = [np.nanmedian([np.log10(r['POST'][k][1] / r['PRE'][k][1]) for k in SOURCES]) for r in Rs]
for i, (v, lab, mk) in enumerate(((LR, 'Δ log C, flow left→right', 'o'), (TB, 'Δ log C, flow top→bottom', 's'), (L9, 'Δ log L90, sources', '^'))):
    a.plot(v, y + (i - 1) * 0.22, mk, ms=3, mfc='none', mec=['#2c6e9b', '#7a5195', '#555555'][i], mew=0.8, label=lab)
for v in (-0.05, 0.05): a.axvline(v, color='0.55', lw=0.6, ls='--')
a.axvline(0, color='0.3', lw=0.6); a.set_yticks(y); a.set_yticklabels(SEEDS, fontsize=6); a.set_box_aspect(1); a.set_xlim(-0.3, 0.3)
a.set_xlabel('Change (log$_{10}$, after vs before)'); a.legend(frameon=False, fontsize=5.8, loc='upper center', bbox_to_anchor=(0.5, -0.2), ncol=1)
a.set_title('f  Secondary metrics: box-scale flow and L90\n(medians −0.008, −0.023, −0.004)', loc='left', fontsize=7.5)
for a in ax.flat:
    for s in a.spines.values(): s.set_linewidth(0.7); s.set_color('#8a8a8a')
fig.savefig(OUT + '.png', dpi=220, bbox_inches='tight'); fig.savefig(OUT + '.pdf', bbox_inches='tight'); print('wrote', OUT)
