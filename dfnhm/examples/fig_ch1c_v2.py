"""Figure for CH1c (descriptive figure of frozen results; recomputes the network-35 INJ1.P4 test only for the maps).
a,b  flow carried over the test (time-integrated l|q|) for INJ1.P4 in network 35, pre and post test, boundary variant iii; the region
     the pre test reached (dp >= 1 % of source dp) outlined in grey.
c    share of injected flow leaving through the boundary at the end of the pre tests, per source, for variants iii, i, ii.
d    per-network median dlog C (sampled region, time-integrated) for the three variants; +/-0.05 thresholds.
e    per-network median overlap O for the three variants; open markers = below the network's permutation 5th percentile.
f    d_Q post vs pre (variant iii), all networks x sources.
  python fig_ch1c.py -> figures_out/ch1c_fig_1.png/.pdf"""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); os.chdir(HERE)
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import LogNorm
import ch1c_channeling as C
import inv1_core as I
from adjoint_loc_v1 import load_state
OUT = 'figures_out/ch1c_fig_2'  # v2: source labels fixed, panel-c legend below
assert not os.path.exists(OUT + '.png') and not os.path.exists(OUT + '.pdf')
plt.rcParams.update({'font.size': 7, 'axes.linewidth': 0.7, 'axes.edgecolor': '#8a8a8a', 'xtick.color': '#555555', 'ytick.color': '#555555'})
SUM = json.load(open('figures_out/ch1c_summary.json')); SEEDS, SOURCES = C.SEEDS, C.SOURCES
Rs = {s: json.load(open(f'out/ch1c/ch1c_r{s}.json')) for s in SEEDS}
VARS = [('iii', 'iii: tunnel drained (as fitted)', '#c0392b', 'o'), ('i', 'i: fault–tunnel crossings only', '#2c6e9b', 's'), ('ii', 'ii: no tunnel, edges at 0', '#7a5195', '^')]
SEED, SRC = 35, 'inj1p4'
fw = I.Forward(SEED); net = fw.m.net; x1, x2 = load_state(SEED); NE = I.NE; mu = fw.m.fluid.mu
net._drained = C.boundary_nodes(fw, 'iii')
def test(mT, post):
    b, s = fw.properties(mT, x1[NE:2 * NE], x1[2 * NE]); T = b ** 3 / (12 * mu); sol = fw.LT(fw.m, b=b, s=s)
    q0, q1, dur = fw.src[SRC]; Q = fw.PD.FAC * (q1 if post else q0) * fw.PD.MLMIN / fw.cc.H; t = np.asarray(fw.grid(1.0, dur, 12))
    _, rec = sol.run(t, q={net.wells[SRC]: Q}, record=list(sol.free)); P = np.zeros((len(t), len(net.nodes))); P[:, sol.free] = rec
    G = T[None, :] * np.abs(P[:, net.seg_i] - P[:, net.seg_j]); return np.trapezoid(G, t, axis=0), P[-1]
Vpre, pe = test(x1[:NE], False); Vpost, _ = test(x1[:NE] + x2[:NE], True)
ps = pe[net.wells[SRC]]; reg = (pe[net.seg_i] >= 0.01 * ps) & (pe[net.seg_j] >= 0.01 * ps)
xy = net.nodes; seg = np.stack([xy[net.seg_i], xy[net.seg_j]], 1); dr = np.asarray(fw.S['drained'])
fig, ax = plt.subplots(2, 3, figsize=(10.2, 6.9), gridspec_kw=dict(wspace=0.42, hspace=0.55))
allv = np.r_[Vpre, Vpost]; vmax = np.percentile(allv[allv > 0], 99.9); norm = LogNorm(vmin=vmax * 1e-3, vmax=vmax)
R35 = Rs[SEED]['iii']
for j, (V, st) in enumerate(((Vpre, 'Pre test'), (Vpost, 'Post test'))):
    a = ax[0, j]; a.add_collection(LineCollection(seg, colors='0.9', lw=0.2, zorder=0))
    a.add_collection(LineCollection(seg[reg], colors='0.7', lw=0.5, zorder=1))
    r = V / vmax; k = r > 1e-3; o = np.argsort(r[k])
    lc = LineCollection(seg[k][o], cmap='viridis_r', norm=norm, lw=0.3 + 2.2 * np.clip(np.log10(np.clip(r[k][o], None, 1) * 1e3) / 3, 0, 1)); lc.set_array(np.clip(V[k][o], None, vmax)); a.add_collection(lc)
    a.plot(*xy[dr].T, 's', ms=0.8, color='0.35', zorder=3)
    n = np.atleast_1d(net.wells[SRC])[0]; a.plot(*xy[n], 'v', ms=4, mfc='#c0392b', mec='k', mew=0.5, zorder=4)
    a.annotate('INJ1.P4', xy[n], xytext=(4, 3), textcoords='offset points', fontsize=6, color='#c0392b')
    a.set_xlim(0, 80); a.set_ylim(0, 80); a.set_aspect('equal'); a.tick_params(left=False, bottom=False, labelleft=False, labelbottom=False)
    e = (R35['PRE'] if j == 0 else R35['POST'])[SRC]['V_reg']; extra = '' if j == 0 else f',  O = {e["O"]:.2f}'
    a.set_title(f'{"ab"[j]}  {st}, network {SEED} (variant iii)\n$d_Q$ = {e["dQ"]:.3f}{extra}; grey = region reached', loc='left', fontsize=7.5)
pa = ax[0, 0].get_position(); pb = ax[0, 1].get_position(); cax = fig.add_axes([pa.x0 + 0.05, pa.y0 - 0.05, pb.x1 - pa.x0 - 0.1, 0.012])
cb = fig.colorbar(lc, cax=cax, orientation='horizontal'); cb.set_label('Flow carried over the test, ∫ T|Δp| dt (per segment)', fontsize=6.5); cb.outline.set_linewidth(0.5)
a = ax[0, 2]; x = np.arange(len(SOURCES))
for i, (v, lab, col, mk) in enumerate(VARS):
    if not SUM.get(v): continue
    a.plot(x + (i - 1) * 0.2, [SUM[v]['boundary_share_PRE_median_by_source'][k] for k in SOURCES], mk, ms=4, color=col, label=lab)
a.set_xticks(x); a.set_xticklabels([k[:4].upper() + '.' + k[4:].upper() for k in SOURCES], rotation=45, fontsize=6); a.set_ylim(-0.02, 1.02); a.set_box_aspect(1)
a.set_ylabel('Share of injected flow leaving via boundary at test end'); a.legend(frameon=False, fontsize=5.8, loc='upper center', bbox_to_anchor=(0.5, -0.28))
a.set_title('c  How much the boundary matters (pre tests,\nmedian over networks)', loc='left', fontsize=7.5)
y = np.arange(len(SEEDS))
a = ax[1, 0]
for i, (v, lab, col, mk) in enumerate(VARS):
    if not SUM.get(v): continue
    d = SUM[v]['POST']['V_reg']['per_network_dlogC']; a.plot([d.get(str(s), np.nan) for s in SEEDS], y + (i - 1) * 0.22, mk, ms=3.4, color=col, label=f'{v}: median {SUM[v]["POST"]["V_reg"]["median"]:+.3f}')
for v in (-0.05, 0.05): a.axvline(v, color='0.55', lw=0.6, ls='--')
a.axvline(0, color='0.3', lw=0.6); a.set_yticks(y); a.set_yticklabels(SEEDS, fontsize=6); a.set_ylabel('Network'); a.set_box_aspect(1)
a.set_xlabel('Δ log$_{10}$ C over the test (> 0 = more channelled)'); a.legend(frameon=False, fontsize=5.8, loc='upper center', bbox_to_anchor=(0.5, -0.2))
a.set_title('d  Concentration in the region the tests reached', loc='left', fontsize=7.5)
a = ax[1, 1]
for i, (v, lab, col, mk) in enumerate(VARS):
    if not SUM.get(v): continue
    O = SUM[v]['POST']['V_reg']['overlap_per_network']; p5 = SUM[v]['permutation_null']['overlap_p5']
    for jj, s in enumerate(SEEDS):
        if str(s) not in O: continue
        below = O[str(s)] < p5[str(s)]
        a.plot(O[str(s)], jj + (i - 1) * 0.22, mk, ms=3.4, mfc='w' if below else col, mec=col, mew=0.8, label=f'{v}: {SUM[v]["POST"]["V_reg"]["moved_share_median"]:.0%} moved; {SUM[v]["permutation_null"]["n_below_p5"]}/{SUM[v]["permutation_null"]["n_networks"]} beyond random' if jj == 0 else None)
a.axvline(1, color='0.3', lw=0.6); a.set_yticks(y); a.set_yticklabels(SEEDS, fontsize=6); a.set_box_aspect(1); a.set_xlim(None, 1.02)
a.set_xlabel('Flow overlap O, pre vs post test (1 = unchanged)'); a.legend(frameon=False, fontsize=5.8, loc='upper center', bbox_to_anchor=(0.5, -0.2))
a.set_title('e  Rerouting (open = beyond the random\nrange for that network)', loc='left', fontsize=7.5)
a = ax[1, 2]
P = np.array([[Rs[s]['iii']['PRE'][k]['V_reg']['dQ'], Rs[s]['iii']['POST'][k]['V_reg']['dQ']] for s in SEEDS for k in SOURCES]); P = P[np.isfinite(P).all(1)]
a.plot(P[:, 0], P[:, 1], 'o', ms=3, mfc='none', mec='#c0392b', mew=0.7); mx = P.max() * 1.08; a.plot([0, mx], [0, mx], color='0.5', lw=0.7)
a.set_xlim(0, mx); a.set_ylim(0, mx); a.set_box_aspect(1); a.set_xlabel('$d_Q$ pre test'); a.set_ylabel('$d_Q$ post test')
a.set_title(f'f  Participation ratio over the test, variant iii\n(n = {len(P)}; d_Q near 1 = test reached ~1 fracture)', loc='left', fontsize=7.5)
for a in ax.flat:
    for s in a.spines.values(): s.set_linewidth(0.7); s.set_color('#8a8a8a')
fig.savefig(OUT + '.png', dpi=220, bbox_inches='tight'); fig.savefig(OUT + '.pdf', bbox_inches='tight'); print('wrote', OUT)
