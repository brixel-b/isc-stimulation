"""ADJ1 figures (descriptive): (1) sensitivity maps K_T pre vs post for two example pairs in one realisation;
(2) the pre-registered metrics L1-L4 over the 14 realisations.
  python fig_adj1.py [SEED] -> figures_out/adj1_maps_r{SEED}[_k].png/.pdf, adj1_metrics[_k].png/.pdf"""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); FIG = os.path.join(HERE, 'figures_out'); OUT = os.path.join(HERE, 'out', 'adj1')
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import SymLogNorm
plt.rcParams.update({'axes.edgecolor': '#8a8a8a', 'axes.linewidth': 0.7})
SEED = int(sys.argv[1]) if len(sys.argv) > 1 else 35
PAIRS = [(('inj1p1', 'inj2p3'), 'winner: INJ1.P1 $\\rightarrow$ INJ2.P3'), (('inj2p4', 'prp1p2'), 'left behind: INJ2.P4 $\\rightarrow$ PRP1.P2')]
def stem_of(name):
    s = os.path.join(FIG, name); k = 1
    while os.path.exists(s + '.png'): s = os.path.join(FIG, f'{name}_{k}'); k += 1
    return s
Z = np.load(os.path.join(OUT, f'adj1_r{SEED}.npz')); xy = Z['nodes']; si, sj = Z['seg_i'], Z['seg_j']; f = Z['felem']
W = {w.split(':')[0]: int(w.split(':')[1]) for w in Z['wells']}
seg = np.stack([xy[si], xy[sj]], 1)
fig, ax = plt.subplots(2, 2, figsize=(7.0, 6.8), gridspec_kw=dict(hspace=0.22, wspace=0.05, right=0.9))
allK = [Z[f'{st}|{p[0]}|{p[1]}|te|KT'] for (p, _) in PAIRS for st in ('pre', 'post')]
vmax = max(np.abs(k).max() for k in allK); lin = vmax * 1e-3; norm = SymLogNorm(linthresh=lin, vmin=-vmax, vmax=vmax, base=10)
key = np.abs(np.concatenate(allK)) > lin; cen = xy[np.r_[si, sj][np.r_[key[:len(si)], key[:len(si)]]]] if key.any() else xy
pts = np.vstack([xy[W[p[0]]] for (p, _) in PAIRS] + [xy[W[p[1]]] for (p, _) in PAIRS])
lo, hi = pts.min(0) - 12, pts.max(0) + 12
for i, (p, title) in enumerate(PAIRS):
    for j, st in enumerate(('pre', 'post')):
        a = ax[i, j]; K = Z[f'{st}|{p[0]}|{p[1]}|te|KT'].astype(float); r = float(Z[f'{st}|{p[0]}|{p[1]}|te|r'][0])
        a.add_collection(LineCollection(seg, colors='0.85', lw=0.25, zorder=0))
        s31 = f[:, 4] > 0.5; a.add_collection(LineCollection(seg[s31], colors='#f2c14e', lw=1.6, alpha=0.35, zorder=1))
        o = np.argsort(np.abs(K)); sel = o[np.abs(K[o]) > lin]
        lc = LineCollection(seg[sel], cmap='RdBu_r', norm=norm, lw=0.4 + 2.2 * (np.abs(K[sel]) / vmax) ** 0.5, zorder=2); lc.set_array(K[sel]); a.add_collection(lc)
        for w, c, mk in ((p[0], 'k', 'v'), (p[1], 'k', 'o')): a.plot(*xy[W[w]], mk, color=c, ms=4.5, mfc='w' if mk == 'o' else 'k', zorder=3)
        for w, n in W.items():
            if w not in p: a.plot(*xy[n], '.', color='0.5', ms=2, zorder=3)
        a.set_xlim(lo[0], hi[0]); a.set_ylim(lo[1], hi[1]); a.set_aspect('equal'); a.set_xticks([]); a.set_yticks([])
        a.set_title(f'{"abcd"[2 * i + j]}  {title}\n{st}-stimulation, $\\Delta p_{{obs}}$ = {10 ** r:.1f} kPa', fontsize=6.3, loc='left')
cax = fig.add_axes([0.93, 0.3, 0.018, 0.4]); cb = fig.colorbar(lc, cax=cax); cb.set_label('d log10 $\\Delta p_{obs}(t_e)$ / d log10 T of segment', fontsize=6.5); cb.ax.tick_params(labelsize=5.5)
fig.text(0.45, 0.065, f'Realisation {SEED}, INV1 calibrated states (pre: stage 1; post: stage 1 + 2). Red: raising T there raises the observed pressure; blue: lowers it.\n'
         'Yellow band: S3.1 core. Triangle: source; circle: observer. Line width $\\propto$ $\\sqrt{|K|}$.', fontsize=5.6, ha='center')
s = stem_of(f'adj1_maps_r{SEED}')
for e in ('png', 'pdf'): fig.savefig(f'{s}.{e}', dpi=250, bbox_inches='tight')
print('written', s)
# metrics
import glob
sm = sorted(glob.glob(os.path.join(FIG, 'adj1_summary*.json')))[0]; S = json.load(open(sm)); R = S['per_realisation']; used = S['used']
E = list(S['L2'].keys())
fig, ax = plt.subplots(1, 4, figsize=(7.4, 2.4), gridspec_kw=dict(wspace=0.55, width_ratios=[1, 2.2, 1, 1]))
a = ax[0]; cp = [R[str(s)]['L1_cos_pre'] for s in used]; cq = [R[str(s)]['L1_cos_post'] for s in used]
a.plot(np.zeros(len(cp)) + np.random.default_rng(0).uniform(-.1, .1, len(cp)), cp, 'o', ms=3, color='k'); a.plot(np.ones(len(cq)) + np.random.default_rng(1).uniform(-.1, .1, len(cq)), cq, 'o', ms=3, mfc='w', color='k')
a.axhspan(0.9, 1, color='#d62728', alpha=0.1); a.axhspan(0, 0.6, color='#2ca02c', alpha=0.1); a.set_xticks([0, 1]); a.set_xticklabels(['pre', 'post'], fontsize=6); a.set_ylim(0, 1)
a.set_title(f'a  L1 |cos| S3.1 vs interval\n{S["L1"]["verdict_pre"]}', fontsize=6.3, loc='left'); a.tick_params(labelsize=5.5)
a = ax[1]
for j, e in enumerate(E):
    v = [R[str(s)]['L2_rho'][e] for s in used]; a.plot(np.full(len(v), j) + np.random.default_rng(j).uniform(-.15, .15, len(v)), v, '.', color='0.6', ms=3)
    a.plot(j, np.median(v), 's', color='#d62728' if S['L2'][e]['CONSISTENT'] else 'k', ms=4.5)
a.axhline(0.4, color='#d62728', lw=0.6, ls='--'); a.axhline(0, color='0.8', lw=0.5); a.set_xticks(range(len(E))); a.set_xticklabels(E, rotation=55, fontsize=5.5, ha='right')
a.set_title('b  L2 $\\rho$(field $\\Delta$logdp, element sensitivity)', fontsize=6.3, loc='left'); a.tick_params(labelsize=5.5)
a = ax[2]; l3 = [R[str(s)]['L3_median_log_ratio'] for s in used]
a.plot(np.random.default_rng(2).uniform(-.1, .1, len(l3)), l3, 'o', ms=3, color='k'); a.axhline(0, color='0.7', lw=0.6); a.set_xticks([]); a.set_xlim(-.5, .5)
a.set_title(f'c  L3 log(L$_{{eff}}$ post/pre)\n{S["L3"]["verdict"]}', fontsize=6.3, loc='left'); a.tick_params(labelsize=5.5)
a = ax[3]; sp = [R[str(s)]['L4_share_prp'] for s in used]; so = [R[str(s)]['L4_share_other'] for s in used]
for x0, v, mf in ((0, so, 'k'), (1, sp, 'w')): a.plot(np.full(len(v), x0) + np.random.default_rng(3 + x0).uniform(-.1, .1, len(v)), v, 'o', ms=3, color='k', mfc=mf)
a.set_xticks([0, 1]); a.set_xticklabels(['INJ obs.', 'PRP obs.'], fontsize=6); a.set_ylim(0, 1)
a.set_title('d  L4 sensitivity share\nin the 9 elements', fontsize=6.3, loc='left'); a.tick_params(labelsize=5.5)
s = stem_of('adj1_metrics')
for e in ('png', 'pdf'): fig.savefig(f'{s}.{e}', dpi=250, bbox_inches='tight')
print('written', s)
