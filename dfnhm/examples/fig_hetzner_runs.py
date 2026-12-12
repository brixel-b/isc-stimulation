"""Summary figure of the Hetzner runs (RML1, tag rml1-results-2026-12-12; CH1e-R, tag ch1e-r-results-2026-12-12). Descriptive: plots the
frozen outputs; per-sample CH1e-R values are recomputed with the same expressions as ch1e_r.summary(). Single-series panels, grey + black;
thresholds as dashed lines (pre-registered rules)."""
import os, sys, json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); os.chdir(HERE)
OUT = 'figures_out/hetzner_runs_fig_2'
assert not any(os.path.exists(OUT + e) for e in ('.png', '.pdf')), 'output exists'
import ch1e_channeling as E
R1 = json.load(open('figures_out/rml1_summary.json')); CR = json.load(open('figures_out/ch1e_r_summary.json'))
NETS = [36, 46, 39, 27]; NAMES = list(R1['elements'].keys()); MRK = dict(zip(NETS, 'osD^'))
lab = lambda n: n.replace('dlogT_', 'T ').replace('dlogS_', 'S ')
plt.rcParams.update({'font.size': 7, 'axes.linewidth': 0.7, 'axes.edgecolor': '#8a8a8a', 'axes.spines.top': False, 'axes.spines.right': False,
                     'legend.frameon': False, 'legend.fontsize': 5.5})
fig, ax = plt.subplots(2, 3, figsize=(7.4, 5.8), gridspec_kw=dict(wspace=0.75, hspace=1.0)); ax = ax.ravel()
for a in ax: a.set_box_aspect(1)
GR, BK = '#a8a8a8', '#222222'

# a: RML1 posterior of the 18 change parameters
X = {s: np.array([json.load(open(f'out/rml1/main_r{s}_k{k:02d}_ctr.json'))['x'] for k in range(30)
                  if os.path.exists(f'out/rml1/main_r{s}_k{k:02d}_ctr.json')]) for s in NETS}
a = ax[0]; y = np.arange(len(NAMES))[::-1]; rng = np.random.default_rng(1)
for j, s in enumerate(NETS):
    for i, n in enumerate(NAMES):
        a.scatter(X[s][:, i], np.full(len(X[s]), y[i]) + rng.uniform(-0.25, 0.25, len(X[s])), s=2, color=GR, marker=MRK[s], lw=0, alpha=0.6,
                  label='RML samples (4 networks)' if (i == 0 and j == 0) else None)
for i, n in enumerate(NAMES):
    e = R1['elements'][n]; a.plot([e['p10'], e['p90']], [y[i]] * 2, color=BK, lw=1.2, label='pooled p10–p90' if i == 0 else None)
    a.scatter([e['median']], [y[i]], s=10, color=BK, zorder=3, label='pooled median' if i == 0 else None)
a.axvline(0, color='#666666', lw=0.6, ls=':')
a.set_yticks(y, [lab(n) for n in NAMES], fontsize=4.8); a.set_xlabel('Δlog₁₀ (post − pre)'); a.set_xlim(-3.2, 3.2)
a.set_title('a  RML1: no element resolved (0/18)', loc='left'); a.legend(loc='upper center', bbox_to_anchor=(0.5, -0.33))

# b: pooled SD of elements and principal combinations vs the 0.3 rule
a = ax[1]; sde = sorted(e['sd'] for e in R1['elements'].values()); sdp = sorted(p['sd'] for p in R1['principal_combinations'])
a.plot(range(1, 19), sde, 'o-', color=GR, ms=3, lw=0.8, label='single elements')
a.plot(range(1, 19), sdp, 's-', color=BK, ms=3, lw=0.8, label='principal combinations')
a.axhline(0.3, color='#d1452f', lw=0.9, ls='--', label='resolved if SD ≤ 0.3 (pre-registered)')
a.set_ylim(0, None); a.set_xlabel('Rank (sorted by SD)'); a.set_ylabel('Pooled posterior SD (log units)')
a.set_title('b  Best combination SD 0.38', loc='left'); a.legend(loc='upper center', bbox_to_anchor=(0.5, -0.33))

# c: twin check (network 47) - truth inside the 80 % interval?
a = ax[2]; tw = R1['twin']['per_element']
for i, n in enumerate(NAMES):
    t = tw[n]; ins = t['p10'] <= t['truth'] <= t['p90']
    a.plot([t['p10'], t['p90']], [y[i]] * 2, color=BK, lw=1.2, label='twin 80 % interval' if i == 0 else None)
    a.scatter([t['truth']], [y[i]], s=12, marker='o' if ins else 'x', color='#2a6fdb' if ins else '#d1452f', zorder=3, lw=1,
              label=None)
a.scatter([], [], s=12, marker='o', color='#2a6fdb', label='true value inside'); a.scatter([], [], s=12, marker='x', color='#d1452f', label='true value outside')
a.set_yticks(y, [lab(n) for n in NAMES], fontsize=4.8); a.set_xlabel('Δlog₁₀ (synthetic twin)'); a.axvline(0, color='#666666', lw=0.6, ls=':')
a.set_title(f"c  Twin: coverage {R1['twin']['coverage_80']:.2f} (valid)", loc='left'); a.legend(loc='upper center', bbox_to_anchor=(0.5, -0.33))

# CH1e-R per-sample values (same expressions as ch1e_r.summary)
C = {s: json.load(open(os.path.join(E.CH1C, f'ch1c_r{s}.json'))) for s in NETS}
RR = [(s, k, json.load(open(f'out/ch1e_r/k{k:02d}/ch1e_r{s}.json'))) for s in NETS for k in range(10)]
STS = ['POST_INV1', 'POST_LOCAL', 'POST_LOCAL_EXT', 'PC1', 'PC2']; SL = ['post', 'local', 'local\next.', 'PC1', 'PC2']
dC, mv, bl = {st: [] for st in STS}, {st: [] for st in STS}, {st: 0 for st in STS}
for st in STS:
    for s, k, r in RR:
        dC[st].append(np.nanmedian([E.lg(r['iii']['PRE'][x]['dQ'], r['iii'][st][x]['dQ']) for x in E.SOURCES]))
        O = np.nanmedian([r['iii'][st][x]['O'] for x in E.SOURCES]); mv[st].append(1 - O)
        po = np.array([np.nanmedian([pp[x]['O'] for x in E.SOURCES]) for pp in C[s]['iii']['PERM']]); bl[st] += int(O < np.nanpercentile(po, 5))
for st in STS: assert abs(np.nanmedian(dC[st]) - CR['states']['iii'][st]['dlogC_median']) < 1e-9 and bl[st] == CR['states']['iii'][st]['n_below_p5']

# d: moved flow share per state
a = ax[3]
for i, st in enumerate(STS):
    v = np.array(mv[st]) * 100; a.scatter(i + rng.uniform(-0.2, 0.2, len(v)), v, s=4, color=GR, lw=0, label='40 RML states' if i == 0 else None)
    a.plot([i - 0.3, i + 0.3], [np.median(v)] * 2, color=BK, lw=1.3, label='median' if i == 0 else None)
a.set_xticks(range(5), SL, fontsize=5.5); a.set_ylabel('Flow moved off pre-stimulation paths (%)'); a.set_ylim(0, None)
a.set_title('d  CH1e-R: rerouting', loc='left'); a.legend(loc='upper center', bbox_to_anchor=(0.5, -0.42))

# e: power - states below the permutation p5
a = ax[4]; v = [bl[st] for st in STS]; a.bar(range(5), v, 0.65, color=[GR, GR, GR, BK, BK])
for i, vi in enumerate(v): a.text(i, vi + 0.8, str(vi), ha='center', fontsize=6)
a.axhline(32, color='#d1452f', lw=0.9, ls='--', label='rule: ≥ 32/40')
from matplotlib.patches import Patch; a.add_artist(a.legend(handles=[Patch(color=GR, label='tested states'), Patch(color=BK, label='positive controls (PC1, PC2)')] + a.get_legend_handles_labels()[0], loc='upper center', bbox_to_anchor=(0.5, -0.33)))
a.set_xticks(range(5), SL, fontsize=5.5); a.set_ylim(0, 40); a.set_ylabel('States beyond random rerouting (of 40)')
a.set_title('e  Controls missed: not diagnostic', loc='left')

# f: admissibility of the local states
a = ax[5]
for i, st in enumerate(['POST_LOCAL', 'POST_LOCAL_EXT']):
    v = np.array([r['admissibility'][st]['ratio'] for _, _, r in RR]); a.scatter(i + rng.uniform(-0.2, 0.2, len(v)), v, s=5, color=GR, lw=0, label='40 RML states' if i == 0 else None)
    a.text(i, v.max() + 0.02, f"{int((v <= 1.10).sum())}/40", ha='center', fontsize=6)
a.axhline(1.10, color='#d1452f', lw=0.9, ls='--', label='admissible if ≤ 1.10 (needs 32/40)')
a.set_xticks([0, 1], ['local\ngains', 'local\nextended'], fontsize=5.5); a.set_xlim(-0.6, 1.6); a.set_ylabel('RMS misfit ratio vs post')
a.set_title('f  Local states: not admissible', loc='left'); a.legend(loc='upper center', bbox_to_anchor=(0.5, -0.42))

fig.savefig(OUT + '.png', dpi=250, bbox_inches='tight'); fig.savefig(OUT + '.pdf', bbox_inches='tight'); print('ok', {s: len(X[s]) for s in NETS})
