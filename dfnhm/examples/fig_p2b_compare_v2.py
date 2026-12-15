"""Phase 2b key figures for both conceptual models (M-B = corrected v13, v15 = M-A). DESCRIPTIVE presentation of frozen results
(tags p2b-mb-results-20261214, p2b-v15-results-20261215) and of the held-out diagnostics (p2b_*_diag_heldout.py).
Writes figures_out/p2b_fig1..5_*.png (asserts they do not exist).
v2: re-draws figs 1, 2 and 5 only (scorecard text spacing, colour bar position, legend position); figs 3-4 unchanged from v1."""
import os, sys, json, glob, pickle, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H)
FO = os.path.join(H, 'figures_out'); COL = {'mb': '#8e44ad', 'v15': '#2a6fdb'}; LAB = {'mb': 'M-B (corrected v13)', 'v15': 'v15 (log-conditioned)'}
plt.rcParams.update({'font.size': 9, 'axes.edgecolor': '#8a8a8a', 'axes.linewidth': 0.7, 'axes.titleweight': 'bold', 'axes.titlesize': 10,
                     'xtick.color': '#444444', 'ytick.color': '#444444', 'axes.spines.top': False, 'axes.spines.right': False})
def out(name):
    p = os.path.join(FO, name); assert not os.path.exists(p), p; return p
S = {m: json.load(open(os.path.join(FO, f'p2_{m}_summary.json'))) for m in COL}
D = {m: json.load(open(os.path.join(H, 'out', f'p2_{m}_diag', 'heldout_rows.json'))) for m in COL}
NAMES = list(S['mb']['elements'])

# ---- Fig 1: A2 scorecard: fitted and held-out RMS per network
fig, ax = plt.subplots(1, 2, figsize=(10, 3.8), gridspec_kw=dict(width_ratios=[2.2, 1]))
for j, m in enumerate(COL):
    f = S[m]['fits']; ks = list(f); x = np.arange(len(ks)) + (0 if m == 'mb' else len(S['mb']['fits']) + 1)
    ax[0].scatter(x, [f[k]['fitted_rms'] for k in ks], s=28, facecolor='white', edgecolor=COL[m], lw=1.4, zorder=3, label=f'{LAB[m]}: fitted')
    ax[0].scatter(x, [f[k]['heldout_rms'] for k in ks], s=34, color=COL[m], zorder=3, label=f'{LAB[m]}: held-out')
    for xi, k in zip(x, ks): ax[0].plot([xi, xi], [f[k]['fitted_rms'], f[k]['heldout_rms']], color=COL[m], lw=0.8, alpha=0.5)
    ax[0].hlines(np.median([f[k]['heldout_rms'] for k in ks]), x[0] - 0.4, x[-1] + 0.4, color=COL[m], lw=2, ls='-', alpha=0.8)
    for xi, k in zip(x, ks): ax[0].text(xi, 0.55, f'r{k}', ha='center', fontsize=7, color='#555555', rotation=90)
ax[0].axhline(1.5, color='#d1452f', lw=1, ls='--'); ax[0].text(ax[0].get_xlim()[1], 1.52, ' A2 limit 1.5', color='#d1452f', fontsize=8, va='bottom', ha='right')
ax[0].axhline(1.35, color='#888888', lw=0.8, ls=':'); ax[0].text(ax[0].get_xlim()[1], 1.33, 'frozen v13 1.35 ', color='#666666', fontsize=7, va='top', ha='right')
ax[0].set_ylim(0.4, 2.8); ax[0].set_xticks([]); ax[0].set_ylabel('whitened RMS (best fit per network)')
ax[0].set_title('a  Fit and held-out misfit per admissible network (bar = median held-out)', loc='left'); ax[0].legend(fontsize=7, frameon=False, loc='upper left', ncol=2)
rows = [('(a) admissible ≥ 10', lambda s: (len(s['admissible']), len(s['admissible']) >= 10), '{:d}'),
        ('(b) twin coverage ≥ 0.70', lambda s: (s['twin']['coverage_80'], s['twin']['VALID']), '{:.2f}'),
        ('(c) median held-out ≤ 1.5', lambda s: (float(np.median([v['heldout_rms'] for v in s['fits'].values()])), float(np.median([v['heldout_rms'] for v in s['fits'].values()])) <= 1.5), '{:.2f}')]
ax[1].axis('off'); ax[1].set_title('b  A2 acceptance criteria', loc='left')
for i, (lab, fn, fmt) in enumerate(rows):
    y = 0.8 - 0.22 * i; ax[1].text(0.0, y, lab, fontsize=8.5, transform=ax[1].transAxes)
    for j, m in enumerate(COL):
        v, ok = fn(S[m]); ax[1].text(0.74 + 0.2 * j, y, fmt.format(v) + ('  ✓' if ok else '  ✗'), color='#2e8b3a' if ok else '#d1452f', fontsize=9, fontweight='bold', transform=ax[1].transAxes, ha='center')
for j, m in enumerate(COL): ax[1].text(0.74 + 0.2 * j, 0.97, m.upper().replace('MB', 'M-B'), color=COL[m], fontweight='bold', ha='center', transform=ax[1].transAxes)
ax[1].text(0.0, 0.08, 'Neither model passes all three: under A2 both are\nsensitivity cases; A2 does not say what follows.', fontsize=8, color='#444444', transform=ax[1].transAxes)
fig.tight_layout(); fig.savefig(out('p2b_fig1_scorecard_v2.png'), dpi=200); plt.close(fig)

# ---- Fig 2: held-out residual map
keys = None
fig, ax = plt.subplots(1, 2, figsize=(10, 5.2), sharey=True, gridspec_kw=dict(width_ratios=[10, 8]))
norm = TwoSlopeNorm(vmin=-7.5, vcenter=0, vmax=7.5)
for j, m in enumerate(COL):
    d = D[m]; nets = list(d)
    if keys is None:
        keys = [(r['pair'], r['feat']) for r in d[nets[0]]['heldout']]
        tot = {k: 0.0 for k in keys}
        for mm in COL:
            for v in D[mm].values():
                for r in v['heldout']: tot[(r['pair'], r['feat'])] += r['r'] ** 2
        keys = sorted(keys, key=lambda k: -tot[k])
    M = np.array([[{(r['pair'], r['feat']): r['r'] for r in d[n]['heldout']}[k] for n in nets] for k in keys])
    im = ax[j].imshow(M, cmap='RdBu_r', norm=norm, aspect='auto')
    for (i, jj), v in np.ndenumerate(M):
        if abs(v + 7.02) < 0.02: ax[j].text(jj, i, '∅', ha='center', va='center', fontsize=9, color='white', fontweight='bold')
        elif abs(v) >= 2: ax[j].text(jj, i, f'{v:.0f}', ha='center', va='center', fontsize=6.5, color='white' if abs(v) > 4 else '#222222')
    ax[j].set_xticks(range(len(nets))); ax[j].set_xticklabels([f'r{n}' for n in nets], fontsize=7)
    ax[j].set_title(f"{'ab'[j]}  {LAB[m]}", loc='left', color=COL[m])
    for s in ax[j].spines.values(): s.set_visible(False)
lbl = {'logdp': 'pressure', 'logS': 'storativity', 'logT': 'transmissivity'}
ax[0].set_yticks(range(len(keys))); ax[0].set_yticklabels([f"{p.replace('>', ' → ').upper()}  {lbl[f]}" for p, f in keys], fontsize=7)
cax = fig.add_axes([0.885, 0.25, 0.012, 0.5]); cb = fig.colorbar(im, cax=cax); cb.set_label('whitened residual (model − field)'); cb.outline.set_visible(False)
fig.suptitle('Held-out data residuals at each network’s best fit (∅ = model predicts no response; numbers where |r| ≥ 2)', x=0.01, ha='left', fontweight='bold', fontsize=10)
fig.subplots_adjust(left=0.24, right=0.86, top=0.9, bottom=0.08, wspace=0.05); fig.savefig(out('p2b_fig2_heldout_residuals_v2.png'), dpi=200); plt.close(fig)

# ---- Fig 5: the INJ1-1 -> PRP1-1 field response and geometry
import run_inv1_field as R
F = pd.read_csv(os.path.join(R.DATA, 'cri_paired_D_v12.csv')); diag = pickle.load(open(os.path.join(R.DATA, 'rawcri_v12', 'v12_diag.pkl'), 'rb'))
G = json.load(open(os.path.join(H, '..', 'field', 'site_geom.json'))); OP = G['interval_offplane']
fig, ax = plt.subplots(1, 2, figsize=(10, 3.9))
for o, c in [('prp1p1', '#d1452f'), ('prp1p2', '#e66101'), ('inj1p3', '#9a9a9a'), ('inj1p4', '#9a9a9a'), ('prp1p3', '#9a9a9a'), ('inj2p3', '#9a9a9a')]:
    g = diag.get((f'inj1p1-{o}', 'pre'))
    if not g: continue
    tb, pb = np.asarray(g['tb'], float), np.asarray(g['pb'], float); ok = (tb > 0) & np.isfinite(pb) & (pb > 0)
    r = F[(F.source == 'inj1p1') & (F.obs == o)].iloc[0]
    ax[0].loglog(tb[ok] / 3600, pb[ok], color=c, lw=2 if c != '#9a9a9a' else 1, label=f"{o.upper()}  (r = {r.r:.1f} m, off-section {OP[o]:+.1f} m)")
ax[0].axhline(R.I.DP_NOISE_KPA, color='#888888', ls=':', lw=0.8); ax[0].text(ax[0].get_xlim()[0] * 1.1, R.I.DP_NOISE_KPA * 1.1, 'noise 0.5 kPa', fontsize=7, color='#666666')
ax[0].set_xlabel('time since injection start (h)'); ax[0].set_ylabel('pressure response (kPa)'); ax[0].legend(fontsize=6.8, frameon=False, loc='upper left')
ax[0].set_title(f"a  Field: INJ1-1 injection (off-section {OP['inj1p1']:+.1f} m)", loc='left')
ks = [k for k in OP if not k.startswith('sbh')]; ks = sorted(ks, key=lambda k: OP[k]); y = np.arange(len(ks))
cols = ['#d1452f' if k in ('inj1p1', 'prp1p1') else '#9a9a9a' for k in ks]
ax[1].barh(y, [OP[k] for k in ks], color=cols, height=0.7); ax[1].axvline(0, color='#2a6fdb', lw=2)
ax[1].text(0.1, len(ks) - 0.6, '2D modelling section', color='#2a6fdb', fontsize=8, fontweight='bold')
ax[1].set_yticks(y); ax[1].set_yticklabels([k.upper() for k in ks], fontsize=6.5); ax[1].set_xlabel('distance from the modelling section (m)')
ax[1].set_title('b  Intervals projected onto the section', loc='left')
fig.tight_layout(); fig.savefig(out('p2b_fig5_inj1p1_prp1p1_v2.png'), dpi=200); plt.close(fig)
print('done')
