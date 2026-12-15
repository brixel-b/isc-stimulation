"""Phase 2b key figures for both conceptual models (M-B = corrected v13, v15 = M-A). DESCRIPTIVE presentation of frozen results
(tags p2b-mb-results-20261214, p2b-v15-results-20261215) and of the held-out diagnostics (p2b_*_diag_heldout.py).
Writes figures_out/p2b_fig1..5_*.png (asserts they do not exist).
v3: re-draws fig 5 only (noise label moved clear of the legend). v2: re-draws figs 1, 2 and 5 only (scorecard text spacing, colour bar position, legend position); figs 3-4 unchanged from v1."""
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
ax[0].axhline(R.I.DP_NOISE_KPA, color='#888888', ls=':', lw=0.8); ax[0].text(0.02, R.I.DP_NOISE_KPA * 0.75, 'noise 0.5 kPa', fontsize=7, color='#666666', va='top')
ax[0].set_xlabel('time since injection start (h)'); ax[0].set_ylabel('pressure response (kPa)'); ax[0].legend(fontsize=6.8, frameon=False, loc='upper left')
ax[0].set_title(f"a  Field: INJ1-1 injection (off-section {OP['inj1p1']:+.1f} m)", loc='left')
ks = [k for k in OP if not k.startswith('sbh')]; ks = sorted(ks, key=lambda k: OP[k]); y = np.arange(len(ks))
cols = ['#d1452f' if k in ('inj1p1', 'prp1p1') else '#9a9a9a' for k in ks]
ax[1].barh(y, [OP[k] for k in ks], color=cols, height=0.7); ax[1].axvline(0, color='#2a6fdb', lw=2)
ax[1].text(0.1, len(ks) - 0.6, '2D modelling section', color='#2a6fdb', fontsize=8, fontweight='bold')
ax[1].set_yticks(y); ax[1].set_yticklabels([k.upper() for k in ks], fontsize=6.5); ax[1].set_xlabel('distance from the modelling section (m)')
ax[1].set_title('b  Intervals projected onto the section', loc='left')
fig.tight_layout(); fig.savefig(out('p2b_fig5_inj1p1_prp1p1_v3.png'), dpi=200); plt.close(fig)
print('done')
