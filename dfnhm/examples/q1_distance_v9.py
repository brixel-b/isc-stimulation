"""Q1 (post-hoc, definitions logged 3 Dec 2026 19:35 before computing): dlogD vs distance of each link from the stimulated intervals.
d_link = min 3D distance between the straight source-monitoring line (interval midpoints) and any stimulated interval segment
(INJ1.P1-P5, INJ2.P1); links with a stimulated endpoint form a separate group. Field Theis v1.3 (23 usable links) vs per-link ensemble
median of v9 held-out networks 27-50 (real zones) and C1 (misplaced zone)."""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]
import glob, re, pickle, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.stats import spearmanr, mannwhitneyu
import analyse_v7 as V
BLK, BLU, ORG, INK2 = '#1a1a1a', '#257de0', '#f47230', '#6b6b6b'
plt.rcParams.update({'font.size': 7.5, 'axes.linewidth': 0.6, 'axes.edgecolor': INK2, 'legend.frameon': False, 'axes.spines.top': False, 'axes.spines.right': False})
IC = pd.read_csv(_ROOT / 'data' / 'ISC_interval_coordinates.csv'); IC['key'] = IC.interval.str.lower().str.replace('.', '', regex=False); IC = IC.set_index('key')
STIM = ['inj1p1', 'inj1p2', 'inj1p3', 'inj1p4', 'inj1p5', 'inj2p1']
def seg(k): r = IC.loc[k]; return np.array([r.x_top, r.y_top, r.z_top], float), np.array([r.x_bot, r.y_bot, r.z_bot], float)
def mid(k): r = IC.loc[k]; return np.array([r.x_mid, r.y_mid, r.z_mid], float)
def segdist(p1, q1, p2, q2, n=400):   # min distance between two 3D segments (dense sampling, mm precision at these lengths)
    t = np.linspace(0, 1, n)[:, None]; A = p1 + t * (q1 - p1); B = p2 + t * (q2 - p2); return float(np.min(np.linalg.norm(A[:, None] - B[None], axis=2)))
def load(tag, mode): return {int(re.findall(r'_(\d+)\.pkl', f)[0]): pickle.load(open(f, 'rb')) for f in glob.glob(f'out/concept_campaign/site{tag}_parts/{mode}_[0-9]*.pkl')}
rows = []
for j, (src, obs) in enumerate(V.K):
    ends = src in STIM or obs in STIM
    d = 0.0 if ends else min(segdist(mid(src), mid(obs), *seg(s)) for s in STIM)
    rows.append(dict(source=src, obs=obs, usable=bool(V.U[j]), endpoint_stim=ends, d_link=d, field=V.fD[j]))
L = pd.DataFrame(rows)
for tag, mode, nm in (('_v9_test', 'patch', 'v9'), ('_v9_testC1', 'patch_mis', 'C1')):
    R = load(tag, mode); A = V.arr(R, sorted(R), 'HS1', 1); n = np.sum(np.isfinite(A), 0)
    L[nm] = np.where(n >= 1, np.nanmedian(np.where(np.isfinite(A), A, np.nan), 0) if True else 0, np.nan); L[nm + '_n'] = n   # as logged: finite medians; n shown
L.to_csv('out/concept_campaign/q1_distance.csv', index=False)
U = L[L.usable]; out = []
for c in ('field', 'v9', 'C1'):
    a, b = U[U.endpoint_stim][c].dropna(), U[~U.endpoint_stim][c].dropna(); far = U[~U.endpoint_stim].dropna(subset=[c])
    r = spearmanr(far.d_link, far[c]) if len(far) >= 4 else (np.nan, np.nan)
    out.append(f'{c}: endpoint stimulated median {a.median():+.2f} (n {len(a)}); other links median {b.median():+.2f} (n {len(b)}), Mann-Whitney p {mannwhitneyu(a, b)[1]:.2g}; '
               f'rho(dlogD, d_link) on other links {r[0]:+.2f} (p {r[1]:.2g}); other links range d {far.d_link.min():.1f}-{far.d_link.max():.1f} m')
print('\n'.join(out)); open('out/concept_campaign/q1_distance.txt', 'w').write('\n'.join(out) + '\n')
fig, ax = plt.subplots(1, 3, figsize=(7.4, 2.6), sharey=True, gridspec_kw=dict(wspace=0.1, width_ratios=[1, 0.25, 1]))
for c, col, mk, nm in (('field', BLK, 'o', 'field (Theis v1.3)'), ('v9', BLU, 's', 'targeted zones'), ('C1', ORG, '^', 'control: other fault zone')):
    e = U[U.endpoint_stim].dropna(subset=[c]); f = U[~U.endpoint_stim].dropna(subset=[c]); jit = {'field': -0.2, 'v9': 0, 'C1': 0.2}[c]
    ea = (e[c + '_n'] >= 5).values if c != 'field' else np.ones(len(e), bool)
    ax[1].scatter(np.full(ea.sum(), jit) + 0.0, e[c][ea], s=14, marker=mk, facecolor='white' if c == 'field' else col, edgecolor=col, lw=0.7)
    ax[1].scatter(np.full((~ea).sum(), jit) + 0.05, e[c][~ea], s=9, marker=mk, facecolor='none', edgecolor=col, lw=0.5, alpha=0.6)
    if False: ax[1].scatter(np.full(len(e), jit) + np.random.default_rng(1).uniform(-0.06, 0.06, len(e)), e[c], s=14, marker=mk, facecolor='white' if c == 'field' else col, edgecolor=col, lw=0.7)
    fa = (f[c + '_n'] >= 5).values if c != 'field' else np.ones(len(f), bool)
    ax[2].scatter(f.d_link[fa], f[c][fa], s=16, marker=mk, facecolor='white' if c == 'field' else col, edgecolor=col, lw=0.7, label=nm)
    ax[2].scatter(f.d_link[~fa], f[c][~fa], s=10, marker=mk, facecolor='none', edgecolor=col, lw=0.5, alpha=0.6)
    for _, r in f.iterrows():
        if c == 'field': ax[2].annotate(f'{r.source}→{r.obs}', (r.d_link, r[c]), fontsize=4.5, color=INK2, xytext=(2, 2), textcoords='offset points')
ax[0].axis('off'); ax[0].text(0, 0.5, 'Δlog D per interval pair\n\nfield: 23 usable interval pairs (Theis v1.3)\nmodel: median over held-out realisations 27–50\n(filled: ≥ 5 fitted realisations; open: 1–4)\n\nleft: links with a stimulated source or\nmonitoring interval (d = 0)\nright: other links vs minimum distance of the\nsource–monitoring line to a stimulated interval', fontsize=6, va='center', transform=ax[0].transAxes)
ax[1].set_xticks([]); ax[1].set_xlabel('endpoint\nstimulated'); ax[1].set_ylabel('Δlog D'); ax[1].axhline(0, color='0.85', lw=0.5); ax[1].yaxis.set_tick_params(labelleft=True)
ax[2].axhline(0, color='0.85', lw=0.5); ax[2].set_xlabel('distance of interval pair to nearest stimulated interval (m)'); ax[2].legend(fontsize=6, loc='upper right')
for e in ('png', 'pdf'): fig.savefig(str(_ROOT / 'figures_out') + f'/q1_dlogD_vs_distance.{e}', dpi=250, bbox_inches='tight')
print(L[L.usable][['source', 'obs', 'endpoint_stim', 'd_link', 'field', 'v9', 'v9_n', 'C1', 'C1_n']].round(2).to_string(index=False))
