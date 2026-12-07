"""Pair pattern, field vs v9 vs v12 (7 Dec 2026; earlier copy: v9 vs v11) (7 Dec 2026, copy of fig_pair_pattern_v7_v9Ub.py) (6 Dec 2026). Visualises the existing 'pair rho' statistic (Spearman of the ensemble-median
dlog D per usable interval pair vs field, compare_versions.py); no new statistic.
Top: 2D section with the 23 usable interval pairs (source -> observer) drawn as arcs coloured by dlog D after HS1: field, v7 median, v9-U(b) median.
Bottom: field vs model median per pair (16-84 % over realisations), 1:1 line, Spearman rho.
Realisations 27-50 for both models. usage (from dfnhm/examples): python3 fig_pair_pattern_v7_v9Ub.py <out stem>"""
import os, sys, glob, re, pickle, warnings, numpy as np
os.environ.update(dict(SITE_L='80', SITE_DX='0.5', SUB='1', R_INT='0.5', SS_M='1e-7', FIT_WINDOWS='1', TAPER_R='0', SEG_RULES='1', BC='edge', MATCH_SRC_DP='0',
                       FIT_PROTO='v13', TSTRUCT='m14', DSCALE='1', HS1Z='', M14_SHIFT='4.0', RATE_FAC='4.0', LINE='1', LAM='5', OPEN_MODE='patch', TAG='_ppfig'))
OUTSTEM = sys.argv[1]; sys.argv = ['x']; warnings.filterwarnings('ignore')
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch
from scipy.stats import spearmanr
import sitesec as Z, analyse_v7 as V
plt.rcParams.update({'font.size': 7, 'font.family': 'DejaVu Sans', 'axes.linewidth': 0.8, 'axes.edgecolor': '#8a8a8a'})
OUT = 'out/concept_campaign'
def load(tag, mode):
    R = {}
    for f in glob.glob(f'{OUT}/site{tag}_parts/{mode}_[0-9]*.pkl'):
        s = int(re.findall(r'_(\d+)\.pkl', f)[0])
        if 27 <= s <= 50: R[s] = pickle.load(open(f, 'rb'))
    return R
U, fD = V.U, V.fD; KU = [k for k, u in zip(V.K, U) if u]
MODELS = (('v9', '_v9_test', 'patch', '#257de0'), ('v12', '_v12_test', 'patch', '#d62728'))
M = {}
for nm, tag, mode, c in MODELS:
    R = load(tag, mode); A = V.arr(R, sorted(R), 'HS1', 1)[:, U]
    med = np.nanmedian(A, 0); lo, hi = np.nanpercentile(A, [16, 84], 0); ok = np.isfinite(med)
    r = spearmanr(med[ok], fD[U][ok])[0]; M[nm] = dict(c=c, med=med, lo=lo, hi=hi, ok=ok, rho=r, n=len(R))
    print(nm, 'realisations', len(R), 'pairs with model value', int(ok.sum()), 'rho', round(r, 3))
XY = Z.XY; cores = Z.cores()
USED = sorted({k for pr in KU for k in pr}); P = np.array([XY[k] for k in USED]); c0 = 0.5 * (P.max(0) + P.min(0)); half = 0.5 * (P.max(0) - P.min(0)).max() + 2.5
LAB = lambda k: f'{k[:3].upper()}{k[3]}.{k[5]}'
OFF = {k: (0.5, 0.4, 'left') for k in USED}
OFF.update(prp2p2=(-0.5, 0.5, 'right'), prp1p3=(0.5, -1.2, 'left'), prp3p2=(0.5, 0.4, 'left'), inj2p3=(-0.6, 0.3, 'right'), inj2p2=(-0.6, 0.3, 'right'), inj2p4=(-0.6, 0.4, 'right'))
cm = plt.get_cmap('RdBu_r'); VM = 1.5; nrm = plt.Normalize(-VM, VM)
fig = plt.figure(figsize=(180 / 25.4, 128 / 25.4))
gs = fig.add_gridspec(2, 6, height_ratios=[1.0, 0.78], hspace=0.32, wspace=0.9, left=0.06, right=0.92, top=0.95, bottom=0.08)
maps = [fig.add_subplot(gs[0, 2 * i:2 * i + 2]) for i in range(3)]
def draw(a, vals, title):
    for n, fam, p0, p1, *_ in cores:
        a.plot([p0[0], p1[0]], [p0[1], p1[1]], c='0.82' if fam == 'S1' else '0.9', lw=2.2 if fam == 'S1' else 1.6, zorder=0, solid_capstyle='butt')
    for (s, o), v in zip(KU, vals):
        p, q = np.array(XY[s]), np.array(XY[o])
        kw = dict(connectionstyle='arc3,rad=0.18', arrowstyle='-|>', mutation_scale=5, shrinkA=2.5, shrinkB=2.5, zorder=2)
        if np.isfinite(v): a.add_patch(FancyArrowPatch(p, q, color=cm(nrm(v)), lw=1.3, **kw))
        else: a.add_patch(FancyArrowPatch(p, q, color='0.6', lw=0.7, ls=(0, (2, 1.5)), **kw))
    used = {k for pr in KU for k in pr}
    for k in Z.IVS:
        if k not in used: continue
        a.plot(*XY[k], 'o', ms=3.2, mfc='white', mec='0.2', mew=0.7, zorder=3)
        if title.startswith('field'): dx, dy, ha = OFF[k]; a.text(XY[k][0] + dx, XY[k][1] + dy, LAB(k), fontsize=4.8, color='0.3', ha=ha, zorder=4)
    a.set_xlim(c0[0] - half, c0[0] + half); a.set_ylim(c0[1] - half, c0[1] + half); a.set_aspect('equal'); a.set_xticks([]); a.set_yticks([])
    a.set_title(title, fontsize=7.5)
draw(maps[0], fD[U], 'field')
for a, nm in zip(maps[1:], M): draw(a, np.where(M[nm]['ok'], M[nm]['med'], np.nan), f"{nm} (median, ρ = {M[nm]['rho']:+.2f})")
maps[0].plot([c0[0] - half + 1, c0[0] - half + 6], [c0[1] - half + 1] * 2, c='k', lw=1.2); maps[0].text(c0[0] - half + 3.5, c0[1] - half + 1.5, '5 m', ha='center', fontsize=5.5)
cb = fig.colorbar(plt.cm.ScalarMappable(norm=nrm, cmap=cm), ax=maps, fraction=0.025, pad=0.01, aspect=22); cb.set_label('Δlog D after HS1', fontsize=6.5); cb.ax.tick_params(labelsize=6)
sc = [fig.add_subplot(gs[1, 1:3]), fig.add_subplot(gs[1, 3:5])]
maps[2].plot([], [], c='0.6', lw=0.7, ls=(0, (2, 1.5)), label='no model D\n(not detected or not fitted)'); maps[2].legend(loc='lower left', fontsize=5.5, frameon=False, handlelength=1.8)
lim = (-1.0, 1.9)
for a, nm in zip(sc, M):
    m = M[nm]; ok = m['ok']
    a.plot(lim, lim, c='0.75', lw=0.7, zorder=0); a.axhline(0, c='0.88', lw=0.6, zorder=0); a.axvline(0, c='0.88', lw=0.6, zorder=0)
    a.errorbar(fD[U][ok], m['med'][ok], yerr=[m['med'][ok] - m['lo'][ok], m['hi'][ok] - m['med'][ok]], fmt='o', ms=3.2, mfc=m['c'], mec='white', mew=0.4, ecolor=m['c'], elinewidth=0.6, alpha=0.9, capsize=0)
    a.set_xlim(lim); a.set_ylim(lim); a.set_aspect('equal')
    a.set_xlabel('field Δlog D'); a.set_ylabel(f'{nm} Δlog D (median)')
    a.text(0.04, 0.96, f"ρ = {m['rho']:+.2f}\n{int(ok.sum())} of {len(ok)} pairs", transform=a.transAxes, va='top', fontsize=6.5)
    for sp in ('top', 'right'): a.spines[sp].set_visible(False)
for a, l in zip(maps + sc, 'abcde'): a.text(-0.06, 1.06, l + '.', transform=a.transAxes, fontweight='bold', fontsize=9, va='bottom')
fig.savefig(OUTSTEM + '.png', dpi=300); fig.savefig(OUTSTEM + '.pdf')
