"""DFN of the ISC section (v9, same realisation and window as Figure 4a) with the deterministic fault zones labelled.
a: full 80 m section; b: zoom on the borehole array (same +/-17 m window as Fig. 4a) with intervals and stimulations labelled."""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]
import os, glob, re, pickle, numpy as np, pandas as pd
os.environ.update(BC='edge', SITE_L='80', SITE_DX='0.5', SUB='1', ALPHA='1', BG='1', TSTRUCT='m14', M14_SHIFT='4.0', DSCALE='1', HS1Z='', R_INT='0.5', LINE='1', SS_M='1e-7', RATE_FAC='4', OPEN_MODE='patch',
                  TAPER_R='0', DELTA='80e-6', EV_DIST='1.0', F_CLOSE='0.35', SEG_RULES='1', MATCH_SRC_DP='0', FIT_PROTO='v13', SITE_TAG=os.environ.get('SITE_TAG', '_v9_test'), LAM=os.environ.get('LAM', '5'))
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
import matplotlib.patheffects as pe
import sitesec as Z, concept_campaign as cc
from plot_backbones import segs
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 7, 'axes.linewidth': 0.6})
FIG = str(_ROOT / 'figures_out')
# same realisation as Fig. 4 (lowest RMS against the field dlogD on usable pairs)
P = pd.read_csv(str(_ROOT / 'data') + '/cri_paired_D_v12.csv'); KEYS = list(zip(P.source, P.obs)); U = P.usable.values.astype(bool)
fD = np.where(U, np.log10(P['D1'] / P['D0']).values, np.nan)
R = {int(re.findall(r'_(\d+)\.pkl', f)[0]): pickle.load(open(f, 'rb')) for f in glob.glob(f"{cc.OUT}/site{os.environ['SITE_TAG']}_parts/patch_[0-9]*.pkl")}
def _rms(s):
    L0, L1 = R[s]['links0'], R[s]['snaps']['HS1']['links']; e = [np.log10(L1[k][1] / L0[k][1]) - fD[j] for j, k in enumerate(KEYS) if L0[k][0] and L1[k][0] and U[j]]
    return np.sqrt(np.mean(np.square(e))) if len(e) >= 10 else np.inf
SD = int(os.environ.get('SD', min(R, key=_rms)))
S = Z.setup(SD); net = S['model'].net
zone = net.fr.zone[net.seg_fid]; core = np.asarray(S['core']); bh = np.asarray(S['bh'])
COL = {n: ('#e66101' if n.startswith('S1') else '#2e8b3a') for n in Z.FNAMES}
HS_OF = {v: k for k, v in Z.INJ.items()}
W = {k: net.nodes[net.wells[k]] for k in Z.IVS}; c = np.mean(list(W.values()), 0) + np.array([1.5, 0]); half = 17
LAB = lambda k: k[:-2].upper() + '.' + k[-2:].upper()
fig, ax = plt.subplots(1, 2, figsize=(7.1, 3.75), gridspec_kw=dict(width_ratios=[1, 1], wspace=0.06))
for j, a in enumerate(ax):
    a.add_collection(LineCollection(segs(net, (zone < 0) & ~bh), colors='0.8', lw=0.3, zorder=0))
    for k, n in enumerate(Z.FNAMES):
        a.add_collection(LineCollection(segs(net, (zone == k) & ~core & ~bh), colors=COL[n], lw=0.55, alpha=0.55, zorder=1))
        a.add_collection(LineCollection(segs(net, (zone == k) & core), colors=COL[n], lw=1.6, zorder=2))
    a.set_aspect('equal'); a.set_xticks([]); a.set_yticks([])
    for s_ in a.spines.values(): s_.set_color('0.6')
# fault labels: at the point of each core trace closest to a chosen edge of the view
mid = 0.5 * (net.nodes[net.seg_i] + net.nodes[net.seg_j])
def label_faults(a, x0, x1, y0, y1, inset, fs):
    used = []
    for k, n in enumerate(Z.FNAMES):
        m = (zone == k) & core; pts = mid[m]
        if not len(pts): continue
        ins = pts[(pts[:, 0] > x0 + inset) & (pts[:, 0] < x1 - inset) & (pts[:, 1] > y0 + inset) & (pts[:, 1] < y1 - inset)]
        if not len(ins): continue
        # prefer the end of the trace nearest the left/right edge, avoiding labels already placed
        cand = ins[np.argsort(np.minimum(ins[:, 0] - x0, x1 - ins[:, 0]))]
        p = next((q for q in cand if all(np.hypot(*(q - u)) > 0.12 * (x1 - x0) for u in used)), cand[0]); used.append(p)
        a.text(*p, n, color='k', fontsize=fs, ha='center', va='center', zorder=7)
L = Z.L
BHL = []
for bn, g in Z.IC.assign(bh=Z.IC.interval.str.split('.').str[0]).groupby('bh'):
    r = g.iloc[0]; top = np.array([r.x_top, r.y_top, r.z_top]); bot = np.array([r.x_bot, r.y_bot, r.z_bot]); u = (bot - top) / (r.bottom_m - r.top_m)
    a3, b3 = top - r.top_m * u, top + (g.bottom_m.max() - r.top_m) * u
    BHL.append((bn, np.array([Z._pr(a3)[0], Z._pr(b3)[0]]) + Z.SHIFT))
ax[0].set_xlim(0, L); ax[0].set_ylim(0, L)
from matplotlib.patches import Polygon
import json as _json
def _loop(segs):   # chain unordered segments into one outline
    segs = [np.asarray(q) for q in segs]; pts = [segs[0][0], segs[0][1]]; rest = segs[1:]
    while rest:
        d = [min(np.hypot(*(q[0] - pts[-1])), np.hypot(*(q[1] - pts[-1]))) for q in rest]; i = int(np.argmin(d)); q = rest.pop(i)
        pts.append(q[1] if np.hypot(*(q[0] - pts[-1])) <= np.hypot(*(q[1] - pts[-1])) else q[0])
    return np.array(pts)
for t in _json.load(open(str(_ROOT / 'dfnhm') + '/field/tunnel_section.json')):   # tunnel cross-sections in model coordinates (+SHIFT, as in the model set-up)
    ax[0].add_patch(Polygon(_loop(t['segs']) + Z.SHIFT, closed=True, fc='0.55', ec='k', lw=0.6, zorder=5))
ax[0].add_patch(plt.Rectangle((c[0] - half, c[1] - half), 2 * half, 2 * half, fill=False, ec='k', lw=0.8, zorder=6))
label_faults(ax[0], 0, L, 0, L, 3, 7)
ax[0].plot([4, 24], [4, 4], 'k', lw=1.5); ax[0].text(14, 5.2, '20 m', ha='center', fontsize=6.5)
ax[0].set_title(f'a  DFN section, one realisation ({SD})', loc='left', fontsize=7.5, weight='bold')
# b: zoom
b = ax[1]; x0, x1, y0, y1 = c[0] - half, c[0] + half, c[1] - half, c[1] + half; b.set_xlim(x0, x1); b.set_ylim(y0, y1)
label_faults(b, x0, x1, y0, y1, 1.2, 7.5)
for k, p in W.items():
    st = k in HS_OF
    b.plot(*p, '*' if st else 'o', ms=8 if st else 3.2, mfc='#ffd23f' if st else 'white', mec='k', mew=0.5, zorder=8)
    t = LAB(k) + (f'\n{HS_OF[k]}' if st else '')
    off = {'prp2p2': (-6, 7), 'prp1p3': (4, -7), 'inj2p4': (-36, -2)}.get(k, (4, 2))
    b.annotate(t, p, xytext=off, textcoords='offset points', fontsize=4.8, zorder=9, linespacing=0.9, weight='bold' if st else 'normal',
               path_effects=[pe.withStroke(linewidth=1.6, foreground='white')])
b.plot([x0 + 1.5, x0 + 6.5], [y1 - 2] * 2, 'k', lw=1.5); b.text(x0 + 4, y1 - 3.3, '5 m', ha='center', va='top', fontsize=6)
b.set_title('b  Zoom: fault zones, intervals, stimulations', loc='left', fontsize=7.5, weight='bold')
hs = [plt.matplotlib.patches.Patch(fc='0.55', ec='k', lw=0.6), plt.Line2D([], [], color='#e66101', lw=1.6), plt.Line2D([], [], color='#2e8b3a', lw=1.6), plt.Line2D([], [], color='0.5', lw=0.6, alpha=0.6),
      plt.Line2D([], [], color='0.8', lw=0.6),
      plt.Line2D([], [], marker='*', ls='none', mfc='#ffd23f', mec='k', ms=7), plt.Line2D([], [], marker='o', ls='none', mfc='white', mec='k', ms=3.5)]
fig.legend(hs, ['tunnel (section)', 'S1 fault-zone core', 'S3 fault-zone core', 'damage fractures (thin, zone colour)', 'background fractures',
                'injection interval (stimulation)', 'monitoring interval'],
           loc='lower center', ncol=4, fontsize=6, frameon=False, bbox_to_anchor=(0.5, -0.01), handlelength=1.6, columnspacing=1.2)
fig.subplots_adjust(left=0.01, right=0.99, top=0.93, bottom=0.12)
for e in ('png', 'pdf'): fig.savefig(f'{FIG}/dfn_faults_v9.{e}', dpi=300, bbox_inches='tight', pad_inches=0.03)
print('seed', SD)
