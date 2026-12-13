"""v2: intensity panels show the GENERATED network (before removal of isolated clusters; compare with the log target) and the
KEPT flow network; maps show the kept network. Figure: v13 vs v15 fracture networks (geometry only) for networks 27, 31, 33, plus orientation and near-fault intensity against the
log-derived inputs. Data: out/v15_dfn_preview/*.npz (v15_dfn_preview_extract.py), field_analysis/gen_v15/out."""
import os, sys, json, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
H = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(H, 'out', 'v15_dfn_preview'); OUT = os.path.join(H, 'figures_out', 'v15_dfn_preview_2')
assert not os.path.exists(OUT + '.png')
G = os.path.join(H, '..', '..', 'field_analysis', 'gen_v15', 'out')
SP = dict(color='#8a8a8a', lw=0.7); C13, C15 = '#8e44ad', '#2a6fdb'; CS1, CS3 = '#e66101', '#2e8b3a'
FAM = ['S1', 'S1', 'S1', 'S1', 'S3', 'S3']
def style(ax):
    for s in ax.spines.values(): s.set_color(SP['color']); s.set_linewidth(SP['lw'])
    ax.tick_params(colors='#555555', labelsize=7, width=0.6)
seeds = [27, 31, 33]; dat = {(v, s): np.load(os.path.join(D, f'{v}_r{s}_3.npz')) for v in ('v13', 'v15') for s in seeds}
iv = dat[('v13', 27)]['ivseg']; lo, hi = iv.reshape(-1, 2).min(0) - 12, iv.reshape(-1, 2).max(0) + 12
fig = plt.figure(figsize=(7.2, 8.6)); gs = fig.add_gridspec(3, 3, height_ratios=[1, 1, 0.8], hspace=0.32, wspace=0.12)
for r, v in enumerate(('v13', 'v15')):
    for c, s in enumerate(seeds):
        ax = fig.add_subplot(gs[r, c]); d = dat[(v, s)]; xy = d['xy']; f = d['fault']; bh = d['bh']; nat = ~f & ~bh
        seal = nat & ~d['cond']; con = nat & d['cond']
        ax.add_collection(LineCollection(xy[seal].reshape(-1, 2, 2), colors='#c9c9c9', lw=0.5))
        ax.add_collection(LineCollection(xy[con].reshape(-1, 2, 2), colors='#1f3a5f', lw=0.55))
        for k in np.where(f)[0]: ax.plot(xy[k, [0, 2]], xy[k, [1, 3]], color=CS1 if FAM[d['zone'][k]] == 'S1' else CS3, lw=1.6, solid_capstyle='butt')
        ax.add_collection(LineCollection(d['ivseg'].reshape(-1, 2, 2), colors='k', lw=1.4))
        ax.set_xlim(lo[0], hi[0]); ax.set_ylim(lo[1], hi[1]); ax.set_aspect('equal'); ax.set_xticks([]); ax.set_yticks([]); style(ax)
        ax.set_title(f'{v} · network {s} (flow network)', fontsize=8, fontweight='bold', pad=3)
        ax.text(0.02, 0.02, f"{int(con.sum())} conducting" + (f", {int(seal.sum())} sealed" if seal.any() else '') + f"\n{int(d['n_conn'])}/{int(d['n_iv'])} intervals in main cluster\n({len(d['gen_xy'])} generated)",
                transform=ax.transAxes, fontsize=6, va='bottom', bbox=dict(fc='white', ec='none', alpha=0.85, pad=1.5))
        if r == 0 and c == 0:
            ax.plot([], [], color='#1f3a5f', lw=1, label='conducting'); ax.plot([], [], color='#c9c9c9', lw=1, label='sealed (no flow)')
            ax.plot([], [], color=CS1, lw=1.6, label='S1 fault'); ax.plot([], [], color=CS3, lw=1.6, label='S3 fault'); ax.plot([], [], color='k', lw=1.4, label='packed intervals')
fig.legend(loc='upper center', ncol=5, fontsize=6.5, frameon=False, bbox_to_anchor=(0.5, 0.935), handlelength=1.4)
# (g) orientation of conducting non-fault traces vs logs (length-weighted model; Terzaghi x section-weighted logs, open fractures)
P = pd.read_csv(os.path.join(G, 'picks_projected.csv')); P = P[P.type == 'Fracture']; bins = np.arange(0, 181, 15); cen = bins[:-1] + 7.5
ax = fig.add_subplot(gs[2, 0]); style(ax)
h = np.histogram(P.ang, bins, weights=P.w * P.sx)[0]; ax.bar(cen, h / h.sum(), width=13, color='#d9d9d9', label='logs (open)')
for v, col in (('v13', C13), ('v15', C15)):
    A, W = [], []
    for s in seeds:
        d = dat[(v, s)]; m = ~d['fault'] & ~d['bh'] & d['cond']; x = d['xy'][m]; A.append(np.degrees(np.arctan2(x[:, 2] - x[:, 0], x[:, 3] - x[:, 1])) % 180); W.append(np.hypot(x[:, 2] - x[:, 0], x[:, 3] - x[:, 1]))
    hh = np.histogram(np.concatenate(A), bins, weights=np.concatenate(W))[0]; ax.plot(cen, hh / hh.sum(), '-o', color=col, ms=3, lw=1.2, label=v)
ax.set_xlabel('trace angle in section (°)', fontsize=7); ax.set_ylabel('share of conducting length', fontsize=7); ax.set_xticks([0, 60, 120, 180])
ax.set_title('Orientation', fontsize=8, fontweight='bold'); ax.legend(fontsize=6, frameon=False)
# (h, i) conducting P21 vs distance to the nearest fault of each family (model, raster areas) vs log target (open, truncation-corrected)
F = json.load(open(os.path.join(G, 'dz_fit.json'))); fb, fd = (0.15 / 1) ** 0.3, (0.15 / 0.5) ** 0.5
edges = np.array([0, 0.5, 1, 2, 3, 5, 8]); mid = 0.5 * (edges[1:] + edges[:-1])
def prof(d, fam, gen=False):
    if gen:
        d = dict(L=d['L'], xy=d['gen_xy'], fault=d['gen_fault'], zone=d['gen_zone'], bh=np.zeros(len(d['gen_xy']), bool),
                 cond=(np.ones(len(d['gen_xy']), bool) if 'v13' in str(d.get('ver', '')) else ~d['gen_sealed']))
    L = float(d['L']); g = np.arange(0.125, L, 0.25); X, Y = np.meshgrid(g, g); pts = np.c_[X.ravel(), Y.ravel()]
    cores = [(d['xy'][k], FAM[d['zone'][k]]) for k in np.where(d['fault'])[0]]
    def dist(Pp):
        out = np.full((len(Pp), 2), np.inf)
        for c, fm in cores:
            a, b = c[:2], c[2:]; ab = b - a; t = np.clip(((Pp - a) @ ab) / (ab @ ab), 0, 1); dd = np.hypot(*(Pp - (a + t[:, None] * ab)).T)
            j = 0 if fm == 'S1' else 1; out[:, j] = np.minimum(out[:, j], dd)
        return out
    dg = dist(pts); near = (dg[:, 0] < dg[:, 1]) if fam == 'S1' else (dg[:, 1] <= dg[:, 0]); dgf = dg[:, 0 if fam == 'S1' else 1]
    area = np.histogram(dgf[near], edges)[0] * 0.0625
    m = ~d['fault'] & ~d['bh'] & d['cond']; x = d['xy'][m]; ln = np.hypot(x[:, 2] - x[:, 0], x[:, 3] - x[:, 1]); ns = np.maximum((ln / 0.05).astype(int), 1)
    t = np.concatenate([(np.arange(n) + 0.5) / n for n in ns]); idx = np.repeat(np.arange(len(x)), ns); sp = x[idx, :2] + t[:, None] * (x[idx, 2:] - x[idx, :2])
    ds = dist(sp); nr = (ds[:, 0] < ds[:, 1]) if fam == 'S1' else (ds[:, 1] <= ds[:, 0]); lw = (ln / ns)[idx]
    return np.histogram(ds[nr, 0 if fam == 'S1' else 1], edges, weights=lw[nr])[0] / np.maximum(area, 1e-9)
for j, fam in enumerate(('S1', 'S3')):
    ax = fig.add_subplot(gs[2, 1 + j]); style(ax)
    A_, b_ = F[f'A_{fam}']['best'] * F['P21_over_P32'] * fd, F[f'beta_{fam}']['best']; bg = F['bg_P32']['best'] * F['P21_over_P32'] * fb
    xx = np.linspace(0, 8, 200); ax.plot(xx, bg + A_ * np.exp(-xx / b_), color='k', lw=1.2, label='logs (target)')
    for v, col in (('v13', C13), ('v15', C15)):
        ax.plot(mid, np.median([prof(dat[(v, s)], fam) for s in seeds], 0), '-o', color=col, ms=3, lw=1.2, label=f'{v} kept')
        ax.plot(mid, np.median([prof(dict(dat[(v, s)], ver=v), fam, gen=True) for s in seeds], 0), '--', color=col, lw=1.0, label=f'{v} generated')
    ax.set_xlabel(f'distance to nearest {fam} fault (m)', fontsize=7); ax.set_title(f'Conducting intensity near {fam}', fontsize=8, fontweight='bold')
    if j == 0: ax.set_ylabel('P21 (m⁻¹)', fontsize=7); ax.legend(fontsize=6, frameon=False)
fig.suptitle('Fracture networks: v13 (old) vs v15 (conditioned on the borehole logs)', fontsize=9, fontweight='bold', y=0.965)
fig.savefig(OUT + '.png', dpi=200, bbox_inches='tight'); fig.savefig(OUT + '.pdf', bbox_inches='tight'); print('saved', OUT)
