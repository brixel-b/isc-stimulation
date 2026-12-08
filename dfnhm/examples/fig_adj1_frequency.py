"""ADJ1 ensemble sensitivity-frequency maps (descriptive, not a pre-registered test).
Networks differ between realisations (stochastic background; fault zones and boreholes are common), so sensitivities are compared on a
common 1 m grid of the 80 m x 80 m domain: each segment's |K_T| (response log10 dp at te) is spread uniformly along the segment (points
every 0.2 m), giving a sensitivity density per cell. Per realisation and pair, the 'sensitive area' is the smallest set of cells that holds
80 % of the total |K_T|. Frequency = fraction of the 14 INV1 realisations in which a cell belongs to that set.
Rows: winner pair INJ1.P1 -> INJ2.P3, left-behind pair INJ2.P4 -> PRP1.P2, all responding pairs together (sum of per-pair normalised densities).
Columns: pre, post, post minus pre.
  python fig_adj1_frequency.py -> figures_out/adj1_frequency[_k].png/.pdf and .npz (the frequency grids)"""
import os, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); FIG = os.path.join(HERE, 'figures_out'); OUT = os.path.join(HERE, 'out', 'adj1')
used = json.load(open(os.path.join(FIG, 'inv1_field_summary_3.json')))['G1']['used']
L, DX, STEP, FRAC = 80.0, 1.0, 0.2, 0.8; NG = int(L / DX)
PAIRS = {'winner': ('inj1p1', 'inj2p3'), 'left': ('inj2p4', 'prp1p2')}


def density(Z, K):
    xy = Z['nodes']; a, b = xy[Z['seg_i']], xy[Z['seg_j']]; ln = np.hypot(*(b - a).T); n = np.maximum(np.ceil(ln / STEP).astype(int), 1)
    idx = np.repeat(np.arange(len(ln)), n); frac = (np.concatenate([np.arange(k) for k in n]) + 0.5) / n[idx]
    p = a[idx] + (b - a)[idx] * frac[:, None]; w = np.abs(K)[idx] / n[idx]
    G = np.zeros((NG, NG)); ix = np.clip((p / DX).astype(int), 0, NG - 1); np.add.at(G, (ix[:, 1], ix[:, 0]), w); return G


def top_set(G):
    v = np.sort(G.ravel())[::-1]; c = np.cumsum(v); tot = c[-1]
    if tot <= 0: return np.zeros_like(G, bool)
    thr = v[np.searchsorted(c, FRAC * tot)]; return G >= thr


F = {f'{r}|{st}': np.zeros((NG, NG)) for r in ('winner', 'left', 'all') for st in ('pre', 'post')}; N = {k: 0 for k in F}; s31 = np.zeros((NG, NG))
for seed in used:
    Z = np.load(os.path.join(OUT, f'adj1_r{seed}.npz')); fe = Z['felem']
    s31 += density(Z, (fe[:, 4] > 0.5).astype(float) * Z['seg_len']) > 0
    for st in ('pre', 'post'):
        acc = np.zeros((NG, NG))
        for k in Z.files:
            if not (k.startswith(st + '|') and k.endswith('|te|KT')): continue
            _, s, o, _, _ = k.split('|'); G = density(Z, Z[k].astype(float)); tot = G.sum()
            if tot <= 0: continue
            acc += G / tot
            for r, p in PAIRS.items():
                if (s, o) == p: F[f'{r}|{st}'] += top_set(G); N[f'{r}|{st}'] += 1
        F[f'all|{st}'] += top_set(acc); N[f'all|{st}'] += 1
for k in F: F[k] = F[k] / max(N[k], 1)
s31 = s31 / len(used)
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'axes.edgecolor': '#8a8a8a', 'axes.linewidth': 0.7})
Z0 = np.load(os.path.join(OUT, f'adj1_r{used[0]}.npz')); W = {w.split(':')[0]: Z0['nodes'][int(w.split(':')[1])] for w in Z0['wells']}
pts = np.array(list(W.values())); lo, hi = pts.min(0) - 14, pts.max(0) + 14
fig, ax = plt.subplots(3, 3, figsize=(7.2, 7.4), gridspec_kw=dict(hspace=0.22, wspace=0.06, right=0.88))
ext = [0, L, 0, L]; TT = {'winner': 'winner: INJ1.P1 $\\rightarrow$ INJ2.P3', 'left': 'left behind: INJ2.P4 $\\rightarrow$ PRP1.P2', 'all': 'all responding pairs'}
for i, r in enumerate(('winner', 'left', 'all')):
    for j, st in enumerate(('pre', 'post', 'diff')):
        a = ax[i, j]
        if st == 'diff': G = F[f'{r}|post'] - F[f'{r}|pre']; im2 = a.imshow(G, origin='lower', extent=ext, cmap='PuOr_r', vmin=-0.6, vmax=0.6, interpolation='nearest')
        else: G = F[f'{r}|{st}']; im1 = a.imshow(np.ma.masked_less(G, 0.05), origin='lower', extent=ext, cmap='viridis_r', vmin=0, vmax=1, interpolation='nearest')
        a.contour(np.linspace(0.5, L - 0.5, NG), np.linspace(0.5, L - 0.5, NG), s31, levels=[0.5], colors='#d4a017', linewidths=0.6)
        for w, xy in W.items():
            mk = 'v' if r != 'all' and w == PAIRS.get(r, ('', ''))[0] else ('o' if r != 'all' and w == PAIRS.get(r, ('', ''))[1] else '.')
            a.plot(*xy, mk, color='k', ms=4.5 if mk != '.' else 2.5, mfc='w' if mk == 'o' else 'k', zorder=3)
        a.set_xlim(lo[0], hi[0]); a.set_ylim(lo[1], hi[1]); a.set_aspect('equal'); a.set_xticks([]); a.set_yticks([])
        a.set_title(f'{"abcdefghi"[3 * i + j]}  ' + (TT[r] + '\n' if j == 0 else '\n') + {'pre': 'pre-stimulation', 'post': 'post-stimulation', 'diff': 'post minus pre'}[st], fontsize=6.2, loc='left')
c1 = fig.add_axes([0.9, 0.55, 0.015, 0.3]); fig.colorbar(im1, cax=c1).set_label('fraction of realisations in which the cell\nholds the top 80 % of sensitivity', fontsize=6)
c2 = fig.add_axes([0.9, 0.15, 0.015, 0.3]); fig.colorbar(im2, cax=c2).set_label('change in fraction', fontsize=6)
for c in (c1, c2): c.tick_params(labelsize=5.5)
fig.text(0.46, 0.065, f'{len(used)} INV1 realisations (calibrated states), 1 m grid, response log10 $\\Delta p$ at the field window end. Gold contour: S3.1 core.\n'
         'Triangle: source; circle: observer; dots: other intervals. Cells below 5 % left blank.', fontsize=5.6, ha='center')
s = os.path.join(FIG, 'adj1_frequency'); k = 1
while os.path.exists(s + '.png'): s = os.path.join(FIG, f'adj1_frequency_{k}'); k += 1
for e in ('png', 'pdf'): fig.savefig(f'{s}.{e}', dpi=250, bbox_inches='tight')
np.savez_compressed(s + '.npz', **{k.replace('|', '_'): v for k, v in F.items()}, s31=s31, n=json.dumps(N))
print('written', s, N)
