"""v2 (13 Dec 22:15): layout fixes; connectivity panel c shows backbone L90 instead of T*_w (identical to T*_tun in all networks).
Figures: characterisation of the calibrated v15 baseline (prior centre, before Phase 2b) vs v13. Inputs: Phase 2a/A1 summaries,
out/v15_char/*.npz (v15_char.py), field curves data/rawcri_v12/v12_diag.pkl. Four figures, new filenames only."""
import os, json, glob, pickle, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection; from matplotlib.colors import Normalize
H = os.path.dirname(os.path.abspath(__file__)); FO = os.path.join(H, 'figures_out'); DATA = os.path.join(H, '..', '..', 'data')
C13, C15, CS1, CS3, RED = '#8e44ad', '#2a6fdb', '#e66101', '#2e8b3a', '#d1452f'; GREY = '#8a8a8a'
def style(ax):
    for s in ax.spines.values(): s.set_color(GREY); s.set_linewidth(0.7)
    ax.tick_params(colors='#555555', labelsize=7, width=0.6)
def title(ax, t): ax.set_title(t, fontsize=8.5, fontweight='bold', loc='left')
def save(fig, name):
    p = os.path.join(FO, name); assert not os.path.exists(p + '.png'); fig.savefig(p + '.png', dpi=200, bbox_inches='tight'); fig.savefig(p + '.pdf', bbox_inches='tight'); print('saved', p)
HS = {'HS2': 'inj1p1', 'HS3': 'inj1p2', 'HS8': 'inj1p5', 'HS1': 'inj2p1', 'HS4': 'inj1p4', 'HS5': 'inj1p3'}; S1 = ('HS2', 'HS3', 'HS8', 'HS1'); S3 = ('HS4', 'HS5')
L = lambda v: {int(f.split('_r')[1][:-4]): np.load(f) for f in sorted(glob.glob(os.path.join(H, 'out', 'v15_char', f'{v}_r*.npz')))}
D = {'v13': L('v13'), 'v15': L('v15')}; seeds = sorted(set(D['v13']) & set(D['v15']))
# ---------- Fig 1: Phase 2a calibration
S = pd.read_csv(os.path.join(H, 'out', 'a1_results_hetzner', 'out', 'concept_campaign', 'calib_v15_A1_summary.csv'))
S13 = pd.read_csv(os.path.join(H, 'out', 'concept_campaign', 'calib_v13_summary.csv'))
fig, axs = plt.subplots(1, 3, figsize=(8.4, 2.8), gridspec_kw=dict(width_ratios=[1.25, 1, 1], wspace=0.75))
ax = axs[0]; p = S[S.line == 0].pivot_table(index='H', columns='shift', values='score'); im = ax.pcolormesh(np.arange(p.shape[1] + 1), np.arange(p.shape[0] + 1), np.log10(p.values), cmap='Blues_r', vmin=0, vmax=0.8)
ax.set_xticks(np.arange(p.shape[1]) + 0.5); ax.set_xticklabels([f'{v:g}' for v in p.columns], fontsize=6); ax.set_yticks(np.arange(p.shape[0]) + 0.5); ax.set_yticklabels([f'{v:g}' for v in p.index], fontsize=6)
i, j = np.unravel_index(np.nanargmin(p.values), p.shape); ax.plot(j + 0.5, i + 0.5, 'o', mfc='none', mec=RED, ms=9, mew=1.4)
for (a, b_), v in np.ndenumerate(p.values): ax.text(b_ + 0.5, a + 0.5, f'{v:.1f}', ha='center', va='center', fontsize=4.6, color='white' if np.log10(v) < 0.35 else '#222222')
ax.set_xlabel('2D scaling factor (log T)', fontsize=7); ax.set_ylabel('effective thickness H (m)', fontsize=7); style(ax); title(ax, 'a  v15 calibration score (point source)')
cb = fig.colorbar(im, ax=ax, fraction=0.05, pad=0.02); cb.set_label('log10 score', fontsize=6, labelpad=1); cb.ax.tick_params(labelsize=6); cb.outline.set_edgecolor(GREY)
ax = axs[1]; b15 = S.sort_values('score').iloc[0]; b13 = S13.sort_values('score').iloc[0]; ks = ['dlogT', 'dlogS', 'dlogD', 'logdp']
x = np.arange(len(ks) + 1); w = 0.38
for k_, (row, col, lab) in enumerate([(b13, C13, f'v13 (F +{b13["shift"]:g}, H {b13.H:g} m)'), (b15, C15, f'v15 (F +{b15["shift"]:g}, H {b15.H:g} m)')]):
    ax.bar(x + (k_ - 0.5) * w, [row[c] for c in ks] + [1 - row.resp], w, color=col, label=lab)
ax.axhline(0, color=GREY, lw=0.7); ax.set_xticks(x); ax.set_xticklabels(['ΔlogT', 'ΔlogS', 'ΔlogD', 'log Δp', '1−resp'], fontsize=6.2, rotation=35, ha='right'); style(ax)
ax.set_ylabel('median model − field (log)', fontsize=7); ax.legend(fontsize=5.8, frameon=False, loc='lower left'); title(ax, 'b  misfit at the optimum')
ax = axs[2]; names = [('primary', 'calib_v15'), ('no trunc. corr.', 'calib_v15_S-a'), ('lengths −0.3', 'calib_v15_S-b'), ('lengths +0.3', 'calib_v15_S-c'), ('sealed conducting', 'calib_v15_S-d')]
P2A = os.path.join(H, 'out', 'p2a_results_hetzner', 'out', 'concept_campaign'); rows = [json.load(open(os.path.join(P2A, f'{n}_calibration.json'))) for _, n in names]
yy = np.arange(len(names))[::-1]; ax.barh(yy, [r['score'] for r in rows], color=C15, height=0.6); ax.barh([len(names)], [b13.score], color=C13, height=0.6)
for y_, r in zip(yy, rows): ax.text(r['score'] + 0.05, y_, f"F +{r['M14_SHIFT']:g}, H {r['H']:g}", va='center', fontsize=5.8)
ax.text(b13.score + 0.05, len(names), f"F +{b13['shift']:g}, H {b13.H:g}", va='center', fontsize=5.8)
ax.set_yticks(list(yy) + [len(names)]); ax.set_yticklabels([n for n, _ in names] + ['v13'], fontsize=6.5); ax.set_xlabel('calibration score (lower = better)', fontsize=7); ax.set_xlim(0, 3.2); style(ax); title(ax, 'c  sensitivities')
fig.suptitle('Phase 2a: global calibration of the log-conditioned network (v15)', fontsize=9, fontweight='bold', y=1.04); save(fig, 'v15_char_1_calibration_v2')
# ---------- Fig 2: networks with log T and invasion-percolation bottlenecks
FAM = ['S1', 'S1', 'S1', 'S1', 'S3', 'S3']
show = [('v13', 27), ('v15', 27), ('v15', 31), ('v15', 33)]; fig = plt.figure(figsize=(7.4, 7.6)); gs = fig.add_gridspec(2, 2, hspace=0.12, wspace=0.05)
norm = Normalize(-11, -5); cm = plt.get_cmap('viridis')
X0 = D['v15'][27]['nodes']; Wl = json.loads(str(D['v15'][27]['wells'])); P = np.array([X0[v] for v in Wl.values()]); lo, hi = P.min(0) - 13, P.max(0) + 13
for k_, (v, s) in enumerate(show):
    d = D[v][s]; ax = fig.add_subplot(gs[k_ // 2, k_ % 2]); X = d['nodes']; si, sj = d['si'], d['sj']; seg = np.stack([X[si], X[sj]], 1); lt = d['logT']; f = d['fault']; bh = d['bh']; cnd = d['cond']
    nat = ~f & ~bh; o = np.argsort(lt)
    ax.add_collection(LineCollection(seg[nat & ~cnd], colors='#d0d0d0', lw=0.4))
    m_ = nat & cnd; oo = np.where(m_)[0][np.argsort(lt[m_])]; ax.add_collection(LineCollection(seg[oo], colors=cm(norm(lt[oo])), lw=0.35 + 0.25 * norm(lt[oo]).clip(0, 1) * 3))
    for z_ in (0, 1):
        mm = f & (np.array([FAM[zz] if zz >= 0 else '' for zz in d['zone']]) == ('S1', 'S3')[z_]); ax.add_collection(LineCollection(seg[mm], colors=(CS1, CS3)[z_], lw=1.6, alpha=0.75))
    W = json.loads(str(d['wells'])); bt = json.loads(str(d['bott']))
    for k, nd in W.items():
        ax.plot(*X[nd], 's', ms=3.2, color='k')
        if k in bt: ax.plot([X[nd][0], bt[k][0]], [X[nd][1], bt[k][1]], color=RED, lw=0.6, ls=':'); ax.plot(bt[k][0], bt[k][1], 'x', color=RED, ms=5, mew=1.3)
    M = json.loads(str(d['metrics'])); ax.set_xlim(lo[0], hi[0]); ax.set_ylim(lo[1], hi[1]); ax.set_aspect('equal'); ax.set_xticks([]); ax.set_yticks([]); style(ax)
    title(ax, f"{'abcd'[k_]}  {v} · network {s}"); ax.text(0.02, 0.02, f"p/p_c {M['p_pc']:.2f}   log T*_tun {M['logTstar_tun']:.1f}", transform=ax.transAxes, fontsize=6.5, bbox=dict(fc='white', ec='none', alpha=0.85, pad=1.5))
sm = plt.cm.ScalarMappable(norm=norm, cmap=cm); cax = fig.add_axes([0.25, 0.095, 0.5, 0.012]); cb = fig.colorbar(sm, cax=cax, orientation='horizontal'); cb.set_label('fracture log T (m²/s), conducting', fontsize=7); cb.ax.tick_params(labelsize=6); cb.outline.set_edgecolor(GREY)
h_ = [plt.Line2D([], [], color='#d0d0d0', lw=1.2, label='sealed (no flow)'), plt.Line2D([], [], color=CS1, lw=1.6, label='S1 fault core'), plt.Line2D([], [], color=CS3, lw=1.6, label='S3 fault core'),
      plt.Line2D([], [], marker='s', ls='', color='k', ms=3.5, label='packed interval'), plt.Line2D([], [], marker='x', ls='', color=RED, ms=5, mew=1.3, label='binding constriction (invasion percolation, 25 m)')]
fig.legend(handles=h_, loc='upper center', ncol=3, fontsize=6.3, frameon=False, bbox_to_anchor=(0.5, 0.055))
fig.suptitle('Baseline networks at the calibrated settings (prior centre, before Phase 2b)', fontsize=9, fontweight='bold', y=0.93); save(fig, 'v15_char_2_networks_v2')
# ---------- Fig 3: connectivity metrics, 10 networks per version
fig, axs = plt.subplots(2, 3, figsize=(7.8, 5.0), gridspec_kw=dict(hspace=0.6, wspace=0.45)); axs = axs.ravel()
def vals(v, fn): return [fn(json.loads(str(D[v][s]['metrics']))) for s in seeds]
for i_, (lab, fn) in enumerate([('a  geometric p/p_c', lambda M: M['p_pc']), ('b  log T* to the tunnel', lambda M: M['logTstar_tun']), ('c  backbone length L90 (median source)', lambda M: float(np.median([v['L90'] for v in M['M2'].values()])) if M['M2'] else np.nan)]):
    ax = axs[i_]
    for k_, (v, col) in enumerate((('v13', C13), ('v15', C15))):
        y = vals(v, fn); ax.plot(np.full(len(y), k_) + np.linspace(-0.12, 0.12, len(y)), y, 'o', color=col, ms=3.5, alpha=0.85); ax.plot([k_ - 0.22, k_ + 0.22], [np.median(y)] * 2, color='k', lw=1.2)
    ax.set_xticks([0, 1]); ax.set_xticklabels(['v13', 'v15'], fontsize=7); ax.set_xlim(-0.6, 1.6); style(ax); title(ax, lab)
for i_, (lab, key, fn) in enumerate([('d  backbone connection d_int (log)', 'M4', lambda M, h: M['M4'][h]['d_int'] if h in M['M4'] else np.nan),
                                    ('e  constriction distance r_b (m)', 'M5', lambda M, h: M['M5'][HS[h]]['r_b'] if HS[h] in M['M5'] else np.nan)]):
    ax = axs[3 + i_]; hs = list(S1) + list(S3)
    for k_, (v, col) in enumerate((('v13', C13), ('v15', C15))):
        for j_, h in enumerate(hs):
            y = [fn(json.loads(str(D[v][s]['metrics'])), h) for s in seeds]; xx = j_ + (k_ - 0.5) * 0.36
            ax.plot(np.full(len(y), xx) + np.linspace(-0.07, 0.07, len(y)), y, 'o', color=col, ms=2.4, alpha=0.7); ax.plot([xx - 0.13, xx + 0.13], [np.nanmedian(y)] * 2, color='k', lw=1.1)
    ax.axvspan(3.5, 5.5, color='#eef6ee', zorder=0); ax.set_xticks(range(len(hs))); ax.set_xticklabels(hs, fontsize=6.5); ax.set_xlim(-0.6, 5.6); style(ax); title(ax, lab)
    ax.text(0.02, 0.97, 'S1', transform=ax.transAxes, fontsize=6.5, color=CS1, va='top', fontweight='bold'); ax.text(0.78, 0.97, 'S3', transform=ax.transAxes, fontsize=6.5, color=CS3, va='top', fontweight='bold')
ax = axs[5]
for v, col in (('v13', C13), ('v15', C15)):
    y = np.concatenate([list(json.loads(str(D[v][s]['metrics']))['pair_d'].values()) for s in seeds]); y = np.sort(y); ax.plot(y, np.linspace(0, 1, len(y)), color=col, lw=1.4, label=v)
ax.set_xlabel('pair bottleneck above T*_tun (log)', fontsize=7); ax.set_ylabel('share of pairs', fontsize=7); ax.legend(fontsize=6.5, frameon=False); style(ax); title(ax, 'f  pair bottleneck d')
fig.suptitle(f'Connectivity metrics at the calibrated baseline ({len(seeds)} networks per version; prior centre)', fontsize=9, fontweight='bold', y=1.0); save(fig, 'v15_char_3_connectivity_v2')
# ---------- Fig 4: simulated constant-rate tests vs field
diag = pickle.load(open(os.path.join(DATA, 'rawcri_v12', 'v12_diag.pkl'), 'rb')); F = pd.read_csv(os.path.join(DATA, 'cri_paired_D_v12.csv'))
pairs = [tuple(r) for r in F.groupby('source').first().reset_index()[['source', 'obs']].values][:6]
fig, axs = plt.subplots(2, 4, figsize=(7.6, 4.4), gridspec_kw=dict(hspace=0.55, wspace=0.42)); axs = axs.ravel()
for i_, (a, o) in enumerate(pairs):
    ax = axs[i_]; dg = diag.get((f'{a}-{o}', 'pre'))
    if dg is not None: ax.loglog(dg['tb'], np.maximum(dg['pb'], 1e-3), 'o', ms=2.2, color='k', label='field')
    for v, col in (('v13', C13), ('v15', C15)):
        C = [json.loads(str(D[v][s]['sim'])).get(f'{a}>{o}') for s in seeds]; C = [c for c in C if c]
        if not C: continue
        t = np.array(C[0][0]); Y = np.array([np.maximum(c[1], 1e-4) for c in C]); pos = t > 0
        ax.fill_between(t[pos], np.percentile(Y, 10, 0)[pos], np.percentile(Y, 90, 0)[pos], color=col, alpha=0.18, lw=0); ax.loglog(t[pos], np.median(Y, 0)[pos], color=col, lw=1.2, label=v)
    ax.set_ylim(1e-2, None); ax.set_xlim(10, None); style(ax); ax.set_title(f'{a} → {o}', fontsize=7.5, fontweight='bold', loc='left')
    if i_ % 4 == 0: ax.set_ylabel('Δp (kPa)', fontsize=7)
    if i_ >= 2: ax.set_xlabel('time (s)', fontsize=7)
    if i_ == 0: ax.legend(fontsize=6, frameon=False)
obsF = {(r.source, r.obs): r for r in F.itertuples()}
for j_, (k, lab) in enumerate((('logT', 'log T apparent'), ('logdp', 'log Δp/(Q·H)'))):
    ax = axs[6 + j_]
    for v, col in (('v13', C13), ('v15', C15)):
        xs, ys = [], []
        for (a, o), r in obsF.items():
            fv = [json.loads(str(D[v][s]['feat'])).get(f'{a}>{o}', {}).get(k, np.nan) for s in seeds]
            if k == 'logT': fo = np.log10(r.T0) if r.T0 > 0 else np.nan
            else: continue
            xs.append(fo); ys.append(np.nanmedian(fv))
        if xs: ax.plot(xs, ys, 'o', color=col, ms=2.6, alpha=0.8, label=v)
    if k == 'logT':
        lim = [-8.5, -4.5]; ax.plot(lim, lim, color=GREY, lw=0.7); ax.set_xlabel('field log T (Theis)', fontsize=7); ax.set_ylabel('model log T (median)', fontsize=7); title(ax, 'g  pair transmissivity')
    else:
        for v, col in (('v13', C13), ('v15', C15)):
            r_ = [np.nanmean([json.loads(str(D[v][s]['feat'])).get(f'{a}>{o}', {}).get('dp_end', np.nan) > 0.03 for s in seeds]) for (a, o) in obsF]
            ax.hist(r_, bins=np.linspace(0, 1, 11), color=col, alpha=0.55, label=v)
        ax.set_xlabel('share of networks responding (Δp > 0.03 kPa)', fontsize=6.5); ax.set_ylabel('field pairs', fontsize=7); title(ax, 'h  responses of the 36 pairs')
    style(ax)
fig.suptitle('Simulated pre-stimulation constant-rate tests vs field (median and 10–90 % of networks)', fontsize=9, fontweight='bold', y=1.0); save(fig, 'v15_char_4_pressures_v2')
