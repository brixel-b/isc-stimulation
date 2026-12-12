"""v13 calibration figures (descriptive; frozen outputs of tag v13calib-results-2026-12-12 and out/v13_curves).
fig 1  calibration grid: score and each objective term vs M14_SHIFT, per H (sequential colour) and source type (solid point, dashed line).
fig 2  observed vs simulated pre-stimulation constant-rate responses, all 36 field pairs + the 7 source intervals: log-log dp and
       Bourdet derivative (L = 0.2); field = raw 1 Hz records log-binned (20 per decade); model = median of realisations 3-8 with min-max band.
Log-log axes in fig 2 are the standard well-test diagnostic (exception to the linear-axes default)."""
import os, sys, json, glob, pickle, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE); sys.path.insert(0, os.path.join(HERE, '..'))
from dfnhm import derivfit as DF
O1, O2 = 'figures_out/v13_calibration_grid_1', 'figures_out/v13_pressure_obs_vs_sim_1'
for o in (O1, O2): assert not any(os.path.exists(o + e) for e in ('.png', '.pdf')), o
G = pd.read_csv('out/concept_campaign/calib_v13_summary.csv'); CAL = json.load(open('out/concept_campaign/v13_calibration.json'))
P = pd.read_csv('../../data/cri_paired_D_v12.csv'); RAW = '/home/claude/raw/precri/preCri/01_raw files'
plt.rcParams.update({'font.size': 7, 'axes.linewidth': 0.7, 'axes.edgecolor': '#8a8a8a', 'axes.spines.top': False, 'axes.spines.right': False,
                     'legend.frameon': False, 'legend.fontsize': 6})
HC = {5: '#9ecae1', 10: '#4292c6', 20: '#2171b5', 40: '#08306b'}      # sequential: H is a magnitude

# ---------------- fig 1
terms = [('score', 'Objective score'), ('resp', 'Response fraction'), ('dlogT', 'dlogT (model - field)'), ('dlogS', 'dlogS (model - field)'),
         ('logdp', 'logdp source (model - field)'), ('dlogD', 'dlogD (model - field), not in score')]
fig, ax = plt.subplots(2, 3, figsize=(7.4, 5.4), gridspec_kw=dict(wspace=0.55, hspace=0.6)); ax = ax.ravel()
for a, (c, lab) in zip(ax, terms):
    a.set_box_aspect(1)
    for (ln, H), g in G.groupby(['line', 'H']):
        g = g.sort_values('shift'); a.plot(g['shift'], g[c], color=HC[int(H)], ls='-' if ln == 0 else '--', lw=1.0, marker='o', ms=2.2)
    b = G[(G['shift'] == CAL['M14_SHIFT']) & (G.H == CAL['H']) & (G.line == CAL['LINE'])].iloc[0]
    a.plot(b['shift'], b[c], marker='*', ms=10, color='#d1452f', mec='white', mew=0.5, zorder=5, ls='none')
    if c not in ('score', 'resp'): a.axhline(0, color='#666666', lw=0.6, ls=':')
    if c == 'resp': a.axhline(1, color='#666666', lw=0.6, ls=':')
    a.set_xlabel('M14_SHIFT (log10 T)'); a.set_ylabel(lab)
    if c == 'score': a.set_ylim(0, min(6, np.nanmax(G.score) * 1.05))
ax[0].set_title('a  Score (lower is better)', loc='left'); [x.set_title(t, loc='left') for x, t in zip(ax[1:], ['b  Response', 'c  Transmissivity', 'd  Storativity', 'e  Source overpressure', 'f  Diffusivity'])]
h = [Line2D([], [], color=HC[k], lw=1.2, label=f'H = {k} m') for k in HC] + [Line2D([], [], color='k', ls='-', label='point source'),
     Line2D([], [], color='k', ls='--', label='line source'), Line2D([], [], marker='*', color='#d1452f', ls='none', ms=8, label=f"choice: {CAL['M14_SHIFT']:+.1f}, H {CAL['H']:g} m, point")]
fig.legend(handles=h, loc='lower center', ncol=4, bbox_to_anchor=(0.5, -0.04))
fig.suptitle('v13 pre-stimulation calibration (medians over realisations 3-8)', y=0.98, fontsize=8)
fig.savefig(O1 + '.png', dpi=250, bbox_inches='tight'); fig.savefig(O1 + '.pdf', bbox_inches='tight'); plt.close(fig)

# ---------------- fig 2
C = {int(f.split('_r')[-1][:-4]): pickle.load(open(f, 'rb')) for f in sorted(glob.glob('out/v13_curves/curves_r*.pkl'))}
def field(src):
    D = {}
    for kind in ('inj', 'mon'):
        f = f'{RAW}/{src}/cri_{src}_{kind}_bu.txt'
        if os.path.exists(f):
            d = pd.read_csv(f, sep='\t'); t = d.e_time.values.astype(float)
            for c in d.columns[1:]: D[c.replace('_', '')] = (t, d[c].values.astype(float))
    return D
def binned(t, x, t1):
    m = (t >= 1) & (t <= t1) & np.isfinite(x)
    if m.sum() < 5: return None
    tb, pb = DF.logbin(t[m], x[m], 1.0, t1); k = pb > 0
    if k.sum() < 3: return tb[k], pb[k], np.array([]), np.array([])
    td, dd = DF.bourdet(tb[k], pb[k]); return tb[k], pb[k], td, dd
pairs = [(s, s) for s in sorted(P.source.unique())] + list(zip(P.source, P.obs))
n = len(pairs); nc = 7; nr = int(np.ceil(n / nc))
fig, ax = plt.subplots(nr, nc, figsize=(10.5, 1.55 * nr), gridspec_kw=dict(wspace=0.45, hspace=0.6)); ax = ax.ravel()
FD = {s: field(s) for s in P.source.unique()}; BLUE, GREY = '#2a6fdb', '#555555'
for a, (s, o) in zip(ax, pairs):
    a.set_box_aspect(1); a.set_xscale('log'); a.set_yscale('log')
    row = P[(P.source == s) & (P.obs == o)]; te = float(row.te_pre.iloc[0]) if len(row) and np.isfinite(row.te_pre.iloc[0]) else None
    ts = float(row.ts_pre.iloc[0]) if len(row) and np.isfinite(row.ts_pre.iloc[0]) else None
    tmax = max(C[3]['curves']['pre'][s][0][-1], 10.0)
    if o in FD[s]:
        t, x = FD[s][o]; b = binned(t, x, t.max())
        if b: a.plot(b[0], b[1], color='k', lw=1.0, label='field dp'); a.plot(b[2], b[3], 'o', color=GREY, ms=1.2, label="field dp'") if len(b[2]) else None
    if o == s:
        M = [C[k]['curves']['pre'][s] for k in C]; Y = []   # source curve: dp at the source is not in LAST_CURVES -> use dpw max only
        a.axhline(np.median([C[k]['dpw']['pre'][s] for k in C]) / 1e3, color=BLUE, lw=1.0, ls='-', label='model max dp (median)')
    else:
        Y = np.array([np.interp(np.log(np.logspace(0, np.log10(tmax), 80)), np.log(C[k]['curves']['pre'][s][0][1:]), C[k]['curves']['pre'][s][1][o][1:])
                      for k in C if o in C[k]['curves']['pre'][s][1]]) / 1e3
        tt = np.logspace(0, np.log10(tmax), 80)
        if len(Y):
            med = np.median(Y, 0); k = med > 1e-3
            a.fill_between(tt[k], Y.min(0)[k], Y.max(0)[k], color=BLUE, alpha=0.18, lw=0, label='model range (6 real.)')
            a.plot(tt[k], med[k], color=BLUE, lw=1.0, label='model dp (median)')
            if k.sum() > 6: td, dd = DF.bourdet(tt[k], med[k]); a.plot(td, dd, '--', color=BLUE, lw=0.8, label="model dp' (median)")
    if ts and te: a.axvspan(ts, te, color='#d1452f', alpha=0.07, lw=0, label='field fit window')
    a.set_ylim(1e-2, 2e3); a.set_xlim(1, 3e5)
    u = '' if o == s else (' *' if bool(row.usable.iloc[0]) else '')
    a.set_title(f"{s.upper()}" + (' (source)' if o == s else f"→{o.upper()}{u}"), fontsize=5.5, loc='left')
    a.tick_params(labelsize=5); a.set_xlabel('t (s)', fontsize=5.5, labelpad=1); a.set_ylabel('dp (kPa)', fontsize=5.5, labelpad=1)
for a in ax[n:]: a.axis('off')
h = [Line2D([], [], color='k', lw=1.0, label='field dp'), Line2D([], [], marker='o', color=GREY, ls='none', ms=2, label="field derivative dp/dln t"),
     Line2D([], [], color=BLUE, lw=1.0, label='model dp, median of realisations 3-8'), Patch(color=BLUE, alpha=0.18, label='model min-max'),
     Line2D([], [], color=BLUE, ls='--', lw=0.8, label='model derivative (median)'), Patch(color='#d1452f', alpha=0.15, label='field fit window'),
     Line2D([], [], color=BLUE, lw=1.0, label='source panels: model max dp (median)')]
fig.legend(handles=h, loc='lower center', ncol=4, bbox_to_anchor=(0.5, -0.02), fontsize=6.5)
fig.suptitle(f"Pre-stimulation constant-rate tests: field vs v13 model (shift {CAL['M14_SHIFT']:+.1f}, H {CAL['H']:g} m, point source).  * = usable pair (T, S in calibration)", y=0.995, fontsize=8)
fig.savefig(O2 + '.png', dpi=200, bbox_inches='tight'); fig.savefig(O2 + '.pdf', bbox_inches='tight'); print('ok', n)
