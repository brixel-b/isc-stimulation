"""Cross-hole constant-rate tests, pre- vs post-stimulation, each as a 2-panel figure: (a) lin-lin, (b) log-log. Pre grey, post blue.
1 field, 23 usable interval pairs (binned v12 curves; post scaled to the pre-stimulation rate where rates differ: INJ1.P1)
2 v9, realisation 35 (held-out, targeted zones): usable pairs fitted pre and post
3 v9, the three cases of v9_less_connected (realisations 40, 30, 33)
4 INJ2.P4 -> PRP3.P2: field and v9 (median and 16-84 % of 24 realisations), each normalised by its own final pre-stimulation dp
Model curves: after HS1 vs pre; field: post vs pre campaign."""
import os, glob, re, pickle, pathlib as _pl, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
_ROOT = _pl.Path(__file__).resolve().parents[2]; OUT = str(_ROOT / 'figures_out')
INK, INK2, GREY, BLUE = '#222222', '#6b6b6b', '#8c8c8c', '#257de0'
plt.rcParams.update({'font.size': 8, 'font.family': 'DejaVu Sans', 'axes.linewidth': 0.6, 'axes.edgecolor': INK2, 'xtick.color': INK2, 'ytick.color': INK2})
F = pd.read_csv(_ROOT / 'data' / 'cri_paired_D_v12.csv'); FU = F[F.usable.astype(bool)]
DG = pickle.load(open(_ROOT / 'data' / 'rawcri_v12' / 'v12_diag.pkl', 'rb'))
def load(s): return pickle.load(open(f'out/concept_campaign/site_v9_test_parts/patch_{s}.pkl', 'rb'))
def field(src, obs, camp):
    d = DG.get((f'{src}-{obs}', camp));
    if d is None: return None
    t, p = np.asarray(d['tb'], float), np.asarray(d['pb'], float); return t[t > 0], p[t > 0]
def model(R, src, obs, st):
    c = R['curves'][st].get(src)
    if c is None or obs not in c[1]: return None
    t, p = np.asarray(c[0], float), np.asarray(c[1][obs], float) / 1e3; return t[t > 0], p[t > 0]
def fitted(R, src, obs):
    for k, a in R['links0'].items():
        if set(k) == {src, obs}:
            b = R['snaps']['HS1']['links'][k]; return bool(a[0] and b[0] and np.isfinite(a[1]) and np.isfinite(b[1]))
    return False

def two_panel(name, curves, ylabel, title, note=None, legend_extra=(), ylog=None):
    """curves: list of (t [s], y, color, lw, ls, alpha)."""
    fig, ax = plt.subplots(1, 2, figsize=(7.48, 3.0), constrained_layout=True)
    for a, log in zip(ax, (False, True)):
        for t, y, c, lw, ls, al in curves:
            if log: m = y > 0; a.loglog(t[m], y[m], c=c, lw=lw, ls=ls, alpha=al)
            else: a.plot(t / 3600, y, c=c, lw=lw, ls=ls, alpha=al)
        a.set_xlabel('time (s)' if log else 'time (h)'); a.grid(True, lw=0.4, color='#e6e6e6'); a.set_axisbelow(True)
        for s in ('top', 'right'): a.spines[s].set_visible(False)
        if not log: a.set_xlim(left=0); a.set_ylim(bottom=0)
        elif ylog: a.set_ylim(*ylog)
    ax[0].set_ylabel(ylabel)
    for a_, l_, nm in zip(ax, 'ab', ('lin-lin', 'log-log')):
        a_.annotate(l_ + '.', xy=(0, 1), xycoords='axes fraction', xytext=(-26, 6), textcoords='offset points', fontweight='bold', fontsize=9)
        a_.set_title(nm, fontsize=7.5, loc='left', color=INK2, pad=3)
    h = [plt.Line2D([], [], c=GREY, lw=1.6), plt.Line2D([], [], c=BLUE, lw=1.6)] + [e[0] for e in legend_extra]
    lb = ['pre-stimulation', 'post-stimulation'] + [e[1] for e in legend_extra]
    fig.legend(h, lb, loc='outside lower center', ncol=len(h), fontsize=6.5, frameon=False)
    fig.suptitle(title + (f'\n{note}' if note else ''), fontsize=8.5, x=0.01, ha='left', color=INK)
    for e in ('png', 'pdf'): fig.savefig(f'{OUT}/{name}.{e}', dpi=300, bbox_inches='tight', pad_inches=0.03)
    plt.close(fig)

# 1 field
cv = []
for _, l in FU.iterrows():
    for camp, c in (('pre', GREY), ('post', BLUE)):
        f = field(l.source, l.obs, camp)
        if f is None: continue
        t, p = f; p = p * (l.Qpre / l.Qpost if camp == 'post' else 1.0); cv.append((t, p, c, 0.9, '-', 0.75))
two_panel('crosshole_prepost_1_field', cv, 'Δp at monitoring interval (kPa)', f'Field: {len(FU)} usable interval pairs, pre vs post stimulation',
          'INJ1.P1 post curves scaled to the pre-stimulation rate (×1/4); log axis cut at the 0.05 kPa noise floor', ylog=(0.05, 200))
# 2 v9 realisation 35
R = load(35); cv = []; n = 0
for _, l in FU.iterrows():
    if not fitted(R, l.source, l.obs): continue
    n += 1
    for st, c in (('pre', GREY), ('HS1', BLUE)):
        m = model(R, l.source, l.obs, st)
        if m: cv.append((*m, c, 0.9, '-', 0.75))
two_panel('crosshole_prepost_2_v9_seed35', cv, 'Δp at monitoring interval (kPa)', f'v9, realisation 35 (targeted zones): {n} usable interval pairs fitted pre and post')
# 3 the three cases
cv, ext = [], []
for (s, src, obs), ls in zip(((40, 'inj1p4', 'prp1p3'), (30, 'inj2p4', 'prp3p2'), (33, 'inj2p4', 'prp3p2')), ('-', '--', ':')):
    R = load(s)
    for st, c in (('pre', GREY), ('HS1', BLUE)): cv.append((*model(R, src, obs, st), c, 1.3, ls, 1.0))
    ext.append((plt.Line2D([], [], c=INK, lw=1.2, ls=ls), f'realisation {s}: {src.upper()} → {obs.upper()}'))
two_panel('crosshole_prepost_3_v9_cases', cv, 'Δp at monitoring interval (kPa)', 'v9: the three cases of the less-connected figure', legend_extra=ext)
# 4 field + v9, INJ2.P4 -> PRP3.P2, normalised
src, obs = 'inj2p4', 'prp3p2'; cv = []
fpre = field(src, obs, 'pre'); f0 = np.median(fpre[1][-5:])
for camp, c in (('pre', GREY), ('post', BLUE)):
    t, p = field(src, obs, camp); cv.append((t, p / f0, c, 1.8, '-', 1.0))
Rs = [load(s) for s in range(27, 51)]; tg = np.logspace(0, np.log10(2.2e5), 120)
for st, c in (('pre', GREY), ('HS1', BLUE)):
    Y = []
    for R in Rs:
        a, b = model(R, src, obs, 'pre'), model(R, src, obs, st)
        if a is None or b is None or a[1][-1] <= 0: continue
        Y.append(np.interp(tg, b[0], b[1] / a[1][-1], left=np.nan))
    Y = np.array(Y); md, lo, hi = np.nanmedian(Y, 0), *np.nanpercentile(Y, [16, 84], 0)
    cv += [(tg, md, c, 1.1, '--', 1.0), (tg, lo, c, 0.5, ':', 0.9), (tg, hi, c, 0.5, ':', 0.9)]
ext = [(plt.Line2D([], [], c=INK, lw=1.8), 'field'), (plt.Line2D([], [], c=INK, lw=1.1, ls='--'), f'v9 median ({len(Y)} realisations)'),
       (plt.Line2D([], [], c=INK, lw=0.5, ls=':'), 'v9 16–84 %')]
two_panel('crosshole_prepost_4_field_v9_inj2p4_prp3p2', cv, 'Δp / final pre-stimulation Δp', 'INJ2.P4 → PRP3.P2: field and v9, each normalised by its own final pre-stimulation Δp', legend_extra=ext, ylog=(3e-3, 1.5))
print('done; seed-35 pairs', n)
