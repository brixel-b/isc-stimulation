"""v9 figure: fracture transmissivity vs off-fault distance from random transects perpendicular to the fault-core traces, in synthetic
held-out networks (seeds 27-34), before and after stimulation (after HS1). Panels: T vs x on lin-lin, lin-log (semi-log) and log-log axes;
samples, log-binned medians (16-84 %), and the best of four trend models fitted to log10 T by least squares (AIC):
 power law      log T = a + b log x
 exponential    T = A exp(-x / L)
 exp + plateau  T = Tb + A exp(-x / L)
 power + plateau T = Tb + A x^b
Note: in v9 (M14) fracture T is ASSIGNED from distance to the nearest core (field trend log T = -9.4 - 2.4 log x, scatter 1.9, clipped, +4 shift),
then modified by stress closure (Barton-Bandis) and interval conditioning. Pre-stimulation transects therefore largely recover the input."""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]
import os, sys, json, numpy as np
os.environ.update(dict(SITE_L='80', SITE_DX='0.5', SUB='1', R_INT='0.5', SS_M='1e-7', FIT_WINDOWS='1', TAPER_R='0', SEG_RULES='1', BC='edge', MATCH_SRC_DP='0',
                       FIT_PROTO='v13', TSTRUCT='m14', DSCALE='1', HS1Z='', M14_SHIFT='4.0', RATE_FAC='4.0', LINE='1', LAM='5', OPEN_MODE='patch', TAG='_tr'))
sys.argv = ['x']
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.spatial import cKDTree
from scipy.optimize import curve_fit
import sitesec as SS, kinematic as K
plt.rcParams.update({'font.size': 7, 'axes.linewidth': 0.6, 'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False})
SEEDS, NTR, HALF, XMIN = range(27, 35), 40, 15.0, 0.05
X = {'pre': [], 'post': []}; Y = {'pre': [], 'post': []}; CORE = {'pre': [], 'post': []}
for sd in SEEDS:
    S = SS.setup(sd); m = S['model']; net = m.net; fl = m.fluid; u = S['sub']; core, bh = S['core'], S['bh']
    lt = {'pre': np.log10(K.b_to_T(SS.insitu(S, S['bz'])[0], fl))}; dl, _ = SS.v8_solve(S); lt['post'] = np.log10(K.b_to_T(SS.insitu(S, SS.v8_apply(S, dl, 'real', upto='HS1'))[0], fl))
    P0, P1 = net.nodes[net.seg_i], net.nodes[net.seg_j]; tree = cKDTree(u['mid'][u['core'] & ~u['bh']])
    cen = np.array([SS.L / 2, SS.L / 2]); cand = np.where(u['core'] & ~u['bh'] & (np.abs(u['mid'] - cen).max(1) < 25))[0]
    rng = np.random.default_rng([sd, 2026])
    for i in rng.choice(cand, NTR, replace=False):
        sg = u['sid'][i]; dv = P1[sg] - P0[sg]; dv /= np.hypot(*dv); n = np.array([-dv[1], dv[0]]); o = u['mid'][i]
        d = P1 - P0; den = n[0] * d[:, 1] - n[1] * d[:, 0]; ok = np.abs(den) > 1e-12; w = P0 - o
        t = np.where(ok, (w[:, 0] * d[:, 1] - w[:, 1] * d[:, 0]) / np.where(ok, den, 1), np.nan); s = np.where(ok, (w[:, 0] * n[1] - w[:, 1] * n[0]) / np.where(ok, den, 1), np.nan)
        hit = ok & (np.abs(t) <= HALF) & (s >= 0) & (s <= 1) & ~bh & ~core
        x = tree.query(o + np.outer(t[hit], n))[0]; k = x >= XMIN
        for c in X: X[c].append(x[k]); Y[c].append(lt[c][hit][k])
        hc = ok & (np.abs(t) <= HALF) & (s >= 0) & (s <= 1) & ~bh & core
        for c in X: CORE[c].append(lt[c][hc])
CORE = {c: np.concatenate(v) for c, v in CORE.items()}; X = {c: np.concatenate(v) for c, v in X.items()}; Y = {c: np.concatenate(v) for c, v in Y.items()}
L10 = np.log(10)
MODELS = {'power law': (lambda x, a, b: a + b * np.log10(x), [-5, -1]),
          'exponential': (lambda x, a, L: a - x / (L * L10), [-5, 3]),
          'exp + plateau': (lambda x, lb, la, L: np.log10(10 ** lb + 10 ** la * np.exp(-x / L)), [-7, -3, 1]),
          'power + plateau': (lambda x, lb, la, b: np.log10(10 ** lb + 10 ** la * x ** b), [-7, -5, -1.5])}
FIT = {}
for c in X:
    FIT[c] = {}
    for nm, (f, p0) in MODELS.items():
        try:
            p, _ = curve_fit(f, X[c], Y[c], p0=p0, maxfev=50000, **({'bounds': ([-14, -12, 0.01], [0, 2, 50])} if nm == 'exp + plateau' else {})); rss = np.sum((Y[c] - f(X[c], *p)) ** 2); nn = len(Y[c])
            FIT[c][nm] = dict(p=[float(v) for v in p], rss=float(rss), aic=float(nn * np.log(rss / nn) + 2 * len(p)), sd=float(np.sqrt(rss / nn)))
        except Exception as e: FIT[c][nm] = dict(err=str(e))
    best = min((k for k in FIT[c] if 'aic' in FIT[c][k]), key=lambda k: FIT[c][k]['aic']); FIT[c]['best'] = best
    for k in FIT[c]:
        if k != 'best' and 'aic' in FIT[c][k]: FIT[c][k]['dAIC'] = FIT[c][k]['aic'] - FIT[c][best]['aic']
edges = np.logspace(np.log10(XMIN), np.log10(HALF), 13); xc = np.sqrt(edges[1:] * edges[:-1])
CL = {'power law': '#257de0', 'exponential': '#f47230', 'exp + plateau': '#2f9e5b', 'power + plateau': '#8e44ad'}
fig, ax = plt.subplots(2, 3, figsize=(7.6, 4.9), gridspec_kw=dict(wspace=0.38, hspace=0.45))
xx = np.logspace(np.log10(XMIN), np.log10(HALF), 200); print('core median log T pre/post', np.median(CORE['pre']), np.median(CORE['post']), len(CORE['pre']))
for r, c in enumerate(('pre', 'post')):
    b = np.digitize(X[c], edges) - 1; q = np.array([np.percentile(Y[c][b == i], [16, 50, 84]) if np.sum(b == i) >= 10 else [np.nan] * 3 for i in range(len(xc))])
    for j, a in enumerate(ax[r]):
        tr = (lambda v: 10 ** v) if j == 0 else (lambda v: 10 ** v)
        a.scatter(X[c], tr(Y[c]), s=1, color='0.6', alpha=0.15, lw=0, rasterized=True)
        a.errorbar(xc, tr(q[:, 1]), yerr=[tr(q[:, 1]) - tr(q[:, 0]), tr(q[:, 2]) - tr(q[:, 1])], fmt='o', color='k', ms=3, capsize=1.5, elinewidth=0.7, label='binned median (16–84 %)')
        for nm, (f, _) in MODELS.items():
            if 'p' in FIT[c][nm]:
                lw = 1.6 if nm == FIT[c]['best'] else 0.8
                a.plot(xx, 10 ** f(xx, *FIT[c][nm]['p']), color=CL[nm], lw=lw, label=f"{nm}{' (best)' if nm == FIT[c]['best'] else ''}: ΔAIC {FIT[c][nm]['dAIC']:.0f}")
        if j >= 1:
            cq = np.percentile(CORE[c], [16, 50, 84]); a.errorbar([0.03], [10 ** cq[1]], yerr=[[10 ** cq[1] - 10 ** cq[0]], [10 ** cq[2] - 10 ** cq[1]]], fmt='D', color='#c0392b', ms=3.5, capsize=1.5, elinewidth=0.7, label='fault-core segments (not fitted)')
        a.plot(xx, 10 ** (-9.4 - 2.4 * np.log10(xx) + 4.0), 'k--', lw=0.7, label='M14 input trend (+4 shift)')
        if j == 0: a.set_ylim(0, np.nanpercentile(10 ** Y[c], 99))
        if j >= 1: a.set_yscale('log'); a.set_ylim(10 ** -10.5, 10 ** -0.5)
        if j == 2: a.set_xscale('log')
        a.set_xlabel('off-fault distance x (m)'); a.set_title(['lin–lin', 'lin–log (exponential = straight)', 'log–log (power law = straight)'][j], fontsize=7)
    ax[r, 0].set_ylabel(f'{c}-stimulation\nT (m²/s)')
h, l = ax[0, 2].get_legend_handles_labels(); fig.legend(h, l, loc='lower center', ncol=3, fontsize=6, bbox_to_anchor=(0.5, -0.07))
for e in ('png', 'pdf'): fig.savefig(str(_ROOT / 'figures_out') + f'/v9_transects_fit.{e}', dpi=250, bbox_inches='tight')
json.dump(FIT, open('out/concept_campaign/v9_transects_fit.json', 'w'), indent=1)
for c in FIT:
    print(c, 'n', len(Y[c]), 'best', FIT[c]['best'])
    for k, v in FIT[c].items():
        if k != 'best': print(f"  {k:16s} p={np.round(v.get('p', []), 3)} sd={v.get('sd', np.nan):.2f} dAIC={v.get('dAIC', np.nan):.0f}")
