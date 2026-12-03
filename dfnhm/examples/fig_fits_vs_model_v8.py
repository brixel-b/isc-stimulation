"""PROTOCOL v7 figure: field cross-hole curves with v1.3 Theis and GRF fits vs the DFN (v7 main, 48 networks, catalogue events),
before and after stimulation, with the same v1.3 Theis fit applied to the DFN ensemble-median curve. Bottom right: flow dimension n
(field GRF vs DFN, usable links) and pre-stimulation log D (field Theis vs DFN Theis, calibration check)."""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]
import os, glob, re, pickle, warnings, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
warnings.filterwarnings('ignore'); os.environ['FIT_PROTO'] = 'v13'
import proto_domain as PD
from dfnhm import derivfit as DF
plt.rcParams.update({"font.size": 7.2, "axes.linewidth": 0.6, "axes.edgecolor": "#5a5a5a", "axes.spines.top": False, "axes.spines.right": False})
PRE, POST, MOD = '#8a8a8a', '#222222', '#1f5fc9'
F = pd.read_csv(str(_ROOT / 'data') + '/cri_paired_D_v12.csv').set_index(['source', 'obs']); U = F.usable.astype(bool)
RAW = os.environ.get('RAWCRI', str(_ROOT / 'data' / 'rawcri_v12')); DG = pickle.load(open(f'{RAW}/v12_diag.pkl', 'rb')); FC = pd.read_csv(f'{RAW}/v12_curves.csv').set_index(['source', 'obs', 'campaign'])
R = {int(re.findall(r'_(\d+)\.pkl', f)[0]): pickle.load(open(f, 'rb')) for f in glob.glob(f"out/concept_campaign/site{os.environ.get('FTAG', '_v8a')}_parts/patch_[0-9]*.pkl")}; seeds = sorted(R)
STG = {'pre': 'pre', 'post': 'HS1'}
def mcurve(s, camp, src, obs):
    c = R[s]['curves'].get(STG[camp], {}).get(src)
    if c is None or obs not in c[1]: return None
    t, dp = np.asarray(c[0]), np.asarray(c[1][obs]) / 1e3; w = PD.WINDOWS.get((src, obs)); k = t <= w * (1 + 1e-9) if w else np.ones(len(t), bool)
    return t[k], dp[k]
def mfit(t, dp, camp, src, obs, r, nfree):
    g = DF.diagnose(t, dp, float(t[-1]), sigma=PD.SIGMA.get((src, obs, camp), 0.03))
    if not g['ok']: return None, g
    return DF.fit_curve(g['tb'], g['pb'], g['ts'], g['te'], r, nfree), g
# per-network GRF n and Theis D for all usable links
rows = []
for (src, obs), l in F[U].iterrows():
    for camp in ('pre', 'post'):
        ns, ds = [], []
        for s in seeds:
            c = mcurve(s, camp, src, obs)
            if c is None: continue
            gr, g = mfit(*c, camp, src, obs, l.r, True); th, _ = mfit(*c, camp, src, obs, l.r, False)
            if gr and DF.quality(gr) in ('A', 'B'): ns.append(gr['n'])
            if th and DF.quality(th) in ('A', 'B'): ds.append(th['logD'])
        fc = FC.loc[(src, obs, camp)]
        rows.append(dict(source=src, obs=obs, camp=camp, n_field=fc.grf_n, n_dfn=np.median(ns) if len(ns) >= 5 else np.nan, nnet=len(ns), logD_field=fc.theis_logD, logD_dfn=np.median(ds) if len(ds) >= 5 else np.nan))
N = pd.DataFrame(rows); N.to_csv(f"out/concept_campaign/fits_vs_model_n{os.environ.get('FTAG', '_v8a')}.csv", index=False)
cand = [('prp1p2', 'inj1p3'), ('inj1p4', 'inj1p5'), ('inj1p1', 'inj1p3'), ('inj2p4', 'prp1p2'), ('inj1p4', 'prp1p3')]
extra = F[U & ~F.index.isin(cand)].assign(a=lambda x: x.dlogD_theis.abs()).sort_values('a', ascending=False).index[0]; LINKS = cand[:1] + [extra] + cand[1:]
fig, ax = plt.subplots(2, 4, figsize=(7.6, 4.3), gridspec_kw=dict(wspace=0.45, hspace=0.7)); ax = ax.ravel()
for i, (src, obs) in enumerate(LINKS):
    a = ax[i]; l = F.loc[(src, obs)]; ys = []
    for camp, col, ls in (('pre', PRE, ':'), ('post', POST, '-')):
        d = DG[(f'{src}-{obs}', camp)]; a.loglog(d['tb'], np.clip(d['pb'], 1e-3, None), 'o', ms=1.8, c=col, alpha=0.6, mew=0); ys.append(np.nanmax(d['pb']))
        tt = np.logspace(np.log10(d['ts']), np.log10(d['te']), 60)
        for key, lsf in (('theis', '--'), ('grf', '-')):
            f = d[key]
            if f: a.loglog(tt, DF.model(tt, f['C_kPa'], f['tc'], f['n']), lsf, c=col, lw=0.9)
        cv = [mcurve(s, camp, src, obs) for s in seeds]; cv = [c for c in cv if c is not None]
        if cv:
            tg = cv[0][0]; M = np.array([np.interp(tg, *c) for c in cv]); med = np.median(M, 0); lo, hi = np.percentile(M, [25, 75], 0)
            a.fill_between(tg, np.clip(lo, 1e-3, None), np.clip(hi, 1e-3, None), color=MOD, alpha=0.13 if camp == 'pre' else 0.25, lw=0)
            a.loglog(tg, np.clip(med, 1e-3, None), ls, c=MOD, lw=1.1)
            th, g = mfit(tg, med, camp, src, obs, l.r, False)
            if th: t2 = np.logspace(np.log10(g['ts']), np.log10(g['te']), 60); a.loglog(t2, DF.model(t2, th['C_kPa'], th['tc'], th['n']), '--', c='#7fb0ff' if camp == 'pre' else '#0b3d91', lw=0.9)
    a.set_ylim(0.05, 3 * max(ys)); a.set_title(f'{src.upper()} → {obs.upper()} ({l.r:.0f} m)', fontsize=6.6)
    a.text(0.03, 0.97, f"field n {l.n_pre:.1f} → {l.n_post:.1f}\nfield Δlog D {l.dlogD_theis:+.2f}", transform=a.transAxes, va='top', fontsize=5.6)
    if i % 4 == 0: a.set_ylabel('Δp (kPa)')
    if i >= 2: a.set_xlabel('time (s)')
a = ax[6]; n0 = N[N.camp == 'pre'].set_index(['source', 'obs']); n1 = N[N.camp == 'post'].set_index(['source', 'obs'])
a.plot([0.5, 3.6], [0.5, 3.6], c='0.85', lw=0.6); a.scatter(n0.n_field, n1.n_field, s=12, facecolor='none', edgecolor='k', lw=0.8, label='field')
a.scatter(n0.n_dfn, n1.n_dfn, s=12, marker='s', color=MOD, label=('DFN v9, targeted zones (median)' if os.environ.get('FTAG') == '_v9_test' else f"DFN {os.environ.get('FTAG', '_v8a')[1:]} (median)")); a.set_xlabel('flow dimension n, pre'); a.set_ylabel('n, post')
a.set_title(f"flow dimension (usable interval pairs)\nfield {np.nanmedian(n0.n_field):.1f} → {np.nanmedian(n1.n_field):.1f}; DFN {np.nanmedian(n0.n_dfn):.1f} → {np.nanmedian(n1.n_dfn):.1f}", fontsize=6, loc='left')
a.legend(fontsize=5.4, frameon=False, loc='upper left', bbox_to_anchor=(-0.05, -0.32), ncol=2)
a = ax[7]; lim = (-1.6, 1.4); a.plot(lim, lim, c='0.85', lw=0.6); a.scatter(n0.logD_field, n0.logD_dfn, s=12, color=MOD, marker='s')
ok = np.isfinite(n0.logD_field) & np.isfinite(n0.logD_dfn); bias = np.median(n0.logD_dfn[ok] - n0.logD_field[ok])
a.set_xlabel('field log D pre (Theis)'); a.set_ylabel('DFN log D pre (median)'); a.set_title(f'calibration check, pre\nmedian bias {bias:+.2f} log, {ok.sum()} interval pairs', fontsize=6, loc='left')
h = [plt.Line2D([], [], marker='o', ls='none', c=PRE, ms=3), plt.Line2D([], [], marker='o', ls='none', c=POST, ms=3), plt.Line2D([], [], ls='--', c='k', lw=0.9), plt.Line2D([], [], c='k', lw=0.9),
     plt.Line2D([], [], ls=':', c=MOD, lw=1.1), plt.Line2D([], [], c=MOD, lw=1.1), plt.Line2D([], [], ls='--', c='#0b3d91', lw=0.9)]
fig.legend(h, ['field, pre', 'field, post', 'Theis fit (v1.3)', 'GRF fit (v1.3)', 'DFN pre (median, IQR)', 'DFN post', 'Theis fit to DFN median (v1.3)'], loc='upper center', ncol=7, fontsize=5.6, frameon=False, bbox_to_anchor=(0.5, 1.0))
for e in ('png', 'pdf'): fig.savefig(str(_ROOT / "figures_out") + f"/fits_vs_model{os.environ.get('FTAG', '_v8a')}.{e}", dpi=250, bbox_inches='tight')
print('links', LINKS); print(N.groupby('camp')[['n_field', 'n_dfn']].median().round(2)); print('pre logD bias', round(bias, 2), 'n', ok.sum())
