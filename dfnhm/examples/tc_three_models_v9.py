"""Pre-registered 4 Dec 2026 11:30: characteristic times from Theis (n=2), Barker GRF (n free) and Cooper-Jacob (late-half
semilog line, t0 = abscissa intercept, D = r^2/2.25 t0), pre vs post stimulation, field (23 usable pairs) and v9 held-out
(27-50, targeted zones, after HS1). All t_c = r^2/4D. Writes out/concept_campaign/tc_three_models_{field,v9}.csv."""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]
import os, glob, re, pickle, warnings, numpy as np, pandas as pd
warnings.filterwarnings('ignore'); os.environ['FIT_PROTO'] = 'v13'
import proto_domain as PD
from dfnhm import derivfit as DF
OUT = 'out/concept_campaign'
F = pd.read_csv(_ROOT / 'data' / 'cri_paired_D_v12.csv'); FU = F[F.usable.astype(bool)]
FC = pd.read_csv(_ROOT / 'data' / 'rawcri_v12' / 'v12_curves.csv').set_index(['source', 'obs', 'campaign'])
DG = pickle.load(open(_ROOT / 'data' / 'rawcri_v12' / 'v12_diag.pkl', 'rb'))

def cooper_jacob(tb, pb, ts, te, r):
    m = (tb >= ts) & (tb <= te) & (pb > 0)
    t, p = tb[m], pb[m]
    if len(t) < 8: return np.nan, np.nan
    lt = np.log(t); k = lt >= lt.min() + 0.5 * (lt.max() - lt.min())          # late half of the window in log time
    if k.sum() < 4: return np.nan, np.nan
    mm, bb = np.polyfit(lt[k], p[k], 1)
    if mm <= 0: return np.nan, np.nan
    t0 = float(np.exp(-bb / mm)); return np.log10(r ** 2 / (2.25 * t0)), t0

# field
rows = []
for _, l in FU.iterrows():
    for camp in ('pre', 'post'):
        d = DG[(f'{l.source}-{l.obs}', camp)]; fc = FC.loc[(l.source, l.obs, camp)]
        cj, t0 = cooper_jacob(np.asarray(d['tb'], float), np.asarray(d['pb'], float), d['ts'], d['te'], l.r)
        rows.append(dict(source=l.source, obs=l.obs, camp=camp, r=l.r, logD_theis=fc.theis_logD, logD_grf=fc.grf_logD, n_grf=fc.grf_n, logD_cj=cj, t0_cj=t0))
FD = pd.DataFrame(rows); FD.to_csv(f'{OUT}/tc_three_models_field.csv', index=False)

# v9 held-out, targeted zones
STG = {'pre': 'pre', 'post': 'HS1'}
def mcurve(R, camp, src, obs):
    c = R['curves'].get(STG[camp], {}).get(src)
    if c is None or obs not in c[1]: return None
    t, dp = np.asarray(c[0]), np.asarray(c[1][obs]) / 1e3; w = PD.WINDOWS.get((src, obs)); k = t <= w * (1 + 1e-9) if w else np.ones(len(t), bool)
    return t[k], dp[k]
rows = []
for f in sorted(glob.glob(f'{OUT}/site_v9_test_parts/patch_[0-9]*.pkl')):
    s = int(re.findall(r'_(\d+)\.pkl', f)[0]); R = pickle.load(open(f, 'rb'))
    for _, l in FU.iterrows():
        rec = dict(seed=s, source=l.source, obs=l.obs, r=l.r)
        for camp in ('pre', 'post'):
            c = mcurve(R, camp, l.source, l.obs)
            g = DF.diagnose(*c, float(c[0][-1]), sigma=PD.SIGMA.get((l.source, l.obs, camp), 0.03)) if c is not None else {'ok': False}
            th = gr = None; cj = t0 = np.nan
            if g['ok']:
                th = DF.fit_curve(g['tb'], g['pb'], g['ts'], g['te'], l.r, False); gr = DF.fit_curve(g['tb'], g['pb'], g['ts'], g['te'], l.r, True)
                cj, t0 = cooper_jacob(g['tb'], g['pb'], g['ts'], g['te'], l.r)
            rec.update({f'q_theis_{camp}': DF.quality(th), f'logD_theis_{camp}': th['logD'] if th else np.nan,
                        f'q_grf_{camp}': DF.quality(gr), f'logD_grf_{camp}': gr['logD'] if gr else np.nan, f'n_grf_{camp}': gr['n'] if gr else np.nan,
                        f'logD_cj_{camp}': cj, f't0_cj_{camp}': t0})
        rows.append(rec)
    print('seed', s, flush=True)
MD = pd.DataFrame(rows); MD.to_csv(f'{OUT}/tc_three_models_v9.csv', index=False)
