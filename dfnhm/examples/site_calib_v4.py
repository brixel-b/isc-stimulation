import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]  # project root
import os, numpy as np, pandas as pd
from multiprocessing import Pool
F = pd.read_csv(str(_ROOT / "data") + '/cri_paired_D.csv')
def run(a):
    al, bg, ri, sd = a; ss = 1e-7
    os.environ.update(SITE_DX='0.5', SUB='1', BC='edge', SITE_L='80', ALPHA=str(al), BG=str(bg), R_INT=str(ri), SS_M=str(ss), RATE_FAC='1', OPEN_MODE='events')
    import importlib, sitesec; importlib.reload(sitesec)
    _, o, _ = sitesec.job(sd, full=False); L = o['links0']; t, s, r = [], [], []
    for _, f in F.iterrows():
        v = L[(f.source, f.obs)]; r.append(v[0])
        if v[0] and v[3] > 0: t.append(np.log10(v[3] / f.T0)); s.append(np.log10(v[2] / f.S0))
    dp = [np.log10(v / sitesec.SRCDP[k][0]) for k, v in o['dpw']['pre'].items()]
    return a, np.mean(r), np.median(t) if t else np.nan, np.median(s) if s else np.nan, np.median(dp)
if __name__ == '__main__':
    grid = [(al, bg, 0.5, sd) for al, bg in ((1e5, 1e5), (1e5, 1e4), (1e6, 1e6)) for sd in (3, 4, 5, 6)]
    with Pool(2) as p: R = p.map(run, grid)
    df = pd.DataFrame([(*a[:3], r, t, s, d) for a, r, t, s, d in R], columns=['alpha', 'bg', 'rint', 'resp', 'dlogT', 'dlogS', 'logdp_ratio'])
    g = df.groupby(['alpha', 'bg', 'rint']).median().round(2); g['score'] = ((g.dlogT + 1.3) ** 2 + (g.dlogS + 1.3) ** 2 + g.logdp_ratio ** 2 + 4 * (1 - g.resp) ** 2).round(2)
    print(g.sort_values('score').to_string()); df.to_csv('out/concept_campaign/site_calib_v4.csv')
