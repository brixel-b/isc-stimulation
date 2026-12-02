"""PROTOCOL v7 copy of calib_net.py: FIT_PROTO=v13, targets from link table v12 (usable links), curves saved, outputs _v7.
Original: Pre-stimulation calibration of the structural variants (v6 sensitivity protocol). Usage: python calib_net.py  -> out/concept_campaign/calib_net_v7_choice.json"""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]  # project root
import os, json, pickle, itertools, glob, numpy as np, pandas as pd
from multiprocessing import Pool
F = pd.read_csv(str(_ROOT / "data") + '/cri_paired_D_v12.csv'); OUT = 'out/concept_campaign/calib_net_v7'; os.makedirs(OUT, exist_ok=True); H = 10
VAR = {'sparse': dict(BG_P21='0.4'), 'dense': dict(BG_P21='1.2'), 'long': dict(BG_ALPHA='2.0'), 'short': dict(BG_ALPHA='3.0'), 'semicorr': dict(BG_SEMICORR='1')}
GRID = list(itertools.product(VAR, (1e4, 1e5, 1e6), (1e2, 1e3, 1e4), range(3, 9)))
def run(a):
    v, al, bg, sd = a; f = f'{OUT}/{v}_{al:.0e}_{bg:.0e}_{sd}.pkl'
    if os.path.exists(f): return
    os.environ.update(SITE_DX='0.5', SUB='1', BC='edge', SITE_L='80', ALPHA=str(al), BG=str(bg), R_INT='0.5', SS_M='1e-7', RATE_FAC=str(20 / H), OPEN_MODE='events', FIT_WINDOWS='1', LINE='1', SEG_RULES='1', OMP_NUM_THREADS='1', BG_P21='', BG_ALPHA='', BG_SEMICORR='0', FIT_PROTO='v13', SAVE_CURVES='1')
    os.environ.update(VAR[v])
    import importlib, sitesec; importlib.reload(sitesec)
    _, o, _ = sitesec.job(sd, full=False); L = o['links0']; r, t, s = [], [], []
    for _, x in F.iterrows():
        q = L[(x.source, x.obs)]; r.append(q[0])
        if x.usable and q[0] and q[3] > 0: t.append(np.log10(q[3] * H / x.T0)); s.append(np.log10(q[2] * H / x.S0))
    dp = [np.log10(q / sitesec.SRCDP[k][0]) for k, q in o['dpw']['pre'].items()]
    pickle.dump(dict(var=v, alpha=al, bg=bg, seed=sd, resp=np.mean(r), dlogT=np.median(t) if t else np.nan, dlogS=np.median(s) if s else np.nan, logdp=np.median(dp), nTS=len(t), links0=L, curves=o['curves']), open(f, 'wb'))
if __name__ == '__main__':
    with Pool(os.cpu_count()) as p: p.map(run, GRID, chunksize=1)
    df = pd.DataFrame([pickle.load(open(f, 'rb')) for f in glob.glob(f'{OUT}/*.pkl')])
    g = df.groupby(['var', 'alpha', 'bg'])[['resp', 'dlogT', 'dlogS', 'logdp']].median().reset_index()
    g['score'] = g.dlogT ** 2 + g.dlogS ** 2 + g.logdp ** 2 + 4 * (1 - g.resp) ** 2; g.to_csv('out/concept_campaign/calib_net_v7_summary.csv', index=False)
    ch = {v: dict(ALPHA=f"{r.alpha:.0e}", BG=f"{r.bg:.0e}", score=round(float(r.score), 2), resp=round(float(r.resp), 2)) for v, r in ((v, g[g['var'] == v].sort_values('score').iloc[0]) for v in VAR)}
    json.dump(ch, open('out/concept_campaign/calib_net_v7_choice.json', 'w'), indent=1); print(json.dumps(ch))
