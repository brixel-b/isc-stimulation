"""Candidate above-threshold networks (not calibrated to the site): same metrics as perc_concept."""
import os, sys, pickle, numpy as np, pandas as pd, importlib
from multiprocessing import Pool
import perc_concept as PC
CAND = {'dense_bg1e4': dict(BG_P21='1.2', ALPHA='1e5', BG='1e4'), 'dense_bg1e5': dict(BG_P21='1.2', ALPHA='1e5', BG='1e5'), 'base_bg1e5': dict(ALPHA='1e5', BG='1e5')}
OUT = 'out/concept_campaign/perc_above'; os.makedirs(OUT, exist_ok=True)
def run(a):
    v, sd, mode = a; f = f'{OUT}/{v}_{mode}_{sd}.pkl'
    if os.path.exists(f): return
    os.environ.update(SITE_DX='0.5', SUB='1', BC='edge', SITE_L='80', R_INT='0.5', SS_M='1e-7', RATE_FAC='2', LINE='1', SEG_RULES='1', OMP_NUM_THREADS='1', BG_P21='', BG_ALPHA='', DELTA='80e-6', EV_DIST='1.0', F_CLOSE='0.35', OPEN_MODE=mode)
    os.environ.update(CAND[v]); import sitesec as Z; importlib.reload(Z); Z.OPEN_MODE = mode
    S = Z.setup(sd); bz = S['bz'].copy()
    for h in Z.ORDER: bz, _ = Z.stimulate(S, bz, h)
    out = dict(var=v, seed=sd, mode=mode)
    for Tc in (1e-8, 1e-9):
        pre, _ = PC.metrics(S, S['bz'], Tc); post, _ = PC.metrics(S, bz, Tc); t = f'{np.log10(Tc):.0f}'
        for k in pre: out[f'{k}_pre_{t}'] = pre[k]; out[f'{k}_post_{t}'] = post[k]
    pickle.dump(out, open(f, 'wb'))
if __name__ == '__main__':
    with Pool(2) as p: p.map(run, [(v, sd, 'events') for v in CAND for sd in range(3, 11)], chunksize=1)
    import glob; df = pd.DataFrame([pickle.load(open(f, 'rb')) for f in glob.glob(f'{OUT}/*.pkl')])
    print(df.groupby('var')[[c for c in df if c.endswith('-8')]].median().round(2).T.to_string())
