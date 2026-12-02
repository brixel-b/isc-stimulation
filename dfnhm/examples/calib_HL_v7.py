"""PROTOCOL v7 (2 Dec 2026): copy of calib_HL.py. Changes: FIT_PROTO=v13 (simulated curves fitted with protocol v1.3), targets T0/S0/D0 from
link table v12 (23 usable links), response fraction over all 36 links; curves saved; outputs in calib_HL_v7. Everything else as v6.
Original: Pre-stimulation calibration after the conditioning fix: fault-zone factor x background factor x slab thickness x source type.
Thickness H enters only as the rate per metre (RATE_FAC = 20/H); field-equivalent T and S = fitted per-metre values x H. Pre-stimulation data only."""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]  # project root
import os, sys, pickle, itertools, numpy as np, pandas as pd
from multiprocessing import Pool
F = pd.read_csv(str(_ROOT / "data") + '/cri_paired_D_v12.csv'); OUT = 'out/concept_campaign/calib_HL_v7'; os.makedirs(OUT, exist_ok=True)
GRID = list(itertools.product((1e4, 1e5, 1e6), (1e3, 1e4, 1e5), (5, 10, 20, 40), (1, 0), range(3, 9)))
def run(a):
    al, bg, H, line, sd = a; f = f'{OUT}/{al:.0e}_{bg:.0e}_{H}_{line}_{sd}.pkl'
    if os.path.exists(f): return
    os.environ.update(SITE_DX='0.5', SUB='1', BC='edge', SITE_L='80', ALPHA=str(al), BG=str(bg), R_INT='0.5', SS_M='1e-7', RATE_FAC=str(20 / H), OPEN_MODE='events', FIT_WINDOWS='1', LINE=str(line), OMP_NUM_THREADS='1', FIT_PROTO='v13', SAVE_CURVES='1')
    import importlib, sitesec; importlib.reload(sitesec)
    _, o, _ = sitesec.job(sd, full=False); L = o['links0']; r, t, s, d = [], [], [], []
    for _, x in F.iterrows():
        v = L[(x.source, x.obs)]; r.append(v[0])
        if x.usable and v[0] and v[3] > 0: t.append(np.log10(v[3] * H / x.T0)); s.append(np.log10(v[2] * H / x.S0)); d.append(np.log10(v[1] / x.D0))
    dp = [np.log10(v / sitesec.SRCDP[k][0]) for k, v in o['dpw']['pre'].items()]
    qc = max(max(v['mb'], v['res']) for kq, st in o['qc'].items() if kq != 'cond' for v in st.values())
    pickle.dump(dict(alpha=al, bg=bg, H=H, line=line, seed=sd, resp=np.mean(r), dlogT=np.median(t) if t else np.nan, dlogS=np.median(s) if s else np.nan,
                     dlogD=np.median(d) if d else np.nan, logdp=np.median(dp), cond=max(o['qc']['cond'].values()), qc=qc, nTS=len(t), links0=L, curves=o['curves']), open(f, 'wb'))
if __name__ == '__main__':
    with Pool(os.cpu_count()) as p: p.map(run, GRID, chunksize=1)
    import glob; df = pd.DataFrame([pickle.load(open(f, 'rb')) for f in glob.glob(f'{OUT}/*.pkl')]); df.drop(columns=['links0', 'curves']).to_csv('out/concept_campaign/calib_HL_v7.csv', index=False); print('done', len(df))
