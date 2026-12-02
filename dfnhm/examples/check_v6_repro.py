"""Check that sitesec/proto_domain with FIT_PROTO unset reproduce a stored v6 calibration run exactly (calib_HL 1e5_1e3_10_1 seed 3),
and that FIT_PROTO=v13 runs. Usage: python check_v6_repro.py v6|v13"""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]  # project root
import os, sys, pickle, numpy as np, pandas as pd
mode = sys.argv[1]
os.environ.update(SITE_DX='0.5', SUB='1', BC='edge', SITE_L='80', ALPHA='1e5', BG='1e3', R_INT='0.5', SS_M='1e-7', RATE_FAC=str(20 / 10), OPEN_MODE='events',
                  FIT_WINDOWS='1', LINE='1', OMP_NUM_THREADS='1', SAVE_CURVES='1')
if mode == 'v13': os.environ['FIT_PROTO'] = 'v13'
import sitesec
F = pd.read_csv(str(_ROOT / "data") + '/cri_paired_D.csv'); H = 10
_, o, dt = sitesec.job(3, full=False); L = o['links0']; r, t, s = [], [], []
for _, x in F.iterrows():
    v = L[(x.source, x.obs)]; r.append(v[0])
    if v[0] and v[3] > 0: t.append(np.log10(v[3] * H / x.T0)); s.append(np.log10(v[2] * H / x.S0))
new = dict(resp=np.mean(r), dlogT=np.median(t), dlogS=np.median(s), logdp=np.median([np.log10(v / sitesec.SRCDP[k][0]) for k, v in o['dpw']['pre'].items()]))
ref = pickle.load(open('out/concept_campaign/calib_HL/1e+05_1e+03_10_1_3.pkl', 'rb'))
print(mode, f'{dt:.0f} s', {k: round(float(v), 6) for k, v in new.items()})
print('ref ', {k: round(float(ref[k]), 6) for k in new})
print('curves saved:', sorted(o['curves']) if o['curves'] else None)
if mode == 'v6': print('IDENTICAL' if all(np.isclose(new[k], ref[k], rtol=1e-9, atol=1e-12) for k in new) else 'DIFFERENT')
