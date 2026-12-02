import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[0]  # project root
import os, sys, warnings, numpy as np
warnings.simplefilter('ignore')
os.environ.update(SITE_L='80', SITE_DX='0.5', SUB='1', ALPHA='1e5', BG='1e4', R_INT='0.5', SS_M='1e-7', RATE_FAC='1', FIT_WINDOWS='1', BC='edge', OPEN_MODE='events', OMP_NUM_THREADS='1')
sys.path.insert(0, str(_ROOT / "dfnhm/examples") + ''); sys.path.insert(0, str(_ROOT / "dfnhm") + '')
import sitesec as Z
rows = {}
for sd in range(3, 11):
    S = Z.setup(sd); net = S['model'].net
    for k in Z.IVS:
        rows.setdefault(k, []).append((S['intv'][k].sum(), len(Z_f) if (Z_f := []) else 0))
    # crossing fractures via setup's ivgeo is internal; recompute: segments flagged as interval
print('interval segments flagged (intv) per network, seeds 3-10:')
for k, v in rows.items():
    n = [a for a, _ in v]; print(f'  {k:8s} {n}   STRUCT={Z.STRUCT[k]}  T0={Z.T0_IV.get(k, np.nan):.1e}  seg length {np.hypot(*(Z.IVSEG[k][1]-Z.IVSEG[k][0])):.2f} m')
