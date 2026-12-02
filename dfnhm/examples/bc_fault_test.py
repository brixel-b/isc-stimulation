import os, sys, pickle, numpy as np
from multiprocessing import Pool
VARS = {'default': dict(BC='edge'), 'fault_noflow': dict(BC='faultnoflow'), 'all_noflow': dict(BC='noflow'), 'taper25': dict(BC='edge', TAPER_R='25')}
def run(a):
    v, sd = a; os.environ.update(dict(SITE_L='80', SITE_DX='0.5', SUB='1', ALPHA='1e5', BG='1e4', R_INT='0.5', SS_M='1e-7', RATE_FAC='1', OPEN_MODE='events', TAPER_R='0') | VARS[v])
    import importlib, sitesec as Z; importlib.reload(Z)
    _, o, _ = Z.job(sd); return a, o
if __name__ == '__main__':
    with Pool(2) as p: R = dict(p.map(run, [(v, sd) for v in VARS for sd in (3, 4)]))
    pickle.dump(R, open('/tmp/bc_fault.pkl', 'wb'))
