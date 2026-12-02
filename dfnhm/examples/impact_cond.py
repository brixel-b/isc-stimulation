import os, sys, pickle
from multiprocessing import Pool
os.environ.update(dict(BC='edge', SITE_L='80', SITE_DX='0.5', SUB='1', ALPHA='1e5', BG='1e4', R_INT='0.5', SS_M='1e-7', RATE_FAC='1', FIT_WINDOWS='1', TAPER_R='0', DELTA='80e-6', EV_DIST='1.0', F_CLOSE='0.35', OMP_NUM_THREADS='1'))
OUT = 'out/concept_campaign/impact_parts'; os.makedirs(OUT, exist_ok=True)
def run(a):
    sd, mode = a; f = f'{OUT}/{mode}_{sd}.pkl'
    if os.path.exists(f): return
    os.environ['OPEN_MODE'] = mode
    import sitesec as Z
    Z.OPEN_MODE = mode
    _, o = Z.job(sd)[:2]; pickle.dump(o, open(f, 'wb'))
if __name__ == '__main__':
    jobs = [(sd, m) for sd in map(int, sys.argv[1:]) for m in ('events', 'events_rot')]
    with Pool(min(len(jobs), os.cpu_count())) as p: p.map(run, jobs, chunksize=1)
    print('done', sorted(os.listdir(OUT)))
