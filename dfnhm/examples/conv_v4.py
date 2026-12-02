import os, sys, pickle, numpy as np
sd, dx = int(sys.argv[1]), sys.argv[2]
os.environ.update(BC='edge', SITE_L='80', ALPHA='1e5', BG='1e4', R_INT='0.5', LINE='1', SUB='1', SS_M='1e-7', RATE_FAC='1', OPEN_MODE='events', SITE_DX=dx)
import concept_campaign, numerics_check as N
S, bz = N.state(sd); r = {p: N.links(S, z, p) for p, z in ((False, S['bz']), (True, bz))}
out = dict(r=r, nodes=len(S['model'].net.nodes), nsub=len(S['sub']['sid']))
if len(sys.argv) > 3:   # dt and mass-balance checks
    out['mb'] = N.massbal(S, S['bz'])
    N.PD.decade_grid = lambda a, b, n=12: N.G0(a, b, 48); out['fine_t'] = {p: N.links(S, z, p) for p, z in ((False, S['bz']), (True, bz))}
pickle.dump(out, open(f'/tmp/v4_{sd}_{dx}.pkl', 'wb')); print(sd, dx, 'nodes', out['nodes'], 'subcells', out['nsub'], 'resp', len(r[False]), len(r[True]))
