"""v6 site-model convergence (benchmark): one network, one mesh size; links before/after all stimulations.
usage: python conv_v6.py SEED DX [dt]   -> out/concept_campaign/conv_v6/SEED_DX.pkl ; with 'dt': also 6 and 48 steps/decade + mass balance."""
import os, sys, pickle, time
sd, dx = int(sys.argv[1]), sys.argv[2]
os.environ.update(SITE_L='80', SITE_DX=dx, SUB='1', R_INT='0.5', SS_M='1e-7', RATE_FAC='2', FIT_WINDOWS='1', TAPER_R='0', DELTA='80e-6', EV_DIST='1.0',
                  F_CLOSE='0.35', OMP_NUM_THREADS='1', ALPHA='1e5', BG='1e3', LINE='1', SEG_RULES='1', BC='edge', MATCH_SRC_DP='0', OPEN_MODE='events', TAG='_conv')
import sitesec as Z, proto_domain as PD
from dfnhm.model import decade_grid as G0
t0 = time.time(); PD.FAC = Z.FAC; S = Z.setup(sd); bz = S['bz']
for h in Z.ORDER: bz, _ = Z.stimulate(S, bz, h)
links = lambda z, post: {k: (v[1], v[2]) for k, v in Z.fieldlinks(Z.tests(S, z, post)).items() if v[0] and v[1] > 0 and v[2] > 0}
out = dict(nodes=len(S['model'].net.nodes), nsub=len(S['sub']['sid']), base={p: links(z, p) for p, z in ((False, S['bz']), (True, bz))})
if len(sys.argv) > 3:
    out['qc'] = Z.qc(S, S['bz'])
    for n in (6, 48):
        PD.decade_grid = lambda a, b, _n=12, n=n: G0(a, b, n); out[f'dt{n}'] = {p: links(z, p) for p, z in ((False, S['bz']), (True, bz))}
    PD.decade_grid = G0
os.makedirs('out/concept_campaign/conv_v6', exist_ok=True); pickle.dump(out, open(f'out/concept_campaign/conv_v6/{sd}_{dx}.pkl', 'wb'))
print(sd, dx, 'nodes', out['nodes'], 'resp', len(out['base'][False]), len(out['base'][True]), '%.0f s' % (time.time() - t0), flush=True)
