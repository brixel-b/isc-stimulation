"""Reciprocity of the linear transient solver: the pressure at B for injection at A equals the pressure at A for the same injection
at B (symmetric conductance matrix, diagonal storage). Site model v6, pre-stimulation state, 3 networks, all interval pairs,
field-protocol time grid. Reports max |pAB - pBA| / max|pAB| per pair."""
import os, json, numpy as np
os.environ.update(SITE_L='80', SITE_DX='0.5', SUB='1', R_INT='0.5', SS_M='1e-7', RATE_FAC='2', FIT_WINDOWS='1', TAPER_R='0', OMP_NUM_THREADS='1',
                  ALPHA='1e5', BG='1e3', LINE='1', SEG_RULES='1', BC='edge', MATCH_SRC_DP='0', OPEN_MODE='events', TAG='_recip')
import sitesec as Z, proto_domain as PD
from dfnhm.model import LinearTransient, decade_grid
PD.FAC = Z.FAC; out = []
for sd in (3, 10, 25):
    S = Z.setup(sd); m = S['model']; net = m.net; b, s = Z.insitu(S, S['bz']); sol = LinearTransient(m, b=b, s=s)
    W = {k: sol.pos[v] for k, v in net.wells.items() if v in sol.pos.__class__.__dict__ or True}
    names = [k for k in net.wells]; t = decade_grid(1.0, 3600.0, 12); Q = 1e-5
    resp = {}
    for a in names:
        x = np.zeros(len(sol.free)); q = np.zeros(len(sol.free)); q[sol.pos[net.wells[a]]] = Q; rec = []
        for k in range(1, len(t)):
            dt = t[k] - t[k - 1]; x = sol.solve(dt, sol.Cf / dt * x + q); rec.append(x.copy())
        resp[a] = np.array(rec)
    for i, a in enumerate(names):
        for bb in names[i + 1:]:
            pab = resp[a][:, sol.pos[net.wells[bb]]]; pba = resp[bb][:, sol.pos[net.wells[a]]]
            out.append(dict(seed=sd, a=a, b=bb, peak=float(np.abs(pab).max()), rel=float(np.abs(pab - pba).max() / max(np.abs(pab).max(), 1e-300))))
rel = np.array([o['rel'] for o in out]); print(f'{len(out)} pairs x time steps: max relative asymmetry {rel.max():.1e}, median {np.median(rel):.1e}')
json.dump(out, open('out/concept_campaign/reciprocity_check.json', 'w'))
