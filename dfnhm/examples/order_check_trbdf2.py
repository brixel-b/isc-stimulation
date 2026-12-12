import os, sys, numpy as np
sys.path.insert(0, '/home/claude/audited/dfnhm/examples'); sys.path.insert(0, '/home/claude/audited/dfnhm'); os.chdir('/home/claude/audited/dfnhm/examples')
os.environ.update(SITESEC='sitesec_v13', M14_EPS_LAMBDA='0.5')
import inv1_core as I
_c = I.configure; I.configure = lambda: (_c(), os.environ.update(SITE_DX='0.25'))[0]
from adjoint_loc_v1 import load_state
from dfnhm.model import decade_grid
fw = I.Forward(27); x1, _ = load_state(27); NE = I.NE; net = fw.m.net
b, s = fw.properties(x1[:NE], x1[NE:2*NE], x1[2*NE])
src = 'inj1p1'; obs = [o for s_, o in fw.pairs if s_ == src]; tq = np.logspace(0, np.log10(3000), 25)
for sch in ('be', 'trbdf2'):
    os.environ['TIME_SCHEME'] = sch; res = {}
    for n in (6, 12, 24, 48, 96):
        sol = fw.LT(fw.m, b=b, s=s); t = np.asarray(decade_grid(1.0, 3000.0, n))
        tt, rec = sol.run(t, q={net.wells[src]: 1e-7}, record=[net.wells[o] for o in obs])
        res[n] = np.array([np.interp(np.log(tq), np.log(tt[1:]), np.log10(np.maximum(rec[1:, i], 1e-30))) for i in range(len(obs))])
        if n == 12: mb = sol.run_mass(t, {net.wells[src]: 1e-7})['rel_mass_error']
    ref = res[96]; ok = ref >= (ref.max(axis=1, keepdims=True) - 2)          # dp within 2 decades of each observer's final dp
    d = [np.percentile(np.abs(res[2 * n] - res[n])[ok], 95) for n in (6, 12, 24, 48)]
    print(sch, 'p95 |dlog dp| successive doublings (dp > 1% of final):', np.round(d, 4), 'ratios', np.round(np.array(d[:-1]) / np.array(d[1:]), 2), 'mass err dt12 %.1e' % mb)
