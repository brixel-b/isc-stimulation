import time, numpy as np, inv1_core as I
t0 = time.time(); Fw = I.Forward(27); t1 = time.time(); print('setup %.1f s' % (t1 - t0)); print(Fw.len_share)
z = np.zeros(I.NE)
for post in (False, True):
    t1 = time.time(); sim = Fw.simulate(z, z, 0.0, post); t2 = time.time()
    f = I.features(sim, Fw.F, post, Fw.H, Fw.m.fluid.rho_g); t3 = time.time()
    print('post' if post else 'pre', 'simulate %.1f s, features %.1f s' % (t2 - t1, t3 - t2), 'theis ok', sum(np.isfinite(v['logT']) for v in f.values()), 'of', len(f))
F = Fw.F; f0 = I.features(Fw.simulate(z, z, 0.0, False), F, False, Fw.H, Fw.m.fluid.rho_g)
d = [(f0[(r.source, r.obs)]['logT'] - np.log10(r.T0)) for r in F.itertuples() if np.isfinite(r.T0)]
print('v11 vs field logT (fixed windows): median %.2f' % np.nanmedian(d), np.round(d, 2))
