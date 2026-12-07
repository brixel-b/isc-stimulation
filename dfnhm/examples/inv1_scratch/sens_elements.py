"""INV1 scoping (7 Dec 2026, exploratory): which data rows respond to each element's T (realisation 27, v11, +0.5 log on one element)."""
import numpy as np, inv1_core as I
fw = I.Forward(27); z = np.zeros(I.NE)
for post in (False, True):
    f0 = I.features(fw.simulate(z, z, 0.0, post), fw.F, post, fw.H, fw.m.fluid.rho_g)
    print('POST' if post else 'PRE')
    for e in range(I.NE):
        mT = z.copy(); mT[e] = 0.5; f1 = I.features(fw.simulate(mT, z, 0.0, post), fw.F, post, fw.H, fw.m.fluid.rho_g)
        d = {p: max(abs(f1[p]['logT'] - f0[p]['logT']) if np.isfinite(f0[p]['logT']) and np.isfinite(f1[p]['logT']) else 0, abs(f1[p]['logdp'] - f0[p]['logdp'])) for p in f0}
        top = sorted(d.items(), key=lambda kv: -kv[1])[:4]
        print(f'  {I.ELEM[e]:9s} max {max(d.values()):.3f}  n>0.05 {sum(v > 0.05 for v in d.values()):2d}  top: ' + ', '.join(f'{p[0]}>{p[1]} {v:.2f}' for p, v in top))
