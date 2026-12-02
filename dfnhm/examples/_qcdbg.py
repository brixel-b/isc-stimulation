exec(open('_qc10.py').read().split("t=time.time()")[0])
import numpy as np, scipy.sparse as sp
from dfnhm.model import LinearTransient, decade_grid
PD.FAC = Z.FAC; S = Z.setup(10); m = S['model']; net = m.net; b, s = Z.insitu(S, S['bz']); sol = LinearTransient(m, b=b, s=s)
src = 'inj2p4'; nm, q0, q1, dur = Z.SRC[src]; Q = q0 * PD.MLMIN / Z.cc.H; t = decade_grid(1.0, dur, 12)
x = np.zeros(len(sol.free)); qv = np.zeros(len(sol.free)); w = sol.pos[net.wells[src]]; qv[w] = Q
print('n free', len(sol.free), 'Cf min/max', sol.Cf.min(), sol.Cf.max(), 'diag min/max', sol.Aff.diagonal().min(), sol.Aff.diagonal().max())
for k in range(1, len(t)):
    dt = t[k] - t[k - 1]; rhs = sol.Cf / dt * x + qv; xn = sol.solve(dt, rhs); M = sol.Aff + sp.diags(sol.Cf / dt)
    r = M @ xn - rhs; rel = np.linalg.norm(r) / np.linalg.norm(rhs)
    if rel > 3e-5:
        i = np.argsort(-np.abs(r))[:3]; print(f't={t[k]:.3g} dt={dt:.3g} rel={rel:.1e} |rhs|={np.linalg.norm(rhs):.2e} top r {np.abs(r[i])} at {i} (src {w}) x={xn[i]} Mrow sum {[abs(M[j]).sum() for j in i]}'); break
    x = xn
