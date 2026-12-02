import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[0]  # project root
import os, sys, warnings, numpy as np
warnings.simplefilter('ignore')
os.environ.update(SITE_L='80', SITE_DX='0.5', SUB='1', ALPHA='1e5', BG='1e4', R_INT='0.5', SS_M='1e-7', RATE_FAC='1', FIT_WINDOWS='1',
                  BC='edge', OPEN_MODE='events', BH_STORE='field', OMP_NUM_THREADS='1')
sys.path.insert(0, str(_ROOT / "dfnhm/examples") + ''); sys.path.insert(0, str(_ROOT / "dfnhm") + '')
import sitesec as Z, proto_domain as PD, concept_campaign as cc
from dfnhm.model import LinearTransient, decade_grid
from dfnhm.flow import laplacian
import scipy.sparse as sp
S = Z.setup(9); m = S['model']; net = m.net; b, s = Z.insitu(S, S['bz']); sol = LinearTransient(m, b=b, s=s)
A = laplacian(net, b ** 3 / (12 * m.fluid.mu)); dirn = np.asarray(net.outer_nodes)
src = 'inj2p4'; nm, q0, q1, dur = Z.SRC[src]; Q = q0 * PD.MLMIN / cc.H; t = decade_grid(1.0, dur, 12)
x = np.zeros(len(sol.free)); qv = np.zeros(len(sol.free)); qv[sol.pos[net.wells[src]]] = Q
worst = (0, None); flux = 0.0
for k in range(1, len(t)):
    dt = t[k] - t[k - 1]; rhs = sol.Cf / dt * x + qv; M = sol.Aff + sp.diags(sol.Cf / dt)
    xn = sol.solve(dt, rhs, refine=0); r0 = np.linalg.norm(M @ xn - rhs) / np.linalg.norm(rhs)
    xr = sol.solve(dt, rhs, refine=5); r5 = np.linalg.norm(M @ xr - rhs) / np.linalg.norm(rhs)
    if r0 > worst[0]: worst = (r0, (dt, r0, r5, np.linalg.norm(M @ xr - rhs), np.linalg.norm(rhs), np.abs(xr).max()))
    p = np.zeros(len(net.nodes)); p[sol.free] = xr; flux += dt * np.sum(-(A[dirn] @ p)); x = xr
print('worst step: dt %.3g s, rel residual LU %.2e -> refined %.2e; |res| %.2e, |rhs| %.2e, max x %.3g' % worst[1])
inj = Q * t[-1]; print('mass balance with refinement: %.2e' % (abs(inj - np.sum(sol.Cf * x) - flux) / inj))
Mx = (sol.Aff + sp.diags(sol.Cf / 1e5)); d = Mx.diagonal(); off = np.abs(Mx - sp.diags(d)).sum(1).A1
print('rows: min diag %.2e, max diag %.2e; cond-estimate scale ratio %.1e' % (d.min(), d.max(), d.max() / d.min()))
