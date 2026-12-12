import os, sys, json, numpy as np
sys.path.insert(0, '/home/claude/audited/dfnhm/examples'); sys.path.insert(0, '/home/claude/audited/dfnhm'); os.chdir('/home/claude/audited/dfnhm/examples')
dx, seed = sys.argv[1], int(sys.argv[2])
import inv1_core as I
_c = I.configure; I.configure = lambda: (_c(), os.environ.update(SITE_DX=dx, **({"TUN_BUF": os.environ["TB"]} if "TB" in os.environ else {})))[0]
from adjoint_loc_v1 import load_state
from dfnhm.flow import solve
fw = I.Forward(seed); net = fw.m.net; x1, x2 = load_state(seed); NE = I.NE
b, s = fw.properties(x1[:NE], x1[NE:2*NE], float(os.environ.get("TUNOV", x1[2*NE]))); T = b**3 / (12 * fw.m.fluid.mu)
dr = np.asarray(fw.S['drained']); src = 'inj1p1'; q = np.zeros(len(net.nodes)); q[net.wells[src]] = 1e-7
p, _ = solve(net, T, dr, np.zeros(len(dr)), q=q)
obs = sorted({o for s_, o in fw.pairs if s_ == src})
# storage per unit: total nodal C and per-well
lt = fw.LT(fw.m, b=b, s=s)
print(json.dumps(dict(dx=dx, n_drained=int(len(dr)), steady_logdp={o: float(np.log10(p[net.wells[o]])) for o in obs + [src]},
                      C_total=float(lt.C.sum()), C_src=float(lt.C[net.wells[src]]), deg_src=int(((net.seg_i == net.wells[src]) | (net.seg_j == net.wells[src])).sum()))))
