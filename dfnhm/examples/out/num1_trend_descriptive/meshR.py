import os, sys, json, numpy as np
sys.path.insert(0, '/home/claude/audited/dfnhm/examples'); sys.path.insert(0, '/home/claude/audited/dfnhm'); os.chdir('/home/claude/audited/dfnhm/examples')
dx, seed = sys.argv[1], int(sys.argv[2])
import inv1_core as I
_c = I.configure; I.configure = lambda: (_c(), os.environ.update(SITE_DX=dx))[0]
from adjoint_loc_v1 import load_state
from dfnhm.flow import L_MIN
fw = I.Forward(seed); net = fw.m.net; x1, _ = load_state(seed); NE = I.NE; u = fw.u
b, s = fw.properties(x1[:NE], x1[NE:2*NE], x1[2*NE]); T = b**3
ls = net.seg_len; fid = net.seg_fid; nf = int(fid.max()) + 1
R_seg = np.bincount(fid, np.maximum(ls, L_MIN) / T, nf)                 # what the solver sees (floor)
R_seg_nofloor = np.bincount(fid, ls / T, nf)
# sub-cell resistance with the same multipliers: reconstruct per-sub-cell b used inside properties()
e = fw.el; fT = np.ones(len(e)); k = e >= 0; fT[k] = 10.0 ** np.asarray(x1[:NE])[e[k]]
bsub = fw.b0 * fT ** (1 / 3); R_sub = np.bincount(u['fid'], u['l'] / bsub ** 3, nf)
tun = np.zeros(nf); 
r = R_seg_nofloor / R_sub
print(json.dumps(dict(dx=dx, ratio_nofloor_median=float(np.nanmedian(r)), ratio_nofloor_p01_p99=[float(np.nanpercentile(r, 1)), float(np.nanpercentile(r, 99))],
                      ratio_floor_p99=float(np.nanpercentile(R_seg / R_sub, 99)), sid_len_check=float(np.abs(np.bincount(u['sid'], u['l'], len(ls)) - ls).max()),
                      seg_fid_vs_sub_fid=float(np.mean(fid[u['sid']] == u['fid'])))))
np.save(f'/tmp/Rsub_{dx}.npy', R_sub); np.save(f'/tmp/b0stats_{dx}.npy', np.array([np.bincount(u['fid'], u['l']*np.log10(fw.b0), nf)/np.maximum(np.bincount(u['fid'], u['l'], nf),1e-30)]))
