import os, sys, time, warnings, numpy as np
os.environ.update(SITE_L='80', SITE_DX='0.5', SUB='1', ALPHA='1e5', BG='1e4', R_INT='0.5', SS_M='1e-7', RATE_FAC='1', FIT_WINDOWS='1',
                  BC='edge', TAPER_R='0', DELTA='80e-6', EV_DIST='1.0', F_CLOSE='0.35', OPEN_MODE='events', OMP_NUM_THREADS='1')
sys.path.insert(0, '/home/claude/v4/zip/dfnhm/examples'); sys.path.insert(0, '/home/claude/v4/zip/dfnhm'); sys.path.insert(0, '/home/claude/dfn')
warnings.simplefilter('ignore')
import pickle
import sitesec as Z
from dfnhm.flow import laplacian, L_MIN
import dfn_flow_solver as fs
sd = int(sys.argv[1]) if len(sys.argv) > 1 else 3
t0 = time.time(); S = Z.setup(sd); print(f'setup {time.time()-t0:.0f} s')
m = S['model']; net = m.net; fl = m.fluid
b, s = Z.insitu(S, S['bz']); T = b**3 / (12 * fl.mu)
C_true = T / net.seg_len; C_used = T / np.maximum(net.seg_len, L_MIN)
print(f'nodes {len(net.nodes)}, segments {len(net.seg_len)}, sub-cells {len(S["sub"]["sid"])}')
short = net.seg_len < L_MIN
print(f'segments shorter than L_MIN={L_MIN} m: {short.sum()} ({100*short.mean():.2f}%), shortest {net.seg_len.min():.2e} m')
print(f'conductance contrast (as used) {C_used.max()/C_used.min():.1e}; borehole segs {S["bh"].sum()}, T range {T.min():.1e}..{T.max():.1e} m3/(Pa s)')
print('interval snap distances [m]:', {k: round(v, 2) for k, v in S['snap'].items() if v > 0.05})
pickle.dump(dict(T=T, s=s, seg_len=net.seg_len, si=net.seg_i, sj=net.seg_j, outer=np.asarray(net.outer_nodes),
                 wells={k: int(v) for k, v in net.wells.items()}, n=len(net.nodes), bh=S['bh']), open(f'/home/claude/v4/probe/state{sd}.pkl', 'wb'))
