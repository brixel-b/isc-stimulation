import os, sys, time, warnings, numpy as np
os.environ.update(SITE_L='80', SITE_DX='0.5', SUB='1', ALPHA='1e5', BG='1e4', R_INT='0.5', SS_M='1e-7', RATE_FAC='1', FIT_WINDOWS='1',
                  BC='edge', TAPER_R='0', DELTA='80e-6', EV_DIST='1.0', F_CLOSE='0.35', OPEN_MODE='events', OMP_NUM_THREADS='1')
sys.path.insert(0, '/home/claude/v4/zip/dfnhm/examples'); sys.path.insert(0, '/home/claude/v4/zip/dfnhm'); warnings.simplefilter('ignore')
import sitesec as Z, concept_campaign as cc
S = Z.setup(3); m = S['model']; net = m.net; fl = m.fluid
b, s = Z.insitu(S, S['bz'])
u = S['sub']; from dfnhm.mechanics import barton_bandis
bb, comp = barton_bandis(S['bz'], u['sn'], m.mech)
frac_store = np.sum(u['l'] * (np.where(u['bh'], 0, comp) + bb * fl.c_w))   # m^2/Pa (per m thickness)
mat_store = S['s_m'] * net.seg_len.sum()
print(f"domain storage per m thickness: fractures {frac_store:.2e}, matrix {mat_store:.2e} m2/Pa (matrix share {mat_store/(mat_store+frac_store):.0%})")
bhS = {k: np.sum((s * net.seg_len)[S['bh'] & (S['dist'][k] < 7)]) for k in Z.IVS}
print(f"model storage of a packed interval (borehole segments, per m thickness): median {np.median(list(bhS.values())):.1e} m2/Pa; H = {cc.H} m")
for Vw, cs in ((0.02, 4.5e-10), (0.02, 5e-9)):
    print(f"  field-like interval compliance V={Vw} m3, c={cs:.0e} 1/Pa -> {Vw*cs:.1e} m3/Pa -> per m thickness {Vw*cs/cc.H:.1e} m2/Pa")
t0 = time.time(); sd, out, dt = Z.job(3); print(f'full job (pre + 6 stimulations + 7 sources x 2): {dt:.0f} s')
