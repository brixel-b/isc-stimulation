"""Baseline characterisation of the calibrated v15 model (Phase 2a + A1: F +2.0, H 40 m, point source) vs v13 (F +3.5, H 5 m), at the
PRIOR CENTRE of the 19 local multipliers (no Phase 2b inversion yet). DESCRIPTIVE (requested by Bernard 13 Dec 2026 21:46, before Phase
2b). Per version and network: geometry with segment log T, conducting flag, P2M state_metrics (p/p_c, T*_w, T*_tun, pair distance d,
backbone L_flow/L90, d_int per stimulation interval, invasion percolation T*_IP, r_b and the location of the binding constriction),
simulated constant-rate tests for the 36 field pairs (pre-stimulation design) and their features (logT, logS, logdp, dp_end).
Usage: python3 v15_char.py VER SEED   -> out/v15_char/{VER}_r{SEED}.npz (never overwritten)"""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); os.chdir(HERE)
ver, sd = sys.argv[1], int(sys.argv[2]); OUT = os.path.join(HERE, 'out', 'v15_char'); os.makedirs(OUT, exist_ok=True)
fn = os.path.join(OUT, f'{ver}_r{sd}.npz'); assert not os.path.exists(fn), fn
import p2m_metrics as PM
if ver == 'v13': PM.setup_env()
else:
    os.environ.update(SITESEC='sitesec_v15', M14_EPS_LAMBDA='0.5', TIME_SCHEME='trbdf2', FEAT_GRID='fixed',
                      CAL_FILE=os.path.join(HERE, 'out', 'concept_campaign', 'v15_calibration.json'), ENV_OVERRIDE=json.dumps({'SITE_DX': '0.25'}))
    import concept_model_v15 as CM
    _s, _b = CM._seg, CM.build
    def seg(c, strike, l): PM._REC.append(np.asarray(l, float).copy()); return _s(c, strike, l)
    def build(*a, **k): PM._REC.clear(); return _b(*a, **k)
    CM._seg, CM.build = seg, build
import inv1_core as I, run_inv1_field as R
import perc4_radial_theory as P4
fw = PM.forward(sd); R._FWS[sd] = fw; ne = I.NE; z = np.zeros(ne)
b, s = fw.properties(z, z, 0.0); m = fw.m; net = m.net
M = PM.state_metrics(fw, b)
# binding-constriction locations (same rule as P2M M5)
si, sj, n, a_to, a_seg, ptr = PM._graph(net); X = np.asarray(net.nodes); bh = np.asarray(fw.S['bh'], bool)
Tlog = np.log10(m.fluid.rho_g * b ** 3 / (12 * m.fluid.mu)); Tadj = np.where(bh, Tlog.max() + 5, Tlog)[a_seg]
bott = {}
for k in PM.INTERVALS:
    if k not in net.wells: continue
    s0 = int(net.wells[k]); d = np.hypot(*(X - X[s0]).T); Tq, rq, sq = P4.invasion_from(n, ptr, a_to, Tadj, a_seg, s0, d)
    k25 = np.searchsorted(rq, 25, side='left') + 1 if (rq >= 25).any() else len(Tq); i_b = int(np.argmin(Tq[:k25])); sb = sq[i_b]
    bott[k] = [float(v) for v in 0.5 * (X[si[sb]] + X[sj[sb]])] + [float(Tq[i_b])]
sim = fw.simulate(z, z, 0.0, False); F = R.pd.read_csv(os.path.join(R.DATA, 'cri_paired_D_v12.csv'))
feat = I.features(sim, F, False, fw.cc.H, m.fluid.rho_g)
seg_fid = np.asarray(net.seg_fid); fr = net.fr; cond = ~fr.sealed[seg_fid] if ver != 'v13' else np.ones(len(seg_fid), bool)
np.savez(fn, nodes=X, si=si, sj=sj, logT=Tlog, bh=bh, cond=cond, fault=fr.is_fault[seg_fid], zone=fr.zone[seg_fid],
         wells=json.dumps({k: int(v) for k, v in net.wells.items()}), metrics=json.dumps(M, default=float), bott=json.dumps(bott),
         sim=json.dumps({f'{a}>{o}': [v[0].tolist(), v[1].tolist(), float(v[2]), v[3]] for (a, o), v in sim.items()}),
         feat=json.dumps({f'{a}>{o}': v for (a, o), v in feat.items()}, default=float), H=fw.cc.H, cal=json.dumps(fw.cal, default=str))
print(ver, sd, 'p/pc', round(M['p_pc'], 2), 'T*tun', round(M['logTstar_tun'], 2), 'd_int', {h: round(v['d_int'], 2) for h, v in M['M4'].items()}, flush=True)
