"""Predictors P1-P6 for the random patches (pre-registered log rev 283). Output out/concept_campaign/v9_random_patch_pred.csv"""
import os, sys, numpy as np, pandas as pd, warnings; warnings.filterwarnings("ignore")
os.environ.update(dict(SITE_L='80', SITE_DX='0.5', SUB='1', R_INT='0.5', SS_M='1e-7', FIT_WINDOWS='1', TAPER_R='0', SEG_RULES='1', BC='edge', MATCH_SRC_DP='0',
                       FIT_PROTO='v13', TSTRUCT='m14', DSCALE='1', HS1Z='', M14_SHIFT='4.0', RATE_FAC='4.0', LINE='1', LAM='5', OPEN_MODE='patch', TAG='_rpp', OMP_NUM_THREADS='1'))
sys.argv = ['rp_predictors_v9.py']
import pickle, glob, re
OUT = 'out/concept_campaign'; RN, THR = 1.5, 0.01
def flows(S):
    from dfnhm.model import LinearTransient, decade_grid
    import sitesec as SS
    m = S['model']; net = m.net; b, st = SS.insitu(S, S['bz']); T = b ** 3 / (12 * m.fluid.mu); C = T / np.maximum(net.seg_len, 1e-6)
    sol = LinearTransient(m, b=b, s=st); F = {}
    for src, (nm, q0, q1, dur) in SS.SRC.items():
        Q = q0 * SS.PD.MLMIN / SS.cc.H; t = decade_grid(1.0, dur, 12); x = np.zeros(len(sol.free)); qv = np.zeros(len(sol.free)); qv[sol.pos[net.wells[src]]] = Q; vol = np.zeros(len(T))
        for k in range(1, len(t)):
            dt = t[k] - t[k - 1]; x = sol.solve(dt, sol.Cf / dt * x + qv); p = np.zeros(len(net.nodes)); p[sol.free] = x
            vol += dt * np.abs(C * (p[net.seg_i] - p[net.seg_j]))
        F[src] = vol / (Q * t[-1])
    return F
def run(sd):
    import sitesec as SS
    from dfnhm.mechanics import barton_bandis
    RP = pd.read_csv(f'{OUT}/v9_random_patch.csv'); RP = RP[RP.seed == sd]
    L0 = pickle.load(open(f'{OUT}/site_v9_test_parts/patch_{sd}.pkl', 'rb'))['links0']
    S = SS.setup(sd); G = S['sub']; m = S['model']; net = m.net; F = flows(S)
    bhs = np.asarray(S['bh'], bool); qmax = np.max(np.vstack(list(F.values())), 0); bb = (qmax >= THR) & ~bhs
    smid = 0.5 * (net.nodes[net.seg_i] + net.nodes[net.seg_j])
    bsub, _ = barton_bandis(S['bz'], G['sn'], m.mech); Tsub = bsub ** 3 / (12 * m.fluid.mu); nb = ~np.asarray(G['bh'], bool)
    rows = []
    for _, r in RP.iterrows():
        a = np.array([r.ax, r.ay]); zn = G['zone'][int(r.a_idx)]; d = np.hypot(*(G['mid'] - a).T)
        pc = (G['zone'] == zn) & nb & (d <= RN)
        near = [k for k in SS.XY if np.hypot(*(np.asarray(SS.XY[k]) - a)) <= 10.0]
        dd = [np.log10(L0[k][1]) for k in L0 if k[0] in near and k[1] in near and L0[k][0] and L0[k][1] > 0]
        ds = np.hypot(*(smid - a).T); seg_near = (ds <= RN) & ~bhs
        rows.append(dict(seed=sd, i=int(r.i), step_D=r.step_D, step_S=r.step_S, n_pairs=r.n_pairs, zone=r.zone,
                         P1=float(np.log10(np.median(Tsub[pc]))) if pc.any() else np.nan, P2=np.mean(dd) if dd else np.nan, n_P2=len(dd),
                         P4=float(ds[bb].min()) if bb.any() else np.nan, P5=float(qmax[seg_near].max()) if seg_near.any() else np.nan,
                         P6=float(min(np.hypot(*(np.asarray(v) - a)) for v in SS.XY.values()))))
    return rows
if __name__ == '__main__':
    from multiprocessing import Pool
    seeds = [int(s) for s in sys.argv[1:]] if len(sys.argv) > 1 else list(range(27, 51))
    CSV = f'{OUT}/v9_random_patch_pred.csv'; done = set(pd.read_csv(CSV).seed) if os.path.exists(CSV) else set()
    with Pool(2) as pool:
        for rows in pool.imap_unordered(run, [s for s in seeds if s not in done]):
            pd.DataFrame(rows).to_csv(CSV, mode='a', header=not os.path.exists(CSV), index=False); print(rows[0]['seed'], flush=True)
