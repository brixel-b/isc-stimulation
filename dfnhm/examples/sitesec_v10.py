"""Scenario v10 (pre-registered 6 Dec 2026, log rev 311): v9 + signed aperture changes at the 10 non-stimulated intervals, fitted jointly
with the six stimulations to all 16 pulse-test gains. Wraps sitesec without changing it.
Usage: CTRL=0 TAG=_v10 NP=2 python3 sitesec_v10.py SEED0 NSEEDS"""
import os, sys, pickle, time, numpy as np
os.environ.update(dict(SITE_L='80', SITE_DX='0.5', SUB='1', R_INT='0.5', SS_M='1e-7', FIT_WINDOWS='1', TAPER_R='0', SEG_RULES='1', BC='edge', MATCH_SRC_DP='0',
                       FIT_PROTO='v13', TSTRUCT='m14', DSCALE='1', HS1Z='', M14_SHIFT='4.0', RATE_FAC='4.0', LINE='1', LAM='5', OPEN_MODE='patch', OMP_NUM_THREADS='1'))
ARGS = sys.argv[1:]; sys.argv = ['sitesec_v10.py']
import sitesec as SS
CTRL = os.environ.get('CTRL', '0') == '1'; BMIN = 1e-6
MON = ['inj2p2', 'inj2p3', 'inj2p5', 'prp1p1', 'prp1p2', 'prp1p3', 'prp2p1', 'prp2p2', 'prp3p1', 'prp3p2']
WHEN = dict(prp1p1='HS2', prp1p2='HS5', prp2p2='HS5', prp1p3='HS8', prp3p2='HS8', prp2p1='HS1', prp3p1='HS1', inj2p2='HS8', inj2p3='HS8', inj2p5='HS8')
_orig_apply = SS.v8_apply
def mon_mask(S, k):
    key = ('monmask', k)
    if key not in S:
        G = S['sub']; DK = 'dseg' if (SS.SEG_RULES and 'dseg' in G) else 'dist'; fids = list(S['ivcell'].get(k, {}).keys())
        S[key] = np.isin(G['fid'], fids) & ~np.asarray(G['bh'], bool) & (G[DK][k] <= SS.R_NEAR) if fids else np.zeros(len(S['bz']), bool)
    return S[key]
def v10_apply(S, deltas, placement, upto=None):
    bz = _orig_apply(S, {h: deltas[h] for h in SS.ORDER}, placement, upto=upto)
    done = SS.ORDER[:SS.ORDER.index(upto) + 1] if upto else SS.ORDER
    for k in MON:
        if k in deltas and WHEN[k] in done: bz = bz + np.where(mon_mask(S, k), deltas[k], 0.0)
    return np.maximum(bz, BMIN)
def v10_solve(S):
    fl = S['model'].fluid; it0 = SS.interval_T(S, S['bz']); A = SS.A
    gain = {k: (A.loc[k, 'b1_um'] - A.loc[k, 'b0_um']) * 1e-6 for k in MON}
    if CTRL:
        p = np.random.default_rng([S['sd'], 10]).permutation(len(MON)); gain = {k: gain[MON[p[i]]] for i, k in enumerate(MON)}
    units = {h: SS.INJ[h] for h in SS.ORDER}; units.update({k: k for k in MON if mon_mask(S, k).any() and k in it0})
    tgt = {u: SS.K.T_to_b(it0[iv], fl) + ((A.loc[iv, 'b1_um'] - A.loc[iv, 'b0_um']) * 1e-6 if u in SS.ORDER else gain[u]) for u, iv in units.items() if iv in it0}
    dl = {u: (50e-6 if u in SS.ORDER else 0.0) for u in units}
    bmod = lambda u, D: SS.K.T_to_b(SS.interval_T(S, v10_apply(S, D, 'real')).get(units[u], np.nan), fl)
    for sweep in range(8):
        for u in tgt:
            lo, hi = (0.0, 3e-3) if u in SS.ORDER else (-3e-3, 3e-3); D = dict(dl)
            D[u] = hi
            if bmod(u, D) < tgt[u]: dl[u] = hi; continue
            D[u] = lo
            if bmod(u, D) > tgt[u]: dl[u] = lo; continue
            for _ in range(32):
                D[u] = 0.5 * (lo + hi)
                if bmod(u, D) < tgt[u]: lo = D[u]
                else: hi = D[u]
                if hi - lo < 1e-7: break
            dl[u] = 0.5 * (lo + hi)
        res = {u: bmod(u, dl) - tgt[u] for u in tgt}
        if all(abs(v) <= SS.V8_TOL for v in res.values() if np.isfinite(v)): break
    return dl, dict(delta_um={u: round(v * 1e6, 2) for u, v in dl.items()}, resid_um={u: round(float(v) * 1e6, 2) for u, v in res.items()},
                    sweeps=sweep + 1, target_um={u: round(float(v) * 1e6, 2) for u, v in tgt.items()}, ctrl=CTRL, gain_um={k: round(v * 1e6, 2) for k, v in gain.items()})
SS.v8_apply = v10_apply; SS.v8_solve = v10_solve
if __name__ == '__main__':
    from multiprocessing import Pool
    if os.environ.get('TEST'):
        sd, out, dt = SS.job(int(os.environ['TEST'])); print('s', round(dt)); print(out['qc']['v8']); import pickle as pk; pk.dump(out, open(f'/tmp/v10_test_{sd}.pkl', 'wb')); sys.exit()
    s0, ns = int(ARGS[0]), int(ARGS[1]); T0 = time.time()
    part = os.path.join(SS.cc.OUT, f"site{os.environ.get('TAG', '_v10')}_parts"); assert 'v10' in part; os.makedirs(part, exist_ok=True)
    todo = [sd for sd in range(s0, s0 + ns) if not os.path.exists(os.path.join(part, f'patch_{sd}.pkl'))]
    with Pool(int(os.environ.get('NP', 2))) as pool:
        for sd, out, dt in pool.imap_unordered(SS.job, todo):
            out['params'].update(V10=True, CTRL=CTRL, WHEN=WHEN, BMIN=BMIN); pickle.dump(out, open(os.path.join(part, f'patch_{sd}.pkl'), 'wb')); print(f'seed {sd} ({dt:.0f} s, total {(time.time()-T0)/60:.1f} min)', flush=True)
