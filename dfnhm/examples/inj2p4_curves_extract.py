"""DESCRIPTIVE (15 Dec 2026): simulated INJ2-4 cross-hole responses at the Phase 2b best fit of every admissible network,
for both conceptual models (M-B, v15). Same forward model and settings as the Phase 2b runs (environment set by importing p2_mb / p2_v15,
model-error floor irrelevant here). Pressures converted to field-equivalent kPa with the same normalisation as the logdp feature
(dp * Q_field[ml/min] * MLMIN / (Q_model * H)). Usage: python3 inj2p4_curves_extract.py mb|v15  -> out/inj2p4_curves/<model>.npz"""
import os, sys, json, glob, importlib, numpy as np
H0 = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H0)
M = sys.argv[1]; P = importlib.import_module({'mb': 'p2_mb', 'v15': 'p2_v15'}[M]); R, I = P.R, P.I
OUT = os.path.join(H0, 'out', 'inj2p4_curves'); os.makedirs(OUT, exist_ok=True); FN = os.path.join(OUT, f'{M}.npz'); assert not os.path.exists(FN)
def one(sd):
    b = min([json.load(open(f)) for f in glob.glob(os.path.join(P.OUT, f'fit_r{sd}_*.json'))], key=lambda r: r['cost'])
    fw = R.fwd(sd); x = np.asarray(b['x'], float); ne = I.NE
    sim = fw.simulate(x[:ne], x[ne:2 * ne], x[2 * ne], False); res = {}
    for r in fw.F.itertuples():
        p = (r.source, r.obs)
        if r.source != 'inj2p4' or p not in sim: continue
        t, dp, Q, rr = sim[p]; scale = float(r.Qpre) * R.MLMIN / (Q * fw.H)
        res[r.obs] = (np.asarray(t, float), np.asarray(dp, float) * scale)
    return sd, b['start'], res
if __name__ == '__main__':
    from multiprocessing import Pool
    adm = json.load(open(os.path.join(P.OUT, 'select.json')))['admissible']
    with Pool(2) as pool: R_ = pool.map(one, adm)
    d = {}
    for sd, st, res in R_:
        for o, (t, dp) in res.items(): d[f'r{sd}|{o}|t'] = t; d[f'r{sd}|{o}|dp'] = dp
        print(M, sd, st, 'pairs', len(res), 'tmax h', round(max(v[0].max() for v in res.values()) / 3600, 1), flush=True)
    np.savez(FN, **d); print('saved', FN)
