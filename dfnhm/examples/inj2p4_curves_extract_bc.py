"""DESCRIPTIVE (15 Dec 2026): simulated INJ2-4 cross-hole responses at the Phase 2b best fit of every admissible network,
for both conceptual models (M-B, v15). Same forward model and settings as the Phase 2b runs (environment set by importing p2_mb / p2_v15,
model-error floor irrelevant here). Pressures converted to field-equivalent kPa with the same normalisation as the logdp feature
(dp * Q_field[ml/min] * MLMIN / (Q_model * H)). Usage: python3 inj2p4_curves_extract.py mb|v15  -> out/inj2p4_curves/<model>.npz
BC variant (15 Dec, descriptive sensitivity, parameters NOT refitted): python3 inj2p4_curves_extract_bc.py mb|v15 edge|noflow
  edge = no tunnel, constant pressure on the 80 m domain edge; noflow = no tunnel, closed domain edge. Applied through ENV_OVERRIDE,
  which run_inv1_field applies after its own BC=tunnel setting."""
import os, sys, json, glob, importlib, numpy as np
H0 = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H0)
M, BCV = sys.argv[1], sys.argv[2]; assert BCV in ('edge', 'noflow')
P = importlib.import_module({'mb': 'p2_mb', 'v15': 'p2_v15'}[M]); R, I = P.R, P.I
os.environ['ENV_OVERRIDE'] = json.dumps({**json.loads(os.environ['ENV_OVERRIDE']), 'BC': BCV})
OUT = os.path.join(H0, 'out', 'inj2p4_curves'); os.makedirs(OUT, exist_ok=True); FN = os.path.join(OUT, f'{M}_{BCV}.npz'); assert not os.path.exists(FN)
def one(sd):
    b = min([json.load(open(f)) for f in glob.glob(os.path.join(P.OUT, f'fit_r{sd}_*.json'))], key=lambda r: r['cost'])
    fw = R.fwd(sd); x = np.asarray(b['x'], float); ne = I.NE
    Sm = sys.modules[os.environ['SITESEC']]; assert Sm.BC == BCV and os.environ['BC'] == BCV, (Sm.BC, os.environ['BC'])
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
        print(M, BCV, sd, st, 'pairs', len(res), 'tmax h', round(max(v[0].max() for v in res.values()) / 3600, 1), flush=True)
    np.savez(FN, **d); print('saved', FN)
