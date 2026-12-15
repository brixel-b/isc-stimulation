"""DESCRIPTIVE (15 Dec 2026): segment geometry and best-fit transmissivity of the 3 admissible Phase 2b networks with the lowest
held-out RMS, per model. Same forward model and settings as Phase 2b (environment from p2_mb / p2_v15).
Usage: python3 best_dfn_extract.py mb|v15  -> out/best_dfn/<model>.npz"""
import os, sys, json, glob, importlib, numpy as np
H0 = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H0)
M = sys.argv[1]; P = importlib.import_module({'mb': 'p2_mb', 'v15': 'p2_v15'}[M]); R, I = P.R, P.I
OUT = os.path.join(H0, 'out', 'best_dfn'); os.makedirs(OUT, exist_ok=True); FN = os.path.join(OUT, f'{M}.npz'); assert not os.path.exists(FN)
S = json.load(open(os.path.join(H0, 'figures_out', f'p2_{M}_summary.json')))['fits']
best = sorted(S, key=lambda k: S[k]['heldout_rms'])[:3]; d = {}
for sd in best:
    fw = R.fwd(int(sd)); x = np.asarray(S[sd]['x'], float); ne = I.NE
    b, _ = fw.properties(x[:ne], x[ne:2 * ne], x[2 * ne]); m = fw.m; net = m.net
    lt = np.log10(m.fluid.rho_g * np.asarray(b) ** 3 / (12 * m.fluid.mu))
    nodes = np.asarray(net.nodes); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j); fid = np.asarray(net.seg_fid)
    assert len(lt) == len(si), (len(lt), len(si))
    d[f'r{sd}|seg'] = np.stack([nodes[si], nodes[sj]], 1); d[f'r{sd}|logT'] = lt
    d[f'r{sd}|fault'] = np.asarray(net.fr.is_fault)[fid]; d[f'r{sd}|sealed'] = np.asarray(net.fr.sealed)[fid]; d[f'r{sd}|bh'] = np.asarray(fw.S['bh'], bool)
    d[f'r{sd}|rms'] = np.array([S[sd]['fitted_rms'], S[sd]['heldout_rms']])
    print(M, sd, 'segments', len(si), 'held-out', round(S[sd]['heldout_rms'], 2), flush=True)
Sm = sys.modules[os.environ['SITESEC']]; G = Sm.G
d['iv_names'] = np.array(Sm.IVS); d['iv_xy'] = np.array([G['intervals'][k] for k in Sm.IVS]) + Sm.SHIFT
d['tunnel'] = np.array([np.r_[t + Sm.SHIFT] for t in Sm.TUN], dtype=object); d['best'] = np.array(best)
np.savez(FN, **d); print('saved', FN)
