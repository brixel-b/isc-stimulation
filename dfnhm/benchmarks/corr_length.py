"""Correlation length below threshold (power-law network, a=2.3, 1-40 m, L=80):
xi^2 = sum_s s^2 Rg_s^2 / sum_s s^2 over finite clusters (s = cluster trace length), standard percolation definition."""
import sys, os, json, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from multiprocessing import Pool
from dfnhm.geometry import DFNSpec, generate, build_network
from dfnhm.flow import components
PC = 6.78; RATIOS = [0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95]; NREAL = 60
def one(a):
    r, sd = a; fr = generate(DFNSpec(L=80.0, lmin=1, lmax=40, alpha=2.3, p_target=r * PC, aperture_mode='constant', seed=sd))
    net = build_network(fr); lab = components(net)
    mid = 0.5 * (net.nodes[net.seg_i] + net.nodes[net.seg_j]); cl = lab[net.seg_i]; w = net.seg_len
    s = np.bincount(cl, w); keep = s > 0
    cx = np.bincount(cl, w * mid[:, 0]) / np.maximum(s, 1e-12); cy = np.bincount(cl, w * mid[:, 1]) / np.maximum(s, 1e-12)
    rg2 = np.bincount(cl, w * ((mid[:, 0] - cx[cl]) ** 2 + (mid[:, 1] - cy[cl]) ** 2)) / np.maximum(s, 1e-12)
    s, rg2 = s[keep], rg2[keep]
    return r, float(np.sqrt(np.sum(s ** 2 * rg2) / np.sum(s ** 2))), float(2 * np.sqrt(rg2[np.argmax(s)]))
if __name__ == '__main__':
    with Pool(2) as pool: out = pool.map(one, [(r, 900000 + 100 * i + k) for i, r in enumerate(RATIOS) for k in range(NREAL)])
    res = {}
    for r in RATIOS:
        xi = [o[1] for o in out if o[0] == r]; big = [o[2] for o in out if o[0] == r]
        res[r] = dict(xi=float(np.median(xi)), xi10=float(np.percentile(xi, 10)), xi90=float(np.percentile(xi, 90)), largest_extent=float(np.median(big)))
        print(f"p/p_c {r:.2f}: xi = {res[r]['xi']:5.1f} m [{res[r]['xi10']:.1f}, {res[r]['xi90']:.1f}]   largest cluster ~{res[r]['largest_extent']:.0f} m across")
    x = np.log(1 - np.array(RATIOS[2:])); y = np.log([res[r]['xi'] for r in RATIOS[2:]])
    nu = -np.polyfit(x, y, 1)[0]; print(f'apparent nu = {nu:.2f} (2D theory 1.33)')
    res['nu'] = float(nu); json.dump(res, open(os.path.join(os.path.dirname(__file__), 'corr_length.json'), 'w'), indent=1)
