"""1D correlation dimension of fracture positions along the ISC boreholes (logs: data/borehole_fractures/fracture_depths.csv,
13 boreholes, 572 fractures; ETHZ 2016 logs from B. Brixel's FracMan project folder).
C(r) = fraction of fracture pairs in the same borehole closer than r along hole; D1 = slope over 0.3-8 m.
Null: the same number of fractures placed at random (uniform) along each borehole's logged length (finite-length bias included).
3D-equivalent dimension: D1 + 2 (line-section rule for statistically isotropic sets)."""
import os, json, numpy as np, pandas as pd
H = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(H))
d = pd.read_csv(f'{ROOT}/data/borehole_fractures/fracture_depths.csv')
R = np.geomspace(0.1, 20, 30); FIT = (R >= 0.3) & (R <= 8); NNULL = 500
def pairs(z):
    z = np.sort(z); dd = np.abs(z[:, None] - z[None]); iu = np.triu_indices(len(z), 1); return dd[iu]
def C_of(dists, npairs): return np.array([(dists < r).sum() for r in R]) / npairs
def slope(c): return np.polyfit(np.log10(R[FIT]), np.log10(np.clip(c[FIT], 1e-12, None)), 1)[0]
rng = np.random.default_rng(1); out = {}; pooled_d, pooled_n, null_pool = [], 0, np.zeros((NNULL, len(R)))
for bh, g in d.groupby('borehole'):
    z = g.depth_m.values; L = g.borehole_length_m.iloc[0]; n = len(z); npairs = n * (n - 1) / 2
    dz = pairs(z); c = C_of(dz, npairs); pooled_d.append(dz); pooled_n += npairs
    lo = max(0.0, z.min() - 0.5)                                        # logged part: assume logging from near the collar
    nulls = []
    for k in range(NNULL):
        cz = C_of(pairs(rng.uniform(0, L, n)), npairs); nulls.append(slope(cz)); null_pool[k] += cz * npairs
    Dn = np.array(nulls); D1 = slope(c)
    out[bh] = dict(n=int(n), L=float(L), P10=float(n / L), D1=float(D1), null_median=float(np.median(Dn)), null_p10=float(np.percentile(Dn, 10)),
                   null_p90=float(np.percentile(Dn, 90)), p_clustered=float((Dn <= D1).mean()), C=c.tolist())
    print(f'{bh}: n {n:3d}  P10 {n / L:.2f}/m  D1 = {D1:.2f}   random {np.median(Dn):.2f} [{np.percentile(Dn, 10):.2f}, {np.percentile(Dn, 90):.2f}]  p = {(Dn <= D1).mean():.3f}')
cp = C_of(np.concatenate(pooled_d), pooled_n); Dp = slope(cp); Dnull = np.array([slope(x / pooled_n) for x in null_pool])
out['pooled'] = dict(n=int(len(d)), D1=float(Dp), null_median=float(np.median(Dnull)), null_p10=float(np.percentile(Dnull, 10)), null_p90=float(np.percentile(Dnull, 90)),
                     p_clustered=float((Dnull <= Dp).mean()), C=cp.tolist(), C_null=(null_pool.mean(0) / pooled_n).tolist())
print(f'pooled: D1 = {Dp:.2f} (3D-equivalent {Dp + 2:.2f}); random {np.median(Dnull):.2f} [{np.percentile(Dnull, 10):.2f}, {np.percentile(Dnull, 90):.2f}]; p = {(Dnull <= Dp).mean():.3f}')
json.dump(dict(r=R.tolist(), fit=[0.3, 8], boreholes=out), open(f'{H}/out/concept_campaign/corr_dim/boreholes.json', 'w'))
