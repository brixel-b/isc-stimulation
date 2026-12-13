"""DESCRIPTIVE: fit P32_open(d) = bg + A exp(-d/beta) to the binned profile of gen_v15_inputs.json (bin-integrated model, weighted by
sampled length; bins with L < 1 m dropped). Background shared between families (joint fit) and family-specific A, beta.
Bootstrap over boreholes is not possible per bin, so 90 % intervals come from a parametric bootstrap of Poisson counts."""
import sys, json, numpy as np
from scipy.optimize import least_squares
R = json.load(open(sys.argv[1]))['alpha10']; P = R['P32_vs_dperp']; ratio = R['P21_open_section'] / R['P32_open']
e = np.array(P['S1']['edges'])
def mean_exp(A, b, lo, hi): return A * b * (np.exp(-lo / b) - np.exp(-hi / b)) / (hi - lo)
def model(p, fam):
    bg, A1, b1, A3, b3 = p; A, b = (A1, b1) if fam == 'S1' else (A3, b3); return bg + mean_exp(A, b, e[:-1], e[1:])
def fit(N):
    def r(p):
        out = []
        for f in ('S1', 'S3'):
            L = np.array(P[f]['L']); ok = L >= 1; out.append((np.sqrt(L) * (N[f] / np.maximum(L, 1e-9) - model(p, f)))[ok])
        return np.concatenate(out)
    return least_squares(r, [1, 2, 1, 2, 1], bounds=([0, 0, 0.05, 0, 0.05], [5, 20, 10, 20, 10])).x
N0 = {f: np.array(P[f]['P32']) * np.array(P[f]['L']) for f in ('S1', 'S3')}; p0 = fit(N0)
rng = np.random.default_rng(20261213); B = []
mw = 1.568 / 1.051   # mean Terzaghi weight of open picks (P32/P10): converts weighted counts to pick counts for the Poisson draw
for _ in range(500):
    B.append(fit({f: rng.poisson(np.maximum(N0[f] / mw, 0)) * mw for f in N0}))
B = np.array(B); q = np.percentile(B, [5, 95], 0)
names = ['bg_P32', 'A_S1', 'beta_S1', 'A_S3', 'beta_S3']
out = {n: dict(best=round(float(v), 3), p5=round(float(a), 3), p95=round(float(c), 3)) for n, v, a, c in zip(names, p0, q[0], q[1])}
out['P21_over_P32'] = round(ratio, 3)
out['in_section_P21'] = {k: round(out[k]['best'] * ratio, 3) for k in ('bg_P32', 'A_S1', 'A_S3')}
print(json.dumps(out, indent=1)); json.dump(out, open(sys.argv[2], 'x'), indent=1)
