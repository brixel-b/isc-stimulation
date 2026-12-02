"""How many networks are enough? Subsample the main v6 ensemble (48 networks, real and rotated clouds) without replacement
and track the mean change in link diffusivity, the real - rotated contrast, and the per-network correlation with the field,
as a function of N (2000 draws per N)."""
import json, numpy as np, analyse_v4 as AN
from scipy.stats import spearmanr
row, A = AN.analyse('_v6', nboot=10)
x, y = np.nanmean(A['real'], 1), np.nanmean(A['rot'], 1); fD = AN.field_change('D') if hasattr(AN, 'field_change') else None
rng = np.random.default_rng(0); NS = [4, 8, 12, 16, 24, 32, 40, 48]; out = {}
for N in NS:
    m, mr, dlt, frac = [], [], [], []
    for _ in range(2000):
        i = rng.choice(len(x), N, replace=False); m.append(x[i].mean()); mr.append(y[i].mean()); dlt.append((x[i] - y[i]).mean()); frac.append((x[i] > y[i]).mean())
    q = lambda v: [float(np.percentile(v, 10)), float(np.median(v)), float(np.percentile(v, 90))]
    out[N] = dict(real=q(m), rot=q(mr), diff=q(dlt), frac_real_larger=q(frac), p_diff_le0=float(np.mean(np.array(dlt) <= 0)))
    print(f"N {N:2d}: real {q(m)[1]:.3f} [{q(m)[0]:.3f}, {q(m)[2]:.3f}]  rotated {q(mr)[1]:.3f} [{q(mr)[0]:.3f}, {q(mr)[2]:.3f}]  "
          f"difference {q(dlt)[1]:.3f} [{q(dlt)[0]:.3f}, {q(dlt)[2]:.3f}]  P(diff <= 0) {np.mean(np.array(dlt) <= 0):.4f}", flush=True)
json.dump(dict(N=NS, res=out, per_network_real=x.tolist(), per_network_rot=y.tolist()), open('out/concept_campaign/realisations_check.json', 'w'))
