"""rtm_v2 (28 Dec 2026): pre-registered test (rtm_prereg.md, tag rtm-prereg-20261228) as amended by rtm_amend1.md (tag
rtm-amend1-20261228): inputs = same-method pulse-test refits (out/gains_prepost_v1.csv, selection "all"); everything else as rtm_v1.
usage (from the repository root): python3 dfnhm/examples/field_analysis/rtm/rtm_v2.py"""
import sys, json
from pathlib import Path
ROOT = Path(__file__).resolve().parents[4]; sys.path[:0] = [str(ROOT), str(ROOT / "dfnhm" / "examples" / "field_analysis")]
from paths import OUT, FIG, FIELD_DATA
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import isc_style as ST

JOUT = OUT / "rtm_v2.json"
assert not JOUT.exists()
IV = ["inj1p1", "inj1p2", "inj1p3", "inj1p4", "inj1p5", "inj2p1"]
GP = pd.read_csv(OUT / "gains_prepost_v1.csv"); GP = GP[GP.selection == "all"].set_index("interval").loc[IV]
x = GP.logT0.values; G = GP.G.values; se0, se1 = GP.se0.values, GP.se1.values
N, SEED = 100_000, 20261227

def slope(xx, yy):  # OLS slope along last axis
    xm = xx - xx.mean(-1, keepdims=True); return (xm * (yy - yy.mean(-1, keepdims=True))).sum(-1) / (xm ** 2).sum(-1)
b_obs = float(slope(x, G)); sx2 = float(np.var(x, ddof=1))

def null(k, f):
    s0 = np.sqrt((k * se0) ** 2 + f ** 2); s1 = np.sqrt((k * se1) ** 2 + f ** 2); v0 = float(np.mean(s0 ** 2))
    xt = x.mean() + (x - x.mean()) * np.sqrt(max(0.0, 1 - v0 / sx2))
    rng = np.random.default_rng(SEED); e0 = rng.normal(0, 1, (N, 6)) * s0; e1 = rng.normal(0, 1, (N, 6)) * s1
    b = slope(xt + e0, G.mean() + e1 - e0)
    return b, float(np.mean(b <= b_obs)), v0

def beta_c(v0):
    c = float(np.cov(x, G, ddof=1)[0, 1]); d = sx2 - v0
    return (c + v0) / d if d > 0 else float("nan")

R = {"b_obs": b_obs, "inputs": "out/gains_prepost_v1.csv (all)", "amendment": "rtm_amend1.md, tag rtm-amend1-20261228", "N": N, "seed": SEED, "sx2": sx2,
     "k_grid": {}, "f_grid": {}}
for k in (1, 2, 3, 5):
    b, p, v0 = null(k, 0.0); R["k_grid"][str(k)] = dict(p=p, median_null_slope=float(np.median(b)), mean_err_var=v0)
for f in (0, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0):
    b, p, v0 = null(1, f); R["f_grid"][str(f)] = dict(p=p, median_null_slope=float(np.median(b)), mean_err_var=v0)
lo, hi = 0.0, 2.0
assert null(1, lo)[1] < 0.05 and null(1, hi)[1] >= 0.05
while hi - lo > 0.01:
    mid = 0.5 * (lo + hi); (lo, hi) = (lo, mid) if null(1, mid)[1] >= 0.05 else (mid, hi)
fstar = hi; R["f_star"] = fstar; R["p_at_f_star"] = null(1, fstar)[1]
R["beta_c"] = {"k1_f0": beta_c(null(1, 0)[2]), "k1_f0.3": beta_c(null(1, 0.3)[2])}
p10 = R["k_grid"]["1"]["p"]
R["category"] = ("artefact excluded (strong)" if p10 < 0.01 and fstar > 0.5 else
                 "artefact unlikely (moderate)" if p10 < 0.01 and fstar > 0.3 else "artefact cannot be excluded")
JOUT.write_text(json.dumps(R, indent=1), encoding="utf-8"); print(json.dumps(R, indent=1))

# figure: fig_rtm_amend1_v1.py (from fig_rtm_v4 layout)
