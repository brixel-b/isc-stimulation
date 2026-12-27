"""rtm_v1 (28 Dec 2026): pre-registered test (rtm_prereg.md, tag rtm-prereg-20261228) of whether random error in log T0
(regression to the mean) can explain the Grimsel gain-vs-T0 slope. Implements the pre-registration exactly.
usage (from the repository root): python3 dfnhm/examples/field_analysis/rtm/rtm_v1.py"""
import sys, json
from pathlib import Path
ROOT = Path(__file__).resolve().parents[4]; sys.path[:0] = [str(ROOT), str(ROOT / "dfnhm" / "examples" / "field_analysis")]
from paths import OUT, FIG, FIELD_DATA
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import isc_style as ST

JOUT = OUT / "rtm_v1.json"; STEM = FIG / "fig_rtm_v1"
assert not JOUT.exists() and not STEM.with_suffix(".png").exists()
IV = ["inj1p1", "inj1p2", "inj1p3", "inj1p4", "inj1p5", "inj2p1"]
M = json.loads((OUT / "additive_model_v1.json").read_text(encoding="utf-8"))["grimsel"]
assert M["intervals"] == IV
x = np.array(M["logT0"]); G = np.array(M["G_original"])
K = pd.read_csv(FIELD_DATA / "pre_post_interval_k.csv", index_col=0, encoding="utf-8").loc[IV]
se0, se1 = K.se0.values, K.se1.values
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

R = {"b_obs": b_obs, "b_obs_json": M["original"]["slope_G_vs_logT0"], "N": N, "seed": SEED, "sx2": sx2,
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

ST.apply(); INK, GREY = "#222222", "#a8a8a8"; C3 = ["#9ecae1", "#4292c6", "#08306b"]
fig = ST.figure(160, 70); axa, axb = ST.axes(fig, 15, 26, 60, 38), ST.axes(fig, 96, 26, 58, 38)
bins = np.linspace(-1.2, 0.6, 121)
for (lab, f), c in zip(((f"$f$ = 0", 0.0), (f"$f$ = 0.3", 0.3), (f"$f^*$ = {fstar:.2f}", fstar)), C3):
    b, p, _ = null(1, f); h, e = np.histogram(b, bins=bins, density=True)
    axa.step(e[:-1], h, where="post", c=c, lw=1.1, label=f"{lab} (p = {ST.fmt_p(p) if p >= 0.001 else '<0.001'})")
axa.axvline(b_obs, c="#e66101", lw=1.2); axa.text(b_obs - 0.03, axa.get_ylim()[1] * 0.93, f"observed\n{b_obs:.2f}", color=INK, fontsize=5.9, ha="right", va="top")
axa.set(xlim=(-1.2, 0.6), xlabel="slope of gain on log $T_0$", ylabel="density (null)")
axa.legend(loc="upper right", fontsize=5.6, handlelength=1.6)
fg = np.array([float(f) for f in R["f_grid"]]); pg = np.array([R["f_grid"][s]["p"] for s in R["f_grid"]])
axb.plot(fg, np.maximum(pg, 1e-5), "o-", c=INK, ms=3.6, lw=1.0, mfc=INK)
axb.axhline(0.05, c=GREY, lw=0.7, ls="--"); axb.axvline(0.3, c=GREY, lw=0.7, ls=":"); axb.axvline(fstar, c="#08306b", lw=0.9)
axb.set_yscale("log"); axb.set(xlim=(-0.03, 1.03), ylim=(1e-5, 1.5), xlabel="method-error floor $f$ (log units)", ylabel="p (null slope ≤ observed)")
axb.text(fstar + 0.02, 2e-5, f"$f^*$ = {fstar:.2f}", color="#08306b", fontsize=5.9, ha="left", va="bottom")
axb.text(0.31, 0.075, "p = 0.05", color=INK, fontsize=5.6, ha="left", va="bottom")
ST.letter(axa, "a"); ST.letter(axb, "b")
ST.save(fig, str(STEM))
