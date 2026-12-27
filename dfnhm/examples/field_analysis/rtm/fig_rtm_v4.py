"""fig_rtm_v4 (28 Dec 2026; v3 with the panel-b floor note moved up, clear of the rising line): re-plot of fig_rtm_v1 from out/rtm_v1.json (no new analysis). Fixes: legend crossed the f = 0
histogram (shorter legend, p values in panel b only); p = 0 points shown as open markers at the 1e-5 floor
(0 of 100 000 replicates); less empty space. Histograms regenerated with the identical null (same seed), checked against the JSON.
usage (from the repository root): python3 dfnhm/examples/field_analysis/rtm/fig_rtm_v4.py"""
import sys, json
from pathlib import Path
ROOT = Path(__file__).resolve().parents[4]; sys.path[:0] = [str(ROOT), str(ROOT / "dfnhm" / "examples" / "field_analysis")]
from paths import OUT, FIG, FIELD_DATA
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import isc_style as ST
STEM = FIG / "fig_rtm_v4"; assert not STEM.with_suffix(".png").exists()
R = json.loads((OUT / "rtm_v1.json").read_text(encoding="utf-8"))
IV = ["inj1p1", "inj1p2", "inj1p3", "inj1p4", "inj1p5", "inj2p1"]
M = json.loads((OUT / "additive_model_v1.json").read_text(encoding="utf-8"))["grimsel"]
x = np.array(M["logT0"]); G = np.array(M["G_original"])
K = pd.read_csv(FIELD_DATA / "pre_post_interval_k.csv", index_col=0, encoding="utf-8").loc[IV]; se0, se1 = K.se0.values, K.se1.values
def slope(xx, yy):
    xm = xx - xx.mean(-1, keepdims=True); return (xm * (yy - yy.mean(-1, keepdims=True))).sum(-1) / (xm ** 2).sum(-1)
b_obs = R["b_obs"]; sx2 = R["sx2"]
def null(f):
    s0 = np.sqrt(se0 ** 2 + f ** 2); s1 = np.sqrt(se1 ** 2 + f ** 2); v0 = float(np.mean(s0 ** 2))
    xt = x.mean() + (x - x.mean()) * np.sqrt(max(0.0, 1 - v0 / sx2))
    rng = np.random.default_rng(R["seed"]); e0 = rng.normal(0, 1, (R["N"], 6)) * s0; e1 = rng.normal(0, 1, (R["N"], 6)) * s1
    b = slope(xt + e0, G.mean() + e1 - e0); return b, float(np.mean(b <= b_obs))
fstar = R["f_star"]
ST.apply(); INK, GREY = "#222222", "#a8a8a8"; C3 = ["#9ecae1", "#4292c6", "#08306b"]
fig = ST.figure(160, 60); axa, axb = ST.axes(fig, 15, 13, 60, 40), ST.axes(fig, 96, 13, 58, 40)
bins = np.linspace(-1.2, 0.6, 121)
for (lab, f, ref), c in zip((("$f$ = 0", 0.0, R["f_grid"]["0"]["p"]), ("$f$ = 0.3", 0.3, R["f_grid"]["0.3"]["p"]),
                             (f"$f^*$ = {fstar:.2f}", fstar, R["p_at_f_star"])), C3):
    b, p = null(f); assert abs(p - ref) < 1e-12
    h, e = np.histogram(b, bins=bins, density=True); axa.step(e[:-1], h, where="post", c=c, lw=1.1, label=lab)
axa.axvline(b_obs, c="#e66101", lw=1.2)
axa.text(b_obs - 0.03, 5.6, f"observed\n{b_obs:.2f}", color=INK, fontsize=5.9, ha="right", va="top")
axa.set(xlim=(-1.2, 0.6), ylim=(0, 6.3), xlabel="slope of gain on log $T_0$", ylabel="density (null)")
axa.legend(loc="upper right", fontsize=5.8, handlelength=1.6, borderaxespad=0.3)
fg = np.array([float(f) for f in R["f_grid"]]); pg = np.array([R["f_grid"][s]["p"] for s in R["f_grid"]]); z = pg == 0
FL = 1e-5
axb.plot(fg, np.where(z, FL, pg), c=INK, lw=1.0, zorder=2)
axb.plot(fg[~z], pg[~z], "o", c=INK, ms=3.6, zorder=3)
axb.plot(fg[z], np.full(z.sum(), FL), "v", ms=4.0, mfc="white", mec=INK, mew=0.8, zorder=3)
axb.axhline(0.05, c=GREY, lw=0.7, ls="--"); axb.axvline(0.3, c=GREY, lw=0.7, ls=":"); axb.axvline(fstar, c="#08306b", lw=0.9)
axb.set_yscale("log"); axb.set(xlim=(-0.03, 1.03), ylim=(4e-6, 2), xlabel="method-error floor $f$ (log units)", ylabel="p (null slope ≤ observed)")
axb.text(0.0, 1.1e-4, "open: 0 of 10$^5$", color=INK, fontsize=5.6, ha="left", va="bottom")
axb.text(fstar + 0.02, 1.0e-3, f"$f^*$ = {fstar:.2f}", color="#08306b", fontsize=5.9, ha="left", va="center")
axb.text(0.98, 0.075, "p = 0.05", color=INK, fontsize=5.6, ha="right", va="bottom")
axb.text(0.29, 0.25, "plausible\nfloor 0.3", color=INK, fontsize=5.6, ha="right", va="center")
ST.letter(axa, "a"); ST.letter(axb, "b"); ST.save(fig, str(STEM))
