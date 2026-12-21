"""Model-free response time t50 (XS) vs Theis characteristic time t_c (XR main and v12), descriptive (v1, 21 Dec 2026; isc_style).
For a Theis response dp(t) = C E1(t_c/t) evaluated on [0, t*], t50 solves E1(t_c/t50) = 0.5 E1(t_c/t*); for t* >> t_c this gives
log t50 ~ 0.5 log t_c + 0.5 log t* + const, so a change in t_c moves t50 by about half as much (same t* before and after).
a: measured t50 vs the t50 predicted from the fitted t_c and the pair's t* (= shorter record of the two campaigns, as XS).
b: change in log t50 vs change in log t_c; lines 1:1 and the Theis prediction (computed per pair, shown as slope 0.5 guide).
usage (repository root): python3 dfnhm/examples/field_analysis/xhole_refit/fig_t50_vs_tc_v1.py <out stem>"""
import os, sys, json, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, "..")); import xr, isc_style as S
import matplotlib.pyplot as plt
from scipy.special import exp1
from scipy.optimize import brentq
from scipy import stats
OUT = sys.argv[1]; S.apply(); R = xr.ROOT
X = pd.read_csv(f"{R}/dfnhm/examples/out/xs/pairs_xs.csv"); X = X[X.class_3 == "both"]
XM = pd.read_csv(f"{R}/out/xr/pairs_main.csv"); XM = XM[XM.usable][["source", "obs", "tc_pre", "tc_post"]]
V = pd.read_csv(f"{R}/data/cri_paired_D.csv")[["source", "obs", "tc_pre", "tc_post"]].merge(pd.read_csv(f"{R}/data/cri_paired_D_v12.csv")[["source", "obs", "usable"]], on=["source", "obs"])
V = V[V.usable][["source", "obs", "tc_pre", "tc_post"]]
def tstar(src, obs):
    row = xr.V[(xr.V.source == src) & (xr.V.obs == obs)].iloc[0]
    return min(xr.load("pre", src, row.pre_test, obs)[0].max(), xr.load("post", src, row.post_test, obs)[0].max())
def t50_pred(tc, ts): return brentq(lambda t: exp1(tc / t) - 0.5 * exp1(tc / ts), 1e-6 * tc, ts)
SETS = {}
for name, T in (("XR refit", XM), ("v12 fits", V)):
    M = X.merge(T, on=["source", "obs"]); M["tstar"] = [tstar(a, b) for a, b in zip(M.source, M.obs)]
    for c in ("pre", "post"): M[f"p50_{c}"] = [t50_pred(tc, ts) for tc, ts in zip(M[f"tc_{c}"], M.tstar)]
    SETS[name] = M
fig = S.figure(180, 82); A = S.axes(fig, 18, 20, 62, 52); B = S.axes(fig, 108, 20, 62, 52)
ST = {"XR refit": dict(c=S.INK, mfc=S.INK), "v12 fits": dict(c=S.INK2, mfc="white")}; info = {}
for name, M in SETS.items():
    st = ST[name]
    for c, col in (("pre", S.PRE), ("post", S.POST)):
        A.loglog(M[f"p50_{c}"], M[f"{c}_t50"], ls="", marker="o", ms=3.6, mec=col, mfc=col if name == "XR refit" else "white", mew=0.8, zorder=3 if name == "XR refit" else 2)
    da = np.log10(M.post_t50 / M.pre_t50); dc = np.log10(M.tc_post / M.tc_pre); dp = np.log10(M.p50_post / M.p50_pre)
    B.plot(dc, da, ls="", marker="o", ms=3.6, mec=st["c"], mfc=st["mfc"], mew=0.8, zorder=3 if name == "XR refit" else 2)
    lv = np.log10(np.r_[M.pre_t50, M.post_t50]); lp = np.log10(np.r_[M.p50_pre, M.p50_post])
    info[name] = dict(n=len(M), rho_level=float(stats.spearmanr(lp, lv).statistic), med_log_ratio=float(np.median(lv - lp)),
                      rho_change=float(stats.spearmanr(dc, da).statistic), med_dlog_t50=float(np.median(da)), med_dlog_tc=float(np.median(dc)),
                      med_pred_dlog_t50=float(np.median(dp)), slope_pred=float(np.median(dp / dc)))
lo, hi = 10 ** 2, 10 ** 5; A.plot([lo, hi], [lo, hi], c=S.SPC, lw=0.8, zorder=1); A.set_xlim(lo, hi); A.set_ylim(lo, hi)
A.set_xlabel("t50 predicted from Theis t$_c$ and record length (s)"); A.set_ylabel("t50 measured, model-free (s)")
B.axhline(0, c=S.SPC, lw=0.5); B.axvline(0, c=S.SPC, lw=0.5); xx = np.array([-1.6, 1.0])
B.plot(xx, xx, c=S.SPC, lw=0.8, ls=(0, (3, 2))); B.plot(xx, 0.5 * xx, c=S.SPC, lw=0.8)
B.text(0.95, 0.9, "1:1", color=S.INK2, fontsize=6); B.text(0.95, 0.53, "Theis: ½", color=S.INK2, fontsize=6)
B.set_xlim(-1.6, 1.3); B.set_ylim(-1.6, 1.0); B.set_xlabel("Δlog t$_c$ (Theis)"); B.set_ylabel("Δlog t50 (model-free)")
for ax in (A, B):
    for s_ in ax.spines.values(): s_.set_visible(True)
S.letter(A, "a", dx_mm=-13); S.letter(B, "b", dx_mm=-13)
from matplotlib.lines import Line2D as L
h = [L([], [], ls="", marker="o", ms=3.6, mec=S.PRE, mfc=S.PRE, label="before"), L([], [], ls="", marker="o", ms=3.6, mec=S.POST, mfc=S.POST, label="after"),
     L([], [], ls="", marker="o", ms=3.6, mec=S.INK, mfc=S.INK, label=f"XR refit (n = {info['XR refit']['n']})"),
     L([], [], ls="", marker="o", ms=3.6, mec=S.INK2, mfc="white", label=f"v12 fits (n = {info['v12 fits']['n']})")]
fig.legend(handles=h, loc="lower left", ncol=4, fontsize=6, bbox_to_anchor=(16 / 180, 0.0), columnspacing=1.6)
fig.text(178 / 180, 0.01, "descriptive; pairs responding before and after", fontsize=5.6, color=S.INK2, ha="right", va="bottom")
S.save(fig, OUT); json.dump(info, open(OUT + "_numbers.json", "w"), indent=1); print(json.dumps(info, indent=1))
