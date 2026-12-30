"""fig_onset_distance_v2 (30 Dec 2026; v16u9_prereg.md part 4a, e) = the previous version with the model onsets of v16u9
(out/onset_fieldmodel_v2.csv, from out/scen_gk9_v29_link) instead of v16u8; everything else unchanged.
--- previous docstring follows ---
fig_onset_distance_v1 (29 Dec 2026, DESCRIPTIVE, display only; Bernard 10:25): arrival (onset) time vs source-monitoring distance, field
(a) and model (b), before and after stimulation, to read a mean-squared-displacement scaling r^2 ~ t^alpha (normal diffusion alpha = 1,
i.e. t ~ r^2; sub-diffusion alpha < 1, t rises faster than r^2; super-diffusion alpha > 1).
Data: field onsets out/onset/pairs.csv (ON test); model onsets ton_on of out/scen_gk9_v28 (9-network median, pairs with >= 5 networks
giving an arrival; states pre' and GK9o2m); distances isc_in/src/data/interval_distances.csv (straight-line distance between interval
midpoints). Fit: ordinary least squares of log10 t on log10 r over pairs, slope b, alpha = 2/b; 95 % interval by bootstrap over pairs
(4000 draws, seed 20261229). Not a test: the onset depends on the per-pair threshold and the rate, the network is not homogeneous, the
distance range is short (about 3-30 m), and pairs from one source are not independent.
usage (from dfnhm/examples): python3 -I -B field_analysis/onset/fig_onset_distance_v1.py -> figures_out/paper/fig_onset_distance_v1.png, out/onset_distance_v1.json/.csv"""
import os, sys, json, numpy as np, pandas as pd
EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
sys.path.insert(0, os.path.join(EX, "field_analysis")); import isc_style as ST
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_onset_distance_v2"); JS = os.path.join(EX, "out", "onset_distance_v2.json"); CSV = JS.replace(".json", ".csv")
assert not os.path.exists(STEM + ".png") and not os.path.exists(JS)
RD = pd.read_csv(os.path.join(ROOT, "isc_in", "src", "data", "interval_distances.csv"), index_col=0, encoding="utf-8")
D = pd.read_csv(os.path.join(EX, "out", "onset_fieldmodel_v2.csv"), encoding="utf-8")
D["r"] = [float(RD.loc[s, o]) for s, o in zip(D.source, D.obs)]; D.to_csv(CSV, index=False, encoding="utf-8")
rng = np.random.default_rng(20261229)
def fit(r, t):
    x, y = np.log10(r), np.log10(t); b, a = np.polyfit(x, y, 1); bs = []
    for _ in range(4000):
        i = rng.integers(0, len(x), len(x))
        if np.ptp(x[i]) > 0: bs.append(np.polyfit(x[i], y[i], 1)[0])
    lo, hi = np.percentile(bs, [2.5, 97.5]); return dict(n=int(len(x)), b=float(b), a=float(a), b_lo=float(lo), b_hi=float(hi), alpha=2 / b, alpha_lo=2 / hi, alpha_hi=2 / lo)
SRC = ["inj1p1", "inj1p4", "inj2p4", "inj2p5", "inj1p3", "prp1p1", "prp1p2", "prp1p3", "prp2p2"]
MK = dict(zip(SRC, ["o", "s", "D", "v", "^", "P", "X", "h", "<"]))
nm = lambda k: k[:-2].upper() + "-" + k[-1]
ST.apply(); W, H = 180.0, 98.0; fig = ST.figure(W, H); RES = {}; RX = np.array([2.5, 35])
for j, (who, col_t) in enumerate((("field", "t_field"), ("model", "t_med"))):
    ax = ST.axes(fig, 16 + j * 84, 30, 70, 60); RES[who] = {}; ytxt = 0.97
    for camp, col in (("before", ST.PRE), ("after", ST.POST)):
        U = D[(D.campaign == camp) & np.isfinite(D[col_t]) & (D[col_t] > 0)]
        for s in SRC:
            V = U[U.source == s]
            ax.plot(V.r, V[col_t], MK[s], ms=3.6, mfc=col, mec="white", mew=0.35, alpha=0.85, ls="")
        f = fit(U.r.values, U[col_t].values); RES[who][camp] = f
        RES[who][camp + "_by_source"] = {s: fit(U[U.source == s].r.values, U[U.source == s][col_t].values) for s in SRC if (U.source == s).sum() >= 4 and np.ptp(np.log10(U[U.source == s].r)) > 0.2}
        ax.plot(RX, 10 ** (f["a"] + f["b"] * np.log10(RX)), c=col, lw=1.1)
        lab = "before" if camp == "before" else "after"
        ax.text(0.03, ytxt, f"{lab}: t ∝ r$^{{{f['b']:.1f}}}$ [{f['b_lo']:.1f}, {f['b_hi']:.1f}],  α = {f['alpha']:.2f} [{f['alpha_lo']:.2f}, {f['alpha_hi']:.2f}],  n = {f['n']}",
                transform=ax.transAxes, fontsize=5.5, color=col, va="top"); ytxt -= 0.075
    # reference slope t ~ r^2 (normal diffusion), anchored at the before fit at r = 10 m
    a0 = RES[who]["before"]["a"] + RES[who]["before"]["b"]; ax.plot(RX, 10 ** (a0 + 2 * (np.log10(RX) - 1)), c=ST.INK2, lw=0.7, ls=(0, (3, 2)))
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(*RX); ax.set_ylim(5, 1e6)
    ax.set_xticks([3, 5, 10, 20, 30]); ax.set_xticklabels(["3", "5", "10", "20", "30"]); ax.xaxis.set_minor_formatter(plt.NullFormatter())
    ax.set_xlabel("distance between intervals r (m)"); ax.set_ylabel("arrival time t (s)" if j == 0 else "")
    if j: ax.set_yticklabels([])
    ax.set_title("field (ON-test onset)" if who == "field" else "model (9-network median; pre′ and GK9o2m)", fontsize=7, loc="left", pad=4)
    fig.text((6 + j * 84) / W, 93 / H, "ab"[j], fontsize=8, fontweight="bold", color=ST.INK)
h = [Line2D([], [], ls="", marker=MK[s], ms=3.8, mfc=ST.INK2, mec="white", mew=0.35, label=nm(s)) for s in SRC]
h += [Line2D([], [], c=ST.PRE, lw=1.1, label="before, fit"), Line2D([], [], c=ST.POST, lw=1.1, label="after, fit"), Line2D([], [], c=ST.INK2, lw=0.7, ls=(0, (3, 2)), label="t ∝ r² (α = 1)")]
fig.legend(handles=h, loc="lower left", ncol=6, fontsize=5.8, bbox_to_anchor=(14 / W, 7.0 / H), frameon=False, columnspacing=1.0, handletextpad=0.3)
fig.text(16 / W, 3.2 / H, "α = 2/b from t ∝ r^b (least squares in log-log; brackets: 95 % bootstrap over pairs). Descriptive: pairs from one source are not independent.",
         fontsize=5.3, color=ST.INK2, va="center")
ST.save(fig, STEM); json.dump(RES, open(JS, "x", encoding="utf-8"), indent=1)
for who in RES:
    for camp in ("before", "after"):
        f = RES[who][camp]; print(who, camp, f"b {f['b']:.2f} [{f['b_lo']:.2f},{f['b_hi']:.2f}] alpha {f['alpha']:.2f} [{f['alpha_lo']:.2f},{f['alpha_hi']:.2f}] n {f['n']}")
        print("   by source:", {s: round(v["b"], 2) for s, v in RES[who][camp + "_by_source"].items()})
