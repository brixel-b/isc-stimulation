"""fig_cp_upscale_v1 (29 Dec 2026): figure of the pre-registered cp_upscale test (cp_upscale_prereg.md, amendments 1-2; cp_upscale_v3).
(a) two-point steady conductance C_eff vs critical-bond transmissivity T_c of the widest path, before (pre') and after (GK9o2m), 9 networks,
    with the pooled OLS fit; (b) leave-one-network-out RMSE of log C_eff for T_c and the three path means, T weights (primary) and T/L (S1);
    (c) change in log C_eff vs change in log T_c for the 34 pairs connected before, with the 1:1 line.
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B fig_cp_upscale_v1.py"""
import os, sys, json, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
sys.path[:0] = [os.path.join(EX, "field_analysis")]; import isc_style as ST
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_cp_upscale_v1"); assert not os.path.exists(STEM + ".png")
OD = os.path.join(EX, "out", "cp_upscale_v3"); D = pd.read_csv(os.path.join(OD, "pairs.csv")); S = json.load(open(os.path.join(OD, "summary.json"), encoding="utf-8"))
P = S["primary"]; print("H1", P["H1"], round(P["rho"], 3), round(P["slope"], 3), [round(x, 3) for x in P["slope_ci95"]], "H2", P["H2"], P["best"], "S1 H2", S["S1_TL_weights"]["H2"])
ST.apply(); W, H = 180.0, 66.0; fig = ST.figure(W, H)
# (a)
ax = ST.axes(fig, 20, 12, 46, 46)
pre = D[D.pre_P_connected]; post = D[D.post_P_connected]
ax.plot(pre.pre_P_logTc, pre.pre_logCeff, "o", ms=3.2, mfc="white", mec=ST.PRE, mew=0.8, label=f"before (n = {len(pre)})")
ax.plot(post.post_P_logTc, post.post_logCeff, "o", ms=3.2, mfc=ST.POST, mec="white", mew=0.3, label=f"after (n = {len(post)})")
x = np.r_[pre.pre_P_logTc, post.post_P_logTc]; y = np.r_[pre.pre_logCeff, post.post_logCeff]; a, b = np.polyfit(x, y, 1); xx = np.array([x.min(), x.max()])
ax.plot(xx, a * xx + b, c=ST.INK, lw=0.9, label=f"fit: slope {P['slope']:.2f} [{P['slope_ci95'][0]:.2f}, {P['slope_ci95'][1]:.2f}]")
ax.plot(xx, xx + (y.mean() - x.mean()), c=ST.INK2, lw=0.7, ls="--", label="slope 1")
ax.set_xlabel("log$_{10}$ T$_c$ (m$^2$ s$^{-1}$)"); ax.set_ylabel("log$_{10}$ C$_{eff}$ (m$^2$ s$^{-1}$)")
ax.set_title(f"C$_{{eff}}$ vs critical bond (ρ = {P['rho']:.2f})", loc="left", fontsize=7, pad=3)
ax.legend(loc="lower right", fontsize=5.4, handletextpad=0.3, labelspacing=0.3, borderaxespad=0.2); ax.margins(0.05)
ST.letter(ax, "a")
# (b)
bx = ST.axes(fig, 84, 12, 38, 46); keys = ["Tc", "harm", "geo", "arith"]; lab = ["T$_c$", "harmonic", "geometric", "arithmetic"]; yy = np.arange(len(keys))
r0 = [S["primary"]["lono_rmse"][k] for k in keys]; r1 = [S["S1_TL_weights"]["lono_rmse"][k] for k in keys]
bx.barh(yy + 0.19, r0, 0.36, color="#7a7a7a", label="weights T (primary)"); bx.barh(yy - 0.19, r1, 0.36, color="#c4c4c4", label="weights T/L (S1)")
for i in range(len(keys)): bx.text(r0[i] + 0.03, yy[i] + 0.19, f"{r0[i]:.2f}", va="center", fontsize=5.4); bx.text(r1[i] + 0.03, yy[i] - 0.19, f"{r1[i]:.2f}", va="center", fontsize=5.4)
bx.set_yticks(yy); bx.set_yticklabels(lab); bx.invert_yaxis(); bx.set_xlim(0, 1.9); bx.set_xlabel("LONO RMSE of log$_{10}$ C$_{eff}$")
bx.set_title("predictor of C$_{eff}$ (path)", loc="left", fontsize=7, pad=3); bx.legend(loc="upper right", fontsize=5.4, handletextpad=0.4, borderaxespad=0.2)
for s in ("top", "right"): bx.spines[s].set_visible(False)
ST.letter(bx, "b", dx_mm=-17)
# (c)
cx = ST.axes(fig, 136, 12, 40, 46); d = D[D.pre_P_connected]; dT = d.post_P_logTc - d.pre_P_logTc; dC = d.post_logCeff - d.pre_logCeff
cx.plot(dT, dC, "o", ms=3.2, mfc=ST.POST, mec="white", mew=0.3); m = max(dT.max(), dC.max()) + 0.3
cx.plot([0, m], [0, m], c=ST.INK2, lw=0.7, ls="--"); cx.set_xlim(-0.2, m); cx.set_ylim(-0.2, m)
cx.set_xlabel("Δ log$_{10}$ T$_c$"); cx.set_ylabel("Δ log$_{10}$ C$_{eff}$")
cx.set_title(f"gain follows T$_c$ (ρ = {P['H3_rho_dC_dTc']:.2f}, n = {P['H3_n']})", loc="left", fontsize=7, pad=3)
cx.text(0.04, 0.96, "dashed: 1:1", transform=cx.transAxes, ha="left", va="top", fontsize=5.4, color=ST.INK2)
ST.letter(cx, "c")
# Shows: Critical-path upscaling, 9 networks: (a) log C_eff vs log T_c before/after, (b) LONO RMSE by predictor, (c) gain in C_eff vs gain in T_c. rho 0.98, slope 0.92 [0.82, 0.97]; harmonic mean edges T_c with T weights, T_c best with T/L.
# Methods:
# 1. States pre' and GK9o2m of the 9 field-like networks; 38 pairs (stimulated interval -> K9o2 target); 4 pairs not connected before appear after only.
# 2. C_eff: steady two-point conductance (head 1 at source, 0 at target, no-flow edge), gated solver, mean of source and target flux (amendment 2).
# 3. T_c and path means from the maximum spanning tree on segment T >= 1e-14 (S1: weights T/L).
# 4. (a) pooled OLS fit; slope interval = 95 % cluster bootstrap over networks (2000 draws).
# 5. (b) leave-one-network-out RMSE of a linear fit on each predictor; (c) 34 pairs connected before, Spearman rho.
ST.save(fig, STEM); plt.close(fig)
