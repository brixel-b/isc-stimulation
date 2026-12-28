"""fig_xh_mean_v2 (28 Dec 2026): from out/xh_mean_v2 (head of disconnected nodes excluded); flow density floored at 1e-6 /m
(log -6) so stagnant cells do not dominate the colour scale and differences; transient maps show log10(dp/dp_source) floored at -3
(the source dp/Q change is in the metric panel); shorter metric titles; metric bars are MEDIANS (network 231: INJ2-4 is isolated in pre', d_Q/L90/bottleneck outliers). Earlier: fig_xh_mean_v1 (28 Dec 2026, DESCRIPTIVE; Bernard 09:18): ensemble-mean pre' and post (GK9o) maps and metric panels over the 9 field-like
networks, from out/xh_mean_v1 (definitions in xh_mean_v1.py).
 fig_xh_mean_steady_<src>_v1: rows = steady flow density (mean of sum l|q|/Q per 1 m cell, log), flow-backbone probability, invasion
   probability (invaded before 25 m), mean steady head h; columns = pre', post, post - pre' (log ratio for flow density).
 fig_xh_mean_transient_<src>_v1: mean log10(dp/Q) (kPa per mL/min of field rate) at t = 10, 100, 1000, 10000 s; columns pre', post, difference.
   Maps: means over the networks with fracture nodes in a cell; cells occupied in fewer than 3 of 9 networks are blank. Probabilities over all 9.
 fig_xh_mean_metrics_v1: per metric, pre' vs post for each source (dots = networks, bar = ensemble mean), steady and transient.
usage (from dfnhm/examples/field_analysis/windows): python3 fig_xh_mean_v2.py"""
import os, sys, json, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
sys.path[:0] = [os.path.join(EX, "field_analysis")]; import isc_style as ST
IN = os.path.join(EX, "out", "xh_mean_v2"); FIGD = os.environ.get("XHM_DRYDIR") or os.path.join(ROOT, "figures_out", "paper"); SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]
SRC = ["inj1p4", "inj1p1", "inj2p4"]; LAB = {"inj1p4": "INJ1-4 (S3.1)", "inj1p1": "INJ1-1 (S1.2)", "inj2p4": "INJ2-4"}; COL = {"inj1p4": "#2e8b3a", "inj1p1": "#e66101", "inj2p4": "#0072B2"}
D = {s: np.load(os.path.join(IN, f"s{s}.npz")) for s in SEEDS}; J = {s: json.load(open(os.path.join(IN, f"s{s}.json"), encoding="utf-8")) for s in SEEDS}
g = J[27]["grid"]; X0, Y0, NX, NY = g["x0"], g["y0"], g["nx"], g["ny"]; EXT = (0, NX, 0, NY); TS = J[27]["times"]
P = pd.read_csv(os.path.join(EX, "out", "fld3_a1", "pairs.csv")).groupby("source")[["Qpre", "Qpost"]].max()
OCC = np.mean([D[s]["occ"] for s in SEEDS], 0); OK = OCC >= 3 / 9
S1 = np.mean([D[s]["s1_cells"] for s in SEEDS], 0); S3 = np.mean([D[s]["s3_cells"] for s in SEEDS], 0); BH = np.mean([D[s]["bh_cells"] for s in SEEDS], 0) > 0.5
BR = np.mean([D[s]["bridge_cells"] for s in SEEDS], 0); GO = np.mean([D[s]["gopen_cells"] for s in SEEDS], 0)
def stack(key): return np.stack([D[s][key].astype(float) for s in SEEDS])
def nmean(key, log=False):
    A = stack(key); A = np.where(np.isfinite(A) & (A > 0), np.log10(np.maximum(A, 1e-6)), np.where(np.isfinite(A), -6.0, np.nan)) if log else A
    with np.errstate(all="ignore"): m = np.nanmean(A, 0)
    return np.where(OK, m, np.nan)
def src_cell(src):
    a = np.nanmean(stack(f"trn_{src}_pre_0"), 0); iy, ix = np.unravel_index(np.nanargmax(a), a.shape); return ix + 0.5, iy + 0.5
ST.apply(); INK, GREY = "#222222", "#9a9a9a"
def overlay(ax, src):
    ax.contour(np.arange(NX) + 0.5, np.arange(NY) + 0.5, S1, [0.5], colors="#e66101", linewidths=0.5)
    ax.contour(np.arange(NX) + 0.5, np.arange(NY) + 0.5, S3, [0.5], colors="#2e8b3a", linewidths=0.5)
    by, bx = np.nonzero(BH); ax.scatter(bx + 0.5, by + 0.5, s=0.25, c=INK, marker="s", lw=0, zorder=4)
    x, y = src_cell(src); ax.plot(x, y, marker="*", ms=6, mfc="white", mec=INK, mew=0.6, zorder=5)
    ax.set_xticks([]); ax.set_yticks([]); ax.set_xlim(0, NX); ax.set_ylim(0, NY)
    for sp in ax.spines.values(): sp.set_color(GREY)
def map_fig(src, rows, stem, title):
    pw, ph = 30.0, 30.0 * NY / NX; x0s = [8, 8 + pw + 3, 8 + 2 * pw + 22]; H = 14 + len(rows) * (ph + 6) + 8; fig = ST.figure(150, H)
    for r, (lab, A0, A1, kind, dlab) in enumerate(rows):
        y = H - 10 - (r + 1) * (ph + 6) + 2
        if kind == "p": vmin, vmax, cm = 0, 1, "viridis"
        else:
            both = np.r_[A0[np.isfinite(A0)], A1[np.isfinite(A1)]]; vmin, vmax = np.percentile(both, [2, 98]); cm = "viridis"
        for c, A in enumerate((A0, A1)):
            ax = ST.axes(fig, x0s[c], y, pw, ph); im = ax.imshow(A, origin="lower", extent=EXT, cmap=cm, vmin=vmin, vmax=vmax, interpolation="nearest"); overlay(ax, src)
            if r == 0: ax.set_title(["pre'", "post (GK9o)"][c], fontsize=7)
            if c == 0: ax.set_ylabel(lab, fontsize=6.2)
        cax = ST.axes(fig, x0s[1] + pw + 1.5, y + 2, 1.6, ph - 4); cb = fig.colorbar(im, cax=cax); cb.ax.tick_params(labelsize=5.5, length=1.5); cb.outline.set_linewidth(0.4)
        Dd = A1 - A0; v = np.nanpercentile(np.abs(Dd), 98) if np.isfinite(Dd).any() else 1; v = v if v > 0 else 1
        ax = ST.axes(fig, x0s[2], y, pw, ph); im = ax.imshow(Dd, origin="lower", extent=EXT, cmap="RdBu_r", norm=TwoSlopeNorm(0, -v, v), interpolation="nearest"); overlay(ax, src)
        if r == 0: ax.set_title("post − pre'", fontsize=7)
        cax = ST.axes(fig, x0s[2] + pw + 1.5, y + 2, 1.6, ph - 4); cb = fig.colorbar(im, cax=cax); cb.ax.tick_params(labelsize=5.5, length=1.5); cb.outline.set_linewidth(0.4)
        cb.set_label(dlab, fontsize=5.5)
    fig.text(0.5, 1 - 3.5 / H, title, ha="center", va="top", fontsize=7.5)
    fig.text(0.5, 2.5 / H, "lines: S1 (orange) / S3 (green) zones in ≥ 5 of 9 networks; black: boreholes; ★ source; blank: fracture in < 3 networks; 1 m cells",
             ha="center", va="bottom", fontsize=5.6, color=INK)
    ST.save(fig, os.path.join(FIGD, stem)); plt.close(fig)
for src in SRC:
    fd0, fd1 = nmean(f"fd_{src}_pre", True), nmean(f"fd_{src}_post", True)
    pb0, pb1 = stack(f"fb_{src}_pre").mean(0), stack(f"fb_{src}_post").mean(0); pi0, pi1 = stack(f"inv_{src}_pre").mean(0), stack(f"inv_{src}_post").mean(0)
    h0, h1 = nmean(f"hd_{src}_pre"), nmean(f"hd_{src}_post")
    map_fig(src, [("flow density\nlog Σl|q|/Q (m⁻¹)", fd0, fd1, "v", "Δlog"), ("flow-backbone\nprobability", pb0, pb1, "p", "Δ probability"),
                  ("invasion (to 25 m)\nprobability", pi0, pi1, "p", "Δ probability"), ("steady head h/h$_{src}$", h0, h1, "v", "Δh/h$_{src}$")],
            f"fig_xh_mean_steady_{src}_v2", f"Steady radial flow from {LAB[src]}: mean of 9 field-like networks")
    rows = []
    for it, t in enumerate(TS):
        A = []
        for st in ("pre", "post"):
            K = np.log10(stack(f"trn_{src}_{st}_{it}"))
            with np.errstate(all="ignore"): A.append(np.where(OK, np.nanmean(K, 0), np.nan))
        rows.append((f"t = {t:g} s\nlog dp/dp$_{{source}}$", A[0], A[1], "v", "Δlog"))
    map_fig(src, rows, f"fig_xh_mean_transient_{src}_v2", f"Transient constant-rate test from {LAB[src]} (closed edge): mean of 9 networks")
# --- metric panels ---
MET = [("d_Q", "flow participation d$_Q$", None), ("L90", "L90 (length fraction)", None), ("L_flow", "backbone length (m)", None),
       ("S3", "S3 flow share", None), ("bridge", "bridge flow share", None), ("bottleneck_med", "median bottleneck log T*", None),
       ("logC_med", "median dipole log C", None), ("inv_binding_logT", "invasion binding log T", None), ("Lh1", "steady: length h ≥ 0.01 (m)", None),
       ("Lp1_1", "pressurised length, 10² s (m)", None), ("Lp1_2", "pressurised length, 10³ s (m)", None), ("dpsrc_3", "source log dp/Q at 10⁴ s", None)]
def val(s, src, st, k):
    d = J[s]["sources"][src][st]
    if k in ("S3", "bridge"): return d["share"][k]
    if k.startswith("Lp1_"): return d["Lp1"][int(k[-1])]
    if k.startswith("dpsrc_"): return np.log10(d["dp_src_over_Q"][int(k[-1])])
    return d[k]
fig = ST.figure(180, 118); out = {}
for i, (k, lab, _) in enumerate(MET):
    r, c = divmod(i, 4); ax = ST.axes(fig, 14 + c * 43.5, 84 - r * 37, 32, 25)
    for j, src in enumerate(SRC):
        v0 = np.array([val(s, src, "pre", k) for s in SEEDS]); v1 = np.array([val(s, src, "post", k) for s in SEEDS]); out.setdefault(k, {})[src] = dict(pre=float(np.median(v0)), post=float(np.median(v1)))
        xa, xb = 3 * j, 3 * j + 1
        for a, b_ in zip(v0, v1): ax.plot([xa, xb], [a, b_], c=COL[src], lw=0.4, alpha=0.45)
        ax.scatter([xa] * 9, v0, s=4, facecolor="white", edgecolor=COL[src], lw=0.5, zorder=3); ax.scatter([xb] * 9, v1, s=4, color=COL[src], lw=0, zorder=3)
        ax.plot([xa - 0.35, xa + 0.35], [np.median(v0)] * 2, c=INK, lw=1.1, zorder=4); ax.plot([xb - 0.35, xb + 0.35], [np.median(v1)] * 2, c=INK, lw=1.1, zorder=4)
    ax.set_xticks([0.5, 3.5, 6.5]); ax.set_xticklabels(["INJ1-4", "INJ1-1", "INJ2-4"], fontsize=5.8); ax.set_xlim(-0.8, 7.8); ax.tick_params(labelsize=5.8)
    ax.set_title(lab, fontsize=6.3); ST.letter(ax, "abcdefghijkl"[i], dx_mm=-10)
fig.text(0.5, 2.0 / 118, "open: pre'; filled: post (GK9o); lines join a network; black bars: median of 9; pressurised: dp ≥ 1 % of source dp", ha="center", va="bottom", fontsize=6, color=INK)
ST.save(fig, os.path.join(FIGD, "fig_xh_mean_metrics_v2")); plt.close(fig)
json.dump(out, open(os.path.join(FIGD if os.environ.get("XHM_DRYDIR") else IN, "metric_medians.json"), "x", encoding="utf-8"), indent=1)
