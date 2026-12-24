"""Figure (24 Dec 2026; descriptive; Bernard 01:13 'plot the msd'): mean-squared-displacement analogue for pressure diffusion, r^2
against arrival (onset) time, r^2 ~ t^alpha with alpha = 2/dw (1 = normal diffusion, < 1 sub-, > 1 super-diffusion).
(a) field pre-stimulation, (b) field post-stimulation: TW onsets (out/windows/pairs.csv), 3D interval distance; (c) model G1 seed 29 at
the step-A state: first time dp/Q >= 1e-3 kPa per ml/min (fixed threshold, not the field noise threshold), r in the 2D section.
Lines: pooled fit of log t on log r with one intercept per source (as out/anomalous_v1.json), drawn as alpha = 2/dw through the data
centre; dashed: slope 1 (normal diffusion). Marker colour: source.
usage (from dfnhm/examples/field_analysis/windows): python3 fig_msd_v1.py -> figures_out/paper/fig_msd_v1.png/.pdf"""
import os, sys, json, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_msd_v1"); assert not os.path.exists(STEM + ".png")
sys.path[:0] = [os.path.join(EX, "field_analysis")]
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import isc_style as ST
A = json.load(open(os.path.join(EX, "out", "anomalous_v1.json")))
P = pd.read_csv(os.path.join(EX, "out", "windows", "pairs.csv"))
def field(ep):
    k = (P[f"{ep}_class"] == "RESPONDS") & np.isfinite(P[f"ton_{ep}"]) & np.isfinite(P.r) & (P.r > 0)
    return pd.DataFrame(dict(src=P.source[k], r=P.r[k], t=P[f"ton_{ep}"][k]))
D = json.load(open(os.path.join(EX, "out", "fig_pressure_stepA_v1", "pressure_r29.json"))); rows = []
for key, v in D.items():
    t, p = np.asarray(v["t"]), np.asarray(v["dp_per_q"]); j = np.where(p >= 1e-3)[0]
    if len(j) and j[0] > 0: rows.append(dict(src=key.split(">")[0], r=v["r"], t=float(t[j[0]])))
SETS = [("Field, before stimulation", field("pre"), A["field_pre"]), ("Field, after stimulation", field("post"), A["field_post"]),
        ("Model G1, seed 29 (step A)", pd.DataFrame(rows), A["model_seed29_th0.001"])]
MAIN = {"inj1p1": "#e66101", "inj1p4": "#2e8b3a", "inj2p4": "#2a6fdb"}; OTHER = "#9a9a9a"
def lab(s): return s[:3].upper() + s[3] + "-" + s[5]
ST.apply(); W, H = 180, 76; fig = ST.figure(W, H); w = 46.0; gap = 12.0; y0 = 16.0; h = 46.0
for i, (title, df, a) in enumerate(SETS):
    ax = ST.axes(fig, 14 + i * (w + gap), y0, w, h); ax.set_xscale("log"); ax.set_yscale("log")
    for s, g in df.groupby("src"):
        ax.plot(g.t, g.r ** 2, "o", ms=2.6, mfc=MAIN.get(s, OTHER), mec="white", mew=0.3, alpha=0.95, zorder=3)
    dw, (lo, hi) = a["pooled"], a["pooled_ci"]; al = 2 / dw
    lt, lr2 = np.log10(df.t).mean(), np.log10(df.r ** 2).mean(); tt = np.array([1e0, 1e5])
    ax.plot(tt, 10 ** (lr2 + al * (np.log10(tt) - lt)), color=ST.INK, lw=0.9, zorder=2)
    ax.plot(tt, 10 ** (lr2 + 1.0 * (np.log10(tt) - lt)), color=ST.INK2, lw=0.7, ls=(0, (3, 2)), zorder=2)
    ax.set_xlim(1, 1e5); ax.set_ylim(3, 3e3); ax.set_xlabel("onset time t (s)")
    if i == 0: ax.set_ylabel("r² (m²)")
    alo, ahi = 2 / hi if hi > 0 else np.inf, 2 / lo if lo > 0 else np.inf
    txt = f"α = 2/dw = {al:.1f}\n(dw {dw:.1f}, 95 % {lo:.1f}–{hi:.1f})"
    ax.text(0.04, 0.96, txt, transform=ax.transAxes, fontsize=5.4, va="top", color=ST.INK)
    ax.set_title(title, fontsize=6.6, pad=3, loc="center"); ST.letter(ax, "abc"[i], dx_mm=-1.0, dy_mm=1.5)
fig.legend([plt.Line2D([], [], ls="", marker="o", ms=3, mfc=c, mec="white") for c in MAIN.values()] + [plt.Line2D([], [], ls="", marker="o", ms=3, mfc=OTHER, mec="white"),
            plt.Line2D([], [], color=ST.INK, lw=0.9), plt.Line2D([], [], color=ST.INK2, lw=0.7, ls=(0, (3, 2)))],
           [f"source {lab(s)}" for s in MAIN] + ["other sources", "pooled fit", "slope 1 (normal diffusion)"],
           loc="center", bbox_to_anchor=(0.5, 3.0 / H), ncol=6, fontsize=5.6, frameon=False, handlelength=1.4, columnspacing=1.1)
fig.text(14 / W, (H - 2.5) / H, "MSD analogue for pressure diffusion: squared source–observation distance against onset time, r² ∝ t^α (α = 1 normal, < 1 sub-, > 1 super-diffusive).\n"
         "Field: TW onsets, 3D distance. Model: fixed threshold 10⁻³ kPa per ml/min, distance in the 2D section (not a like-for-like comparison).", fontsize=5.6, color=ST.INK2, va="top")
ST.save(fig, STEM)
