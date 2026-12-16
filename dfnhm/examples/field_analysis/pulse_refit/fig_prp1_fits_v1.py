"""PRP1-2 and PRP1-3 pulse tests: normalised decays with the PR refit (CBP, equal compliance; out/pr) and Bernard's original fits
(16 Dec 2026, DESCRIPTIVE). Bernard's pre fitted curves: 2 preHS_pt/results/res_pt_<int>_1_dd.txt (cols t, s, tc, sc; test 1 only saved).
No post fitted curves are saved in the archive; his post compliance comes from postHS_pt/matlab/process_<int>_<x>.m (Ceff, Vs).
usage: python3 .../fig_prp1_fits_v1.py <pre dir> <post dir> <out stem>"""
import os, sys, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.special import j0, j1, y0, y1
EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); PRE, POST, OUT = sys.argv[1:4]
for e in (".png", ".pdf"): assert not os.path.exists(OUT + e), OUT + e
INK, INK2, SPC = "#222222", "#6b6b6b", "#8a8a8a"
plt.rcParams.update({"font.size": 7, "font.family": "DejaVu Sans", "axes.linewidth": 0.9, "axes.edgecolor": SPC, "xtick.major.width": 0.7, "ytick.major.width": 0.7,
                     "xtick.major.size": 2.5, "ytick.major.size": 2.5, "xtick.color": INK, "ytick.color": INK, "axes.labelcolor": INK})
lnu = np.linspace(np.log(1e-12), np.log(1e4), 60001); u = np.exp(lnu)
def F(a, beta):
    f = (u * j0(u) - 2 * a * j1(u)) ** 2 + (u * y0(u) - 2 * a * y1(u)) ** 2
    return np.array([8 * a / np.pi ** 2 * np.trapezoid(np.exp(-b * u ** 2 / a) / f, lnu) for b in beta])
T = pd.read_csv(os.path.join(EX, "out", "pr", "tests.csv")); I = pd.read_csv(os.path.join(EX, "out", "pr", "intervals.csv"), index_col=0)
DK = pd.read_csv(os.path.join(EX, "..", "..", "data", "aperture_all_intervals.csv"), index_col=0)
HIS = {"prp1p2": dict(pre=[(3.75e-3, 8.07e-8), (3.75e-3, 6.22e-8)], post=[(8e-3, 3e-9), (8e-3, 1.5e-9), (8e-3, 1.2e-9)]),
       "prp1p3": dict(pre=[(2.42e-3, 2.04e-7), (2.42e-3, 1.39e-7)], post=[(3.5e-3, 6.9e-8), (3.5e-3, 8e-8), (3.5e-3, 4e-8)])}
COLS = ["#2166ac", "#4393c3", "#92c5de"]; PCOLS = ["#b2182b", "#d6604d", "#f4a582"]
fig, axs = plt.subplots(2, 2, figsize=(180/25.4, 120/25.4)); fig.subplots_adjust(left=0.08, right=0.98, top=0.88, bottom=0.09, hspace=0.6, wspace=0.18)
for i, k in enumerate(["prp1p2", "prp1p3"]):
    for j, camp in enumerate(["pre", "post"]):
        ax = axs[i, j]; R = T[(T.interval == k) & (T.campaign == camp) & T.tau.notna()]
        for n, (_, r) in enumerate(R.iterrows()):
            f = f"{PRE}/{r.file}" if camp == "pre" else f"{POST}/_dp input/{k}/{r.file}"; d = np.loadtxt(f); t, y = d[:, 0], d[:, 2]; m = t > 0
            c = (COLS if camp == "pre" else PCOLS)[n % 3]
            ax.plot(t[m], y[m], "o", ms=1.8, mfc=c, mec="none", alpha=0.6)
            tt = np.logspace(-0.5, 3, 160); ax.plot(tt, F(r.alpha, tt / r.tau), c=c, lw=1.1, label=f"test {r.test}: refit τ = {r.tau:.1f} s (α = {r.alpha:.0e}), R² {r.r2:.3f}")
        if camp == "pre":
            g = f"{PRE}/results/res_pt_{k}_1_dd.txt"
            if os.path.exists(g):
                d = np.loadtxt(g); ax.plot(d[:, 2], d[:, 3], c="black", lw=1.0, ls=(0, (3, 2)), label="Bernard's fit, test 1 (saved curve)")
        vc = [a * b for a, b in HIS[k][camp]]
        ax.text(0.98, 0.62, f"Bernard's V·C_eff: " + ", ".join(f"{v:.1e}" for v in vc) + " m³/Pa", transform=ax.transAxes, ha="right", fontsize=5.6, color=INK2)
        ax.set_xscale("log"); ax.set_xlim(0.5, 1000); ax.set_ylim(-0.05, 1.05); ax.axhline(0.5, c=SPC, lw=0.4, ls=(0, (2, 2)))
        for s in ("top", "right"): ax.spines[s].set_visible(False)
        ax.set_xlabel("time since shut-in (s)"); ax.set_ylabel("Δp/Δp₀ (record)") if j == 0 else None
        ax.set_title(f"{k[:-2].upper()}-{k[-1]}, {'before (Jan 2017)' if camp == 'pre' else 'after (Mar 2017)'}", loc="left", fontsize=7, fontweight="bold", color=INK)
        ax.legend(fontsize=5.4, frameon=False, loc="upper right")
    hp = np.median([a * b for a, b in HIS[k]["pre"]]); hq = np.median([a * b for a, b in HIS[k]["post"]]); dvc = np.log10(hq / hp)
    txt = (f"Δlog k: Bernard {DK.loc[k, 'dlogk']:+.2f} = shape {DK.loc[k, 'dlogk'] - dvc:+.2f} + compliance {dvc:+.2f}   |   "
           f"refit (equal compliance) {I.loc[k, 'dlogT_refit']:+.2f}, α fixed 10⁻⁵ {I.loc[k, 'dlogT_refit_a1e-5']:+.2f}")
    fig.text(0.08, 0.94 - i * 0.486, txt, fontsize=6.3, color=INK, fontweight="bold")
fig.savefig(OUT + ".png", dpi=300); fig.savefig(OUT + ".pdf"); print("saved", OUT)
