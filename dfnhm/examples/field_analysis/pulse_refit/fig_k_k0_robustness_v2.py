"""DESCRIPTIVE, post hoc (audit 22 Dec 2026, finding M2). Robustness of the F8 slope of log(k/k0) on log k0, stimulated intervals (n 6).
a: main refit (filled) vs storage alpha = 1e-5 (open), with both regression lines. b: slope and p for the main fit, alpha = 1e-5 and
each leave-one-out fit; p = OLS t-test and exact permutation p (all 720 orderings of the six dlog k values).
Inputs: isc_in/src/data/pre_post_interval_k.csv (log k0, original pre fits), isc_in/src/data/hs_injection.csv, out/pr/intervals.csv.
usage (from dfnhm/examples): python3 field_analysis/pulse_refit/fig_k_k0_robustness_v1.py -> <repo>/figures_out/paper/fig_k_k0_robustness_v2.{png,pdf,json}"""
import os, sys, json, itertools, numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy import stats
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import isc_style as S
EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); ISC = os.path.join(EX, "..", "..", "isc_in", "src", "data")
STEM = os.path.join(EX, "..", "..", "figures_out", "paper", "fig_k_k0_robustness_v2")
K = pd.read_csv(f"{ISC}/pre_post_interval_k.csv", index_col=0); H = pd.read_csv(f"{ISC}/hs_injection.csv").set_index("interval")
PR = pd.read_csv(os.path.join(EX, "out", "pr", "intervals.csv"), index_col=0)
ST = ["inj1p4", "inj1p1", "inj1p3", "inj2p1", "inj1p2", "inj1p5"]
lab = lambda i: f"{i[:3].upper()}{i[3]}-{i[5]}"
x = K.loc[ST, "logk0"]; YM = PR.loc[ST, "dlogT_refit"]; YA = PR.loc[ST, "dlogT_refit_a1e-5"]
sd = lambda rg, n: np.where(n > 1, (rg / 2) / np.sqrt(np.clip(n, 1, None)), 0.0)
se = np.sqrt(sd(PR.loc[ST, "pre_logtau_rng"].fillna(0), PR.loc[ST, "n_pre"]) ** 2 + sd(PR.loc[ST, "post_logtau_rng"].fillna(0), PR.loc[ST, "n_post"]) ** 2)

def fit(xx, yy):
    r = stats.linregress(xx, yy); obs = r.slope
    perm = [stats.linregress(xx, np.array(p)).slope for p in itertools.permutations(yy)]
    return dict(n=len(xx), slope=r.slope, intercept=r.intercept, r2=r.rvalue ** 2, p=r.pvalue, p_perm=float(np.mean(np.array(perm) <= obs + 1e-12)))
rows = [("All six, main fit", fit(x.values, YM.values)), ("All six, α = 10⁻⁵", fit(x.values, YA.values))]
for i in ST:
    m = [j for j in ST if j != i]; rows.append((f"Without {lab(i)} ({H.loc[i, 'hs']})", fit(x[m].values, YM[m].values)))

S.apply(); fig = S.figure(180, 80)
A = S.axes(fig, 14, 11, 70, 62); B = S.axes(fig, 128, 11, 28, 62)
for i in ST:
    c = S.HSC[H.loc[i, "hs"]]
    A.plot([x[i], x[i]], [YM[i], YA[i]], color=c, lw=0.7, alpha=0.6, zorder=2)
    A.errorbar(x[i], YM[i], yerr=se[ST.index(i)], fmt="o", ms=5, mfc=c, mec="k", mew=0.5, ecolor=c, elinewidth=0.8, capsize=0, zorder=4)
    A.plot(x[i], YA[i], "o", ms=5, mfc="white", mec=c, mew=1.0, zorder=3)
    dx, dy, ha = {"inj1p4": (-0.12, -0.17, "right"), "inj1p1": (0.12, 0.0, "left"), "inj1p3": (-0.12, -0.12, "right"), "inj2p1": (0.12, 0.14, "left"),
                  "inj1p2": (0.12, -0.14, "left"), "inj1p5": (0.12, 0.10, "left")}[i]
    A.text(x[i] + dx, YM[i] + dy, f"{lab(i)} ({H.loc[i, 'hs']})", fontsize=6, color=S.INK, ha=ha, va="center")
xs = np.linspace(-17.6, -13.4, 50)
for (name, r), ls, col in zip(rows[:2], ("-", "--"), ("#1f5fc9", "#7a9cd6")):
    A.plot(xs, r["intercept"] + r["slope"] * xs, ls=ls, color=col, lw=1.0, zorder=1)
A.axhline(0, color="0.75", lw=0.6, zorder=0)
r0, r1 = rows[0][1], rows[1][1]
A.text(0.97, 0.97, f"main: slope {r0['slope']:.2f}, R² {r0['r2']:.2f}, p {S.fmt_p(r0['p'])}\nα = 10⁻⁵: slope {r1['slope']:.2f}, R² {r1['r2']:.2f}, p {S.fmt_p(r1['p'])}",
       transform=A.transAxes, ha="right", va="top", fontsize=6, color=S.INK, linespacing=1.4)
h1, = A.plot([], [], "o", ms=5, mfc="0.5", mec="k", mew=0.5); h2, = A.plot([], [], "o", ms=5, mfc="white", mec="0.4", mew=1.0)
A.legend([h1, h2], ["main refit (equal compliance)", "storage α = 10⁻⁵"], loc="lower left", handletextpad=0.3)
A.set_xlim(-17.6, -13.4); A.set_ylim(-0.55, 2.8); A.set_xticks([-17.5, -16.5, -15.5, -14.5, -13.5])
A.set_xlabel("log k₀ before stimulation (m²)"); A.set_ylabel("Δlog k = log(k/k₀)")
n = len(rows); yy = np.arange(n)[::-1]
for (name, r), y in zip(rows, yy):
    filled = r["p"] < 0.05; col = "#1f5fc9" if y >= n - 2 else "0.3"
    B.plot(r["slope"], y, "o", ms=4.5, mfc=col if filled else "white", mec=col, mew=0.9, zorder=3)
    B.text(-1.02, y, name, ha="right", va="center", fontsize=6, color=S.INK)
    B.text(0.03, y, f"{S.fmt_p(r['p'])}  ({S.fmt_p(r['p_perm'])})", ha="left", va="center", fontsize=6, color=S.INK)
B.axvline(0, color="0.75", lw=0.6); B.axhline(n - 2.5, color="0.85", lw=0.5)
B.set_xlim(-0.9, 0); B.spines["right"].set_visible(False); B.spines["top"].set_visible(False); B.set_ylim(-0.7, n - 0.3); B.set_yticks([]); B.set_xticks([-0.8, -0.4, 0]); B.set_xticks([-0.6, -0.2], minor=True)
B.set_xlabel("slope of Δlog k on log k₀"); B.text(0.03, n - 0.15, "p (perm. p)", ha="left", va="bottom", fontsize=6, color=S.INK2 if hasattr(S, "INK2") else S.INK)
B.spines["left"].set_visible(False)
fig.text(156 / 180, 75.5 / 80, "filled: p < 0.05; open: p ≥ 0.05", fontsize=6, color=S.INK, ha="right", va="bottom")
S.letter(A, "a"); S.letter(B, "b", dx_mm=-40)
S.save(fig, STEM)
assert not os.path.exists(STEM + ".json")
json.dump(dict(note="descriptive, post hoc (audit M2)", rows={nm: r for nm, r in rows}), open(STEM + ".json", "w"), indent=1, default=float)
