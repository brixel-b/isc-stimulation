"""Conceptual time series of fault-patch permeability: natural -> stimulation (transient) -> residual (post-seismic) -> long term.
Anchored on HS8 (tight S1 patch) and HS4 (open S3 patch): measured pre/post pulse-test k; transient level from cubic law with
elastic (Sneddon) opening during sustained injection (theory_sneddon.csv), k = b^3/(12 h) with h = 6 m (as in refit_pulse_tests)."""
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
INK, INK2 = "#222222", "#6b6b6b"
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans", "axes.linewidth": 0.6, "axes.edgecolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.labelcolor": INK})
K = pd.read_csv("data/theory_sneddon.csv", index_col=0); A = pd.read_csv("data/aperture_all_intervals.csv", index_col=0)
H = 6.0
logk = lambda b_um: np.log10((b_um*1e-6)**3/(12*H))
P = {}
for hs, col, lab in (("HS8", "#1f5fc9", "tight patch (HS8, S1.0)"), ("HS4", "#d98c1f", "open patch (HS4, S3.1)")):
    iv = K.loc[hs, "interval"]; b0 = A.loc[iv, "b0_um"]; db = A.loc[iv, "db_um"]
    P[hs] = dict(col=col, lab=lab, k0=logk(b0), k1=logk(b0 + db), kinj=logk(b0 + K.loc[hs, "w_C3_a5"]), kpk=logk(b0 + K.loc[hs, "w_peak_a5"]))
    print(hs, {k: round(v, 2) for k, v in P[hs].items() if k.startswith("k")})
# segmented time axis (x units): pre | injection | shut-in | post | long term
SEG = [(0, 1.0, "natural state", "months–years"), (1.0, 2.3, "stimulation", "hours"), (2.3, 3.3, "shut-in", "hours–days"),
       (3.3, 4.4, "residual", "days–weeks"), (4.4, 6.2, "long term", "months–decades")]
fig = plt.figure(figsize=(7.2, 3.9), layout="constrained"); gs = fig.add_gridspec(2, 1, height_ratios=[4.2, 1.0], hspace=0.02)
ax = fig.add_subplot(gs[0]); sx = fig.add_subplot(gs[1], sharex=ax)
for x0, x1, name, tsc in SEG:
    for a in (ax, sx): a.axvline(x1, c="0.85", lw=0.6, zorder=0)
    ax.text((x0 + x1)/2, -10.15, name, ha="center", va="bottom", fontsize=7, color=INK, fontweight="bold")
    ax.text((x0 + x1)/2, -10.45, tsc, ha="center", va="bottom", fontsize=6, color=INK2)
ax.axvspan(1.0, 2.3, color="#f3f6fb", lw=0, zorder=0)
rng = np.random.default_rng(3)
for hs, p in P.items():
    xs, ys = [], []
    # pre: natural, small fluctuation
    x = np.linspace(0, 1.0, 60); xs += list(x); ys += list(p["k0"] + 0.04*np.sin(9*x + (hs == "HS4")))
    # injection: breakdown spike (tight S1 only), then sustained plateau capped by lift-off
    x = np.linspace(1.0, 2.3, 200); y = np.full_like(x, p["kinj"])
    ramp = 1/(1 + np.exp(-(x - 1.18)/0.025)); y = p["k0"] + (p["kinj"] - p["k0"])*ramp
    if hs == "HS8": y += (p["kpk"] - p["kinj"])*np.exp(-((x - 1.32)/0.05)**2)*ramp
    else: y += 0.6*(p["kpk"] - p["kinj"])*np.exp(-((x - 1.32)/0.05)**2)*ramp
    y += 0.05*np.sin(40*x)*ramp; xs += list(x); ys += list(y)
    # shut-in: fast closure, most opening recovered, decays to residual
    x = np.linspace(2.3, 3.3, 120); y = p["k1"] + (p["kinj"] - p["k1"])*np.exp(-(x - 2.3)/0.12); xs += list(x); ys += list(y)
    # residual (measured weeks later)
    x = np.linspace(3.3, 4.4, 40); xs += list(x); ys += list(np.full_like(x, p["k1"]))
    ax.plot(xs, ys, c=p["col"], lw=1.6, label=p["lab"], zorder=3)
    # long term scenarios
    x = np.linspace(4.4, 6.2, 80)
    ax.plot(x, np.full_like(x, p["k1"]), c=p["col"], lw=1.1, ls=(0, (4, 2)), zorder=2)
    ax.plot(x, p["k1"] - (p["k1"] - p["k0"])*0.75*(1 - np.exp(-(x - 4.4)/0.8)), c=p["col"], lw=1.1, ls=(0, (1, 1.5)), zorder=2)
    # measured points
    ax.scatter([0.75], [p["k0"]], s=34, c="white", edgecolor=p["col"], lw=1.4, zorder=5)
    ax.scatter([3.95], [p["k1"]], s=34, c=p["col"], edgecolor="white", lw=0.6, zorder=5)
# annotations
pk, p4 = P["HS8"], P["HS4"]
ax.annotate("", xy=(0.75, pk["k1"]), xytext=(0.75, pk["k0"]), arrowprops=dict(arrowstyle="-", color="0.75", lw=0.6, ls=":"))
ax.text(0.05, pk["k0"] - 0.45, "pre-stimulation tests", fontsize=6, color=INK2)
ax.text(3.35, pk["k1"] - 0.55, "post-stimulation tests\n(~4 weeks later)", fontsize=6, color=INK2)
ax.text(1.5, -12.05, "lift-off caps net pressure:\ntransient k converges", fontsize=6, color=INK, ha="left")
ax.text(1.38, -11.0, "breakdown (S1)", fontsize=6, color=INK2, ha="left")
ax.text(2.45, -12.65, "most opening recovered\n(reversible strain ≈ 80–99%)", fontsize=6, color=INK, ha="left")
ax.annotate("", xy=(3.85, p4["k1"] + 0.05), xytext=(3.85, pk["k1"] - 0.05), arrowprops=dict(arrowstyle="<->", color=INK2, lw=0.7))
ax.text(3.88, (p4["k1"] + pk["k1"])/2, "residual range\nnarrowed:\nconvergence", fontsize=6, color=INK, va="center")
ax.annotate("", xy=(0.92, p4["k0"] - 0.05), xytext=(0.92, pk["k0"] + 0.05), arrowprops=dict(arrowstyle="<->", color=INK2, lw=0.7))
ax.text(0.52, (p4["k0"] + pk["k0"])/2 + 0.6, "natural\nrange", fontsize=6, color=INK, ha="center", va="center")
ax.text(4.5, pk["k1"] + 0.18, "persistent", fontsize=6, color=INK2); ax.text(5.35, pk["k1"] - 1.25, "healing / sealing\n(not measured)", fontsize=6, color=INK2)
ax.text(5.3, -12.5, "?", fontsize=18, color="0.75", ha="center", va="center")
ax.set_ylabel(r"log permeability (m$^2$)"); ax.set_ylim(-17.6, -10.0); ax.set_xlim(0, 6.2)
ax.legend(loc="lower right", fontsize=6.3, frameon=True, fancybox=False, edgecolor="0.8", bbox_to_anchor=(1.0, 0.0))
for sp in ("top", "right"): ax.spines[sp].set_visible(False)
ax.tick_params(axis="x", which="both", bottom=False, labelbottom=False)
# seismicity strip
xe = np.concatenate([rng.uniform(1.15, 2.3, 260), 2.3 + rng.exponential(0.07, 40)])
sx.hist(xe, bins=np.linspace(0, 6.2, 125), color="#7b5ea7", edgecolor="none")
sx.set_yticks([]); sx.set_ylabel("seismicity\nrate", fontsize=6.5)
sx.text(3.35, 0.55, "seismicity stops; permeability change persists", transform=sx.get_xaxis_transform(), fontsize=6.3, color=INK)
sx.set_xticks([]); sx.set_xlabel("time (segmented, not to scale)", fontsize=7)
for sp in ("top", "right"): sx.spines[sp].set_visible(False)
fig.savefig("figS_concept_transient_k.png", dpi=300, bbox_inches="tight"); fig.savefig("figS_concept_transient_k.pdf", bbox_inches="tight")
