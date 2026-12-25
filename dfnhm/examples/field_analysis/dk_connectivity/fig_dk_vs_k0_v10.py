"""Check figure (v10, 25 Dec 2026). v10: panel-c y range extended to 4.6 so the statistics clear PRP2-2. v9: INJ2-2 / PRP3-1 labels apart, panel-c statistics on a white box above the PRP2-2 bar. v8: S1.1/S1.3 labels apart in a, panel-c labels de-cluttered and statistics at the top left. v7: label offsets redone for the refit positions (v6 kept v4 offsets: labels overlapped or sat next
to the wrong marker), panel-c statistics moved to the lower left (overlapped PRP2-2). v6: bars combine the half-ranges in quadrature, exactly as fig_dk_drivers_v7 (v5 summed them). v5 (Bernard 25 Dec): changes from the adopted equal-compliance pulse refit (out/pr/intervals.csv,
dlogT_refit; Δlog k = Δlog T) instead of the original fits; log k0 stays the original pre-stimulation fit (the refit gives no absolute T),
log k1 = log k0 + Δlog k; bars on Δ = combined half-range of log tau over pre and post tests (as fig_dk_drivers_v7); panel c from
out/dk_connectivity_refit; the shared-error bias line is dropped (k0 and Δ now come from different fits); wording "responding before
stimulation" instead of coupling; PNG only. v4 (16 Dec 2026): content of v3 in the aesthetic of Bernard's reference figure (16 Dec 12:22): bold panel letters outside
the axes instead of titles, full grey box, grey tick labels, stimulated intervals as blue markers named by fault patch (circle S1, diamond S3,
black edge), intervals not injected as light grey dots (unlabelled in a, b), shared legend in three columns below.
a: log k1 vs log k0 with 1:1; b: delta log k vs log k0; c: signed delta log k vs pre-stimulation coupling share, unstimulated only (as
fig_dk_drivers_v5 c). DESCRIPTIVE, post hoc. Data: data/aperture_all_intervals.csv, out/dk_connectivity/result.json (tag dkconn-results-20261215).
Stimulated interval -> fault patch: INJ1-1 S1.2 (HS2), INJ1-2 S1.1 (HS3), INJ1-3 S3.2 (HS5), INJ1-4 S3.1 (HS4), INJ1-5 S1.0 (HS8), INJ2-1 S1.3 (HS1).
usage: python3 field_analysis/dk_connectivity/fig_dk_vs_k0_v4.py <out stem>"""
import os, sys, json, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D as L
from scipy.stats import spearmanr
EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); OUT = sys.argv[1]
assert not os.path.exists(OUT + ".png"), OUT + ".png"
INK, TK, BX = "#222222", "#555555", "#666666"; BLUE, GREY, LGREY = "#2b7bba", "#a8a8a8", "#c8c8c8"
plt.rcParams.update({"font.size": 7.5, "font.family": "DejaVu Sans", "axes.linewidth": 0.8, "axes.edgecolor": BX, "axes.labelcolor": INK,
                     "xtick.color": TK, "ytick.color": TK, "xtick.labelcolor": TK, "ytick.labelcolor": TK, "xtick.major.width": 0.7, "ytick.major.width": 0.7,
                     "xtick.major.size": 3, "ytick.major.size": 3, "mathtext.default": "it"})
D = pd.read_csv(os.path.join(EX, "..", "..", "data", "aperture_all_intervals.csv"), index_col=0)
RJ = json.load(open(os.path.join(EX, "out", "dk_connectivity_refit", "result.json"))); TT = pd.DataFrame(RJ["table"]).set_index("interval")
PR = pd.read_csv(os.path.join(EX, "out", "pr", "intervals.csv")).set_index("interval"); PR = PR[PR.dlogT_refit.notna()]
D = D.loc[D.index.intersection(PR.index)].copy(); D["dlogk"] = PR.loc[D.index, "dlogT_refit"]; D["logk1"] = D.logk0 + D.dlogk
D["se_d"] = np.sqrt((PR.loc[D.index, "pre_logtau_rng"].fillna(0) / 2) ** 2 + (PR.loc[D.index, "post_logtau_rng"].fillna(0) / 2) ** 2); D["se1"] = D.se_d
N_ALL, N_S, N_U = len(D), int(D.stimulated.sum()), int((~D.stimulated).sum())
PATCH = {"inj1p1": "S1.2", "inj1p2": "S1.1", "inj1p3": "S3.2", "inj1p4": "S3.1", "inj1p5": "S1.0", "inj2p1": "S1.3"}
S, U = D[D.stimulated], D[~D.stimulated]
nm = lambda k: k[:-2].upper() + "-" + k[-1]
# statistics (as v3)
ra, rs, ru = spearmanr(D.dlogk, D.logk0), spearmanr(S.dlogk, S.logk0), spearmanr(U.dlogk, U.logk0)
FW, FH = 180.0, 80.0; fig = plt.figure(figsize=(FW/25.4, FH/25.4))
axs = [fig.add_axes([x/FW, 24/FH, 44/FW, 44/FH]) for x in (13, 71, 129)]
for a_ in axs[1:]: a_.set_box_aspect(1)
def stim(ax, x, y, xe, ye, off):
    for k, r in S.iterrows():
        ax.plot([r[x] - r[xe], r[x] + r[xe]], [r[y]]*2, c=BLUE, lw=0.8, zorder=3); ax.plot([r[x]]*2, [r[y] - r[ye], r[y] + r[ye]], c=BLUE, lw=0.8, zorder=3)
        ax.plot(r[x], r[y], ls="", marker="o" if PATCH[k].startswith("S1") else "D", ms=6 if PATCH[k].startswith("S1") else 5.4, mfc=BLUE, mec="black", mew=0.6, zorder=5)
        dx, dy, ha = off[k]; ax.annotate(PATCH[k], (r[x], r[y]), xytext=(dx, dy), textcoords="offset points", fontsize=6.5, color=INK, ha=ha, va="center", zorder=6)
def other(ax, x, y):
    ax.scatter(U[x], U[y], s=12, c=LGREY, lw=0, zorder=2)
def letter(ax, t): ax.text(-0.26, 1.03, t, transform=ax.transAxes, fontsize=11, fontweight="bold", color="black", ha="left", va="bottom")
# a
ax = axs[0]; LIM = (-18.3, -12.0); ax.plot(LIM, LIM, c=GREY, lw=0.9, zorder=1); ax.text(-17.55, -17.05, "1:1", rotation=45, fontsize=6.5, color=TK, ha="center", va="center")
other(ax, "logk0", "logk1")
stim(ax, "logk0", "logk1", "se0", "se1", {"inj1p5": (0, 9, "center"), "inj1p2": (8, 7, "left"), "inj2p1": (8, -9, "left"), "inj1p3": (6, -8, "left"),
                                         "inj1p1": (-7, 5, "right"), "inj1p4": (7, -6, "left")})
ax.set_xlim(*LIM); ax.set_ylim(*LIM); ax.set_aspect("equal", adjustable="box"); ax.set_xticks([-18, -16, -14, -12]); ax.set_yticks([-18, -16, -14, -12])
ax.set_xlabel("pre-stimulation log $k_0$ (m²)"); ax.set_ylabel("post-stimulation log $k_1$ (m²)"); letter(ax, "a")
# b
ax = axs[1]; ax.axhline(0, c=GREY, lw=0.7, zorder=1); other(ax, "logk0", "dlogk")
stim(ax, "logk0", "dlogk", "se0", "se_d", {"inj1p5": (6, 4, "left"), "inj1p2": (7, -4, "left"), "inj2p1": (7, 4, "left"), "inj1p3": (0, -11, "center"),
                                          "inj1p1": (7, 6, "left"), "inj1p4": (7, 6, "left")})
ax.set_xlim(-18.3, -12.5); ax.set_ylim(-1.6, 3.9); ax.set_xticks([-18, -16, -14])
ax.set_xlabel("pre-stimulation log $k_0$ (m²)"); ax.set_ylabel("log($k_1/k_0$)"); letter(ax, "b")
ax.text(0.03, 0.03, f"stimulated ({N_S}): ρ = {rs[0]:.2f} (p {rs[1]:.3f})", transform=ax.transAxes, ha="left", va="bottom", fontsize=6.3, color=BLUE)
ax.text(0.97, 0.97, f"not injected ({N_U}): ρ = {ru[0]:.2f} (p {ru[1]:.2f})\nall ({N_ALL}): ρ = {ra[0]:.2f} (p {ra[1]:.2f})",
        transform=ax.transAxes, ha="right", va="top", fontsize=6.3, color=TK)
# c
ax = axs[2]; ax.axhline(0, c=GREY, lw=0.7, zorder=1); UU = TT[~TT.stim]
OFF = {"inj2p2": (-5, 8, "right"), "prp3p1": (-5, -11, "right"), "inj2p3": (0, 9, "center"), "prp1p2": (5, -7, "left"), "prp1p3": (5, 5, "left"), "prp1p1": (-5, -6, "right"), "prp3p2": (0, 9, "center")}
for k, r in UU.iterrows():
    se = D.loc[k, "se_d"]; ax.plot([r.C]*2, [r.dlogk - se, r.dlogk + se], c=GREY, lw=0.8, zorder=2)
    ax.plot(r.C, r.dlogk, ls="", marker="o", ms=5, mfc=LGREY, mec=TK, mew=0.5, zorder=4)
    dx, dy, ha = OFF.get(k, (5, 0, "left")); ax.annotate(f"{nm(k)} ({int(r.nC)})", (r.C, r.dlogk), xytext=(dx, dy), textcoords="offset points", fontsize=6, color=TK, ha=ha, va="center")
ax.set_xlim(-0.04, 0.64); ax.set_ylim(-1.6, 4.6); ax.set_xticks([0, 0.2, 0.4, 0.6])
ax.set_xlabel("share of pairs with stimulated intervals\nresponding before stimulation"); ax.set_ylabel("log($k_1/k_0$)"); letter(ax, "c")
pr_ = RJ["primary"]
ax.text(0.03, 0.97, f"signed: ρ = {spearmanr(UU.dlogk, UU.C)[0]:.2f} (n = {len(UU)})\nsize, pre-registered:\nρ = {pr_['rho_C']:.2f}, p = {pr_['p_exact']:.2f}",
        transform=ax.transAxes, ha="left", va="top", fontsize=6.5, color=TK, bbox=dict(fc="white", ec="none", alpha=0.9, pad=0.3), zorder=10)
fig.legend(handles=[L([], [], ls="", marker="o", ms=6, mfc=BLUE, mec="black", mew=0.6, label="stimulated S1 fault patches"),
                    L([], [], ls="", marker="D", ms=5.4, mfc=BLUE, mec="black", mew=0.6, label="stimulated S3 fault patches"),
                    L([], [], ls="", marker="o", ms=3.5, mfc=LGREY, mec="none", label=f"intervals not injected (a, b; n = {N_U})"),
                    L([], [], ls="", marker="o", ms=5, mfc=LGREY, mec=TK, mew=0.5, label="c: not injected, (n) = pairs behind share"),
                    L([], [], c=GREY, lw=0.9, label="1:1 (a), no change (b, c)"), L([], [], c=BLUE, lw=0.8, label="range over tests (Δ); ±1 s.e. (k0)")],
           loc="lower center", ncol=3, fontsize=7, frameon=False, bbox_to_anchor=(0.5, 0.0), handletextpad=0.5, columnspacing=2.0)
fig.savefig(OUT + ".png", dpi=300); print("saved", OUT, dict(all=ra, stim=rs, unstim=ru))
