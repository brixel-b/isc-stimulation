"""Summary figure: pre vs post-stimulation hydraulic data (v1, 16 Dec 2026). FIELD DATA. Style of fig_spacetime_dk.
a: what happened to each cross-hole pair (FLD3 classes; primary = same-rate sources; NEW from rate-changed sources split into
   'survives rescaling' and 'rate-explainable', XS descriptive); b: pre vs post apparent diffusivity of pairs responding in both
   tests (XS H1); c: change in speed vs change in strength per pair with 95 % intervals (XS); d: source injectivity change in the
   cross-hole tests vs single-hole permeability change (XS-2 descriptive, data/aperture_all_intervals.csv).
Inputs: out/xs (tag xs-results-20261216), out/xs2 (tag xs2-results-20261216). usage: python3 field_analysis/xhole_synthesis/fig_xs_summary_v1.py <out stem>"""
import os, sys, json, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D as L
from matplotlib.patches import Patch
EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); OUT = sys.argv[1]
for e in (".png", ".pdf"): assert not os.path.exists(OUT + e), OUT + e
INK, INK2, SPC = "#222222", "#6b6b6b", "#8a8a8a"; CUP, CDN, CNC = "#b2182b", "#2166ac", "#9a9a9a"
plt.rcParams.update({"font.size": 7, "font.family": "DejaVu Sans", "axes.linewidth": 0.9, "axes.edgecolor": SPC,
                     "xtick.major.width": 0.7, "ytick.major.width": 0.7, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
                     "xtick.color": INK, "ytick.color": INK, "axes.labelcolor": INK})
P = pd.read_csv(os.path.join(EX, "out", "xs", "pairs_xs.csv")); X = json.load(open(os.path.join(EX, "out", "xs", "result.json")))
R2 = pd.read_csv(os.path.join(EX, "out", "xs2", "pairs_xs2.csv")); DK = pd.read_csv(os.path.join(EX, "..", "..", "data", "aperture_all_intervals.csv"), index_col=0)
nm = lambda k: k[:-2].upper() + "-" + k[-1]
FW, FH = 180.0, 140.0; fig = plt.figure(figsize=(FW/25.4, FH/25.4))
ax_a = fig.add_axes([40/FW, 84/FH, 52/FW, 46/FH]); ax_b = fig.add_axes([118/FW, 84/FH, 46/FW, 46/FH])
ax_c = fig.add_axes([22/FW, 18/FH, 70/FW, 48/FH]); ax_d = fig.add_axes([118/FW, 18/FH, 46/FW, 48/FH])
def style(ax, t, box=False):
    if not box:
        for s in ("top", "right"): ax.spines[s].set_visible(False)
    ax.set_title(t, loc="left", fontsize=7, fontweight="bold", color=INK, pad=6)
# a. transitions
cats = [("both", "responds before and after"), ("gained", "new after stimulation"), ("lost", "lost after stimulation"), ("neither", "no response either time"), ("not determinable", "not determinable")]
resc = {d["pair"]: d["survives"] for d in X["descriptive"]["rescaling_rate_changed_new"]}
ax = ax_a
for i, (c, lab) in enumerate(cats):
    npri = int(((P.class_3 == c) & P.prim).sum()); nrc = int(((P.class_3 == c) & ~P.prim).sum()); y = len(cats) - 1 - i
    ax.barh(y, npri, color="#4d4d4d", height=0.62, edgecolor="white", lw=0.6)
    if c == "gained":
        ns = sum(resc.values()); nx = nrc - ns
        ax.barh(y, ns, left=npri, color="#b0b0b0", height=0.62, edgecolor="white", lw=0.6)
        ax.barh(y, nx, left=npri + ns, color="white", height=0.62, edgecolor="#9a9a9a", lw=0.6, hatch="////")
    else: ax.barh(y, nrc, left=npri, color="#b0b0b0", height=0.62, edgecolor="white", lw=0.6)
    ax.text(npri + nrc + 1.5, y, f"{npri} + {nrc}" + ("   primary: 12 new vs 2 lost, p = 0.013" if c == "gained" else ""), va="center", fontsize=6, color=INK)
    ax.text(-1.5, y, lab, va="center", ha="right", fontsize=6.3, color=INK)
ax.set_yticks([]); ax.set_xlim(0, 100); ax.spines["left"].set_visible(False); ax.set_xlabel("number of source–observer pairs")
style(ax, "a. Cross-hole pairs, before → after")
ax.legend(handles=[Patch(fc="#4d4d4d", ec="white", label="same-rate sources (primary, 9 sources)"), Patch(fc="#b0b0b0", ec="white", label="re-tested at 4–17× the rate (3 sources)"),
                   Patch(fc="white", ec="#9a9a9a", hatch="////", label="new only because of the higher rate (6)")],
          loc="center left", fontsize=5.6, frameon=False, handlelength=1.4, borderaxespad=0.0, bbox_to_anchor=(0.15, 0.5), ncol=1)
# b. pre vs post diffusivity
ax = ax_b; B = P[P.class_3 == "both"].dropna(subset=["logD_pre", "logD_post"]); lim = (-4.2, 0.2)
ax.plot(lim, lim, c=SPC, lw=0.8, ls=(0, (3, 2)), zorder=1); ax.text(-0.3, -0.75, "1:1", fontsize=6, color=INK2, rotation=45, ha="center")
for pr, mk in ((True, dict(c="#4d4d4d", edgecolor="white", lw=0.4)), (False, dict(facecolor="none", edgecolor="#7a7a7a", lw=0.8))):
    q = B[B.prim == pr]; ax.scatter(q.logD_pre, q.logD_post, s=16, zorder=3, **mk)
ax.set_xlim(*lim); ax.set_ylim(*lim); ax.set_aspect("equal", adjustable="box"); ax.set_xticks([-4, -3, -2, -1, 0]); ax.set_yticks([-4, -3, -2, -1, 0])
ax.set_xlabel("log D$_a$ before (m²/s)"); ax.set_ylabel("log D$_a$ after (m²/s)"); style(ax, "b. Speed of each connection")
h1, h2 = X["H1"], X["H2"]
ax.text(0.03, 0.97, f"order kept: τ = {h1['tau']:.2f} (p < 0.001)\nfaster: median ×{h2['median_ratio']:.2f}\n[{h2['ratio_CI'][0]:.2f}–{h2['ratio_CI'][1]:.2f}]", transform=ax.transAxes, ha="left", va="top", fontsize=6, color=INK)
ax.legend(handles=[L([], [], ls="", marker="o", ms=4, mfc="#4d4d4d", mec="white", label="same rate"), L([], [], ls="", marker="o", ms=4, mfc="none", mec="#7a7a7a", label="higher rate")],
          loc="lower right", fontsize=5.6, frameon=False, handletextpad=0.2, borderaxespad=0.2)
# c. speed vs strength
ax = ax_c; Q = P[P.class_3 == "both"].dropna(subset=["dlog_D", "dlog_s"])
ax.axhline(0, c=SPC, lw=0.6, zorder=1); ax.axvline(0, c=SPC, lw=0.6, zorder=1)
col = {"FASTER": CUP, "SLOWER": CDN, "UNCHANGED": CNC, "ND": CNC}
for r in Q.itertuples():
    c = col.get(r.speed, CNC)
    ax.plot([r.dlog_D_lo, r.dlog_D_hi], [r.dlog_s]*2, c=c, lw=0.5, alpha=0.35, zorder=2); ax.plot([r.dlog_D]*2, [r.dlog_s_lo, r.dlog_s_hi], c=c, lw=0.5, alpha=0.35, zorder=2)
    ax.scatter(r.dlog_D, r.dlog_s, s=16, zorder=4, **(dict(c=c, edgecolor="white", lw=0.4) if r.prim else dict(facecolor="none", edgecolor=c, lw=0.8)))
ax.set_xlim(-0.6, 1.4); ax.set_ylim(-1.2, 1.5)
tk = [0.5, 1, 2, 5, 10]; ax.set_xticks(np.log10(tk)); ax.set_xticklabels([f"×{t:g}" for t in tk]); ax.set_yticks(np.log10([0.1, 0.3, 1, 3, 10, 30])); ax.set_yticklabels(["×0.1", "×0.3", "×1", "×3", "×10", "×30"])
ax.set_xlabel("change in speed, D$_a$ after / before"); ax.set_ylabel("change in strength,\n(Δp$_{obs}$/Q) after / before"); style(ax, "c. Faster, and mostly weaker")
qp = X["descriptive"]["quadrants_primary"]
fw = qp["WEAKER"]["FASTER"]; fs = qp["STRONGER"]["FASTER"]
ax.text(1.38, -1.15, f"faster & weaker: {fw}", ha="right", va="bottom", fontsize=6, color=INK); ax.text(1.38, 1.45, f"faster & stronger: {fs}", ha="right", va="top", fontsize=6, color=INK)
ax.legend(handles=[L([], [], ls="", marker="o", ms=4, mfc=CUP, mec="white", label="faster"), L([], [], ls="", marker="o", ms=4, mfc=CDN, mec="white", label="slower"),
                   L([], [], ls="", marker="o", ms=4, mfc=CNC, mec="white", label="no clear change"), L([], [], ls="", marker="o", ms=4, mfc="none", mec=INK2, label="open: higher-rate source")],
          loc="upper left", fontsize=5.6, frameon=False, handletextpad=0.2, borderaxespad=0.2)
# d. source injectivity (cross-hole) vs single-hole
ax = ax_d; S = R2.groupby("source").agg(dsrc=("dlog_src_s", "first"), prim=("prim", "first")); S = S[S.index.isin(DK.index)]
S["dk"] = DK.loc[S.index, "dlogk"]; S["inj"] = -S.dsrc; S["stim"] = DK.loc[S.index, "stimulated"].values
ax.plot((-1.6, 2), (-1.6, 2), c=SPC, lw=0.8, ls=(0, (3, 2)), zorder=1); ax.axhline(0, c=SPC, lw=0.5); ax.axvline(0, c=SPC, lw=0.5)
off = {"prp1p2": (5, 6, "left"), "prp1p1": (5, -6, "left"), "prp1p3": (5, -4, "left"), "inj2p5": (5, -4, "left"), "inj1p3": (5, 0, "left"), "inj1p4": (5, -4, "left"), "inj1p1": (-5, 4, "right"), "prp2p2": (5, 0, "left")}
for k, r in S.iterrows():
    c = CUP if r.dk > 0 else CDN
    ax.scatter(r.dk, r.inj, s=22, zorder=4, **(dict(c=c, edgecolor=INK if r.stim else "white", lw=0.8 if r.stim else 0.4) if r.prim else dict(facecolor="none", edgecolor=c, lw=1.0)))
    dx, dy, ha = off.get(k, (5, 0, "left")); ax.annotate(nm(k), (r.dk, r.inj), xytext=(dx, dy), textcoords="offset points", fontsize=5.6, color=INK, ha=ha, va="center")
ax.set_xlim(-1.6, 2.0); ax.set_ylim(-1.0, 2.0); ax.set_xlabel("single-hole Δlog k (pulse tests)"); ax.set_ylabel("cross-hole source injectivity,\nΔlog (Q / Δp$_{src}$)")
style(ax, "d. Source intervals: two tests")
ax.text(0.03, 0.97, "PRP1-2: tighter in pulse tests,\nmore injective in cross-hole test", transform=ax.transAxes, ha="left", va="top", fontsize=5.8, color=INK2)
fig.legend(handles=[L([], [], ls="", marker="o", ms=5, mfc=CUP, mec="white", label="single-hole increase"), L([], [], ls="", marker="o", ms=5, mfc=CDN, mec="white", label="decrease"),
                    L([], [], ls="", marker="o", ms=5, mfc="white", mec=INK, mew=0.8, label="stimulated interval"), L([], [], ls="", marker="o", ms=5, mfc="none", mec=CUP, label="higher-rate source"), L([], [], c=SPC, lw=0.8, ls=(0, (3, 2)), label="1:1")],
           loc="lower right", ncol=5, fontsize=5.6, frameon=False, bbox_to_anchor=(0.99, 0.0), handletextpad=0.3, columnspacing=1.2)
fig.savefig(OUT + ".png", dpi=300); fig.savefig(OUT + ".pdf"); print("saved", OUT)
