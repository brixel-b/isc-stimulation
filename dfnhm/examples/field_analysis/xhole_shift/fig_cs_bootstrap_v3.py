"""CS per-pair results with their bootstrap intervals (descriptive; 22 Dec 2026). Inputs: frozen out/cs/pairs_main.csv (21 Dec run, residual
block bootstrap, 500 draws, percentile 95 %) and out/cs/result.json (mixed model), plus the recut-record point estimates without bootstrap
(audit/inputs_amend1/cs_a1_quick.csv, input amendment 1). a, b: change in log T and log D for the 22 determinable pairs, grouped by source;
bar = bootstrap 95 % interval (frozen run), filled = frozen estimate, open = recut estimate, grey = shape changed; shaded band = mixed-model
estimate and 95 % CI on the 19 usable pairs. c: typical bootstrap interval width against the spread between pairs and the mixed-model CI.
usage (repository root): python3 dfnhm/examples/field_analysis/xhole_shift/fig_cs_bootstrap_v1.py <out stem>"""
import os, sys, json, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..")); import isc_style as S
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D as L
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", "..", "..")); OUT = sys.argv[1]
F = pd.read_csv(f"{ROOT}/out/cs/pairs_main.csv"); F = F[F.determinable.fillna(False).astype(bool)].copy()
Q = pd.read_csv(f"{ROOT}/audit/inputs_amend1/cs_a1_quick.csv").set_index(["source", "obs"])
R = json.load(open(f"{ROOT}/out/cs/result.json"))["main"]
ORD = ["inj2p4", "inj1p4", "inj1p1", "prp1p3"]; F["o"] = F.source.map({s: i for i, s in enumerate(ORD)}); F = F.sort_values(["o", "obs"]).reset_index(drop=True)
nm = lambda k: k[:-2].upper() + "-" + k[-1]; m_ = lambda s: s.replace("-", "−")
S.apply(); W, H = 180, 92; fig = S.figure(W, H)
axT = S.axes(fig, 25, 26, 56, 56); axD = S.axes(fig, 88, 26, 58, 56); axC = S.axes(fig, 160, 26, 17, 56)
y = np.arange(len(F))[::-1]; SRC = {"inj2p4": "#2a6fdb", "inj1p4": S.HSC["HS4"], "inj1p1": S.HSC["HS2"], "prp1p3": "#555555"}
for ax, k, ttl in ((axT, "dlogT", "Δlog T"), (axD, "dlogD", "Δlog D")):
    e = R[k.replace("dlog", "")]["lmm"]; ax.axvspan(e["ci"][0], e["ci"][1], color="#e6e6e6", zorder=0); ax.axvline(e["est"], color=S.INK2, lw=0.8, zorder=1)
    ax.axvline(0, color="#bbbbbb", lw=0.6, zorder=1)
    for yi, r in zip(y, F.itertuples()):
        c = SRC[r.source] if r.shape != "CHANGED" else "#9a9a9a"; v = getattr(r, k); lo, hi = getattr(r, k + "_lo"), getattr(r, k + "_hi")
        ax.plot([lo, hi], [yi, yi], color=c, lw=2.2, solid_capstyle="butt", alpha=0.55, zorder=2)
        ax.plot(v, yi, "o", ms=3.6, mfc=c, mec="white", mew=0.4, zorder=4)
        q = Q.loc[(r.source, r.obs), k]
        if abs(q - v) > 1e-9: ax.plot(q, yi, "o", ms=5.2, mfc="none", mec=c, mew=0.8, zorder=3)
    ax.set_ylim(-0.8, len(F) + 0.5); ax.set_xlabel(f"{ttl} after − before (log₁₀)"); ax.set_title(ttl, fontsize=7, loc="left", pad=3, color=S.INK, x=0.07)
    ax.text(e["est"] + 0.012 * (1 if k == "dlogT" else 3), len(F) - 0.15, m_(f"model {e['est']:+.2f}"), ha="left", va="bottom", fontsize=5.6, color=S.INK2)
axT.set_yticks(y); axT.set_yticklabels([f"{nm(r.source)} → {nm(r.obs)}" for r in F.itertuples()], fontsize=5.6); axD.set_yticks(y); axD.set_yticklabels([])
axT.set_xlim(-0.05, 0.7); axD.set_xlim(-0.65, 1.4)
# c: widths
wT = (F.dlogT_hi - F.dlogT_lo).median(); wD = (F.dlogD_hi - F.dlogD_lo).median(); U = F[F["shape"] != "CHANGED"]
sT = 2 * 1.96 * U.dlogT.std(); sD = 2 * 1.96 * U.dlogD.std(); cT = np.diff(R["T"]["lmm"]["ci"])[0]; cD = np.diff(R["D"]["lmm"]["ci"])[0]
lab = ["pair\nbootstrap", "between\npairs", "mixed\nmodel"]; xs = np.arange(3)
axC.bar(xs - 0.2, [wT, sT, cT], 0.38, color="#7f7f7f", label="T"); axC.bar(xs + 0.2, [wD, sD, cD], 0.38, color="#c9c9c9", label="D")
axC.set_xticks(xs); axC.set_xticklabels(lab, fontsize=5.2, rotation=90); axC.set_ylabel("width of 95 % range (log₁₀)"); axC.set_ylim(0, 1.5)
axC.legend(fontsize=5.6, loc="upper left", handlelength=1); axC.set_title("spread", fontsize=7, loc="left", pad=3, color=S.INK)
h = [L([], [], color="#666666", lw=2.2, alpha=0.55, label="bootstrap 95 % (21 Dec run)"), L([], [], ls="", marker="o", ms=3.6, mfc="#666666", mec="white", label="estimate (21 Dec)"),
     L([], [], ls="", marker="o", ms=5.2, mfc="none", mec="#666666", label="recut records (no bootstrap)"), plt.Rectangle((0, 0), 1, 1, color="#e6e6e6", label="mixed model, 19 usable pairs"),
     L([], [], ls="", marker="o", ms=3.6, mfc="#9a9a9a", mec="white", label="shape changed (not in model)")]
fig.legend(handles=h, loc="lower left", ncol=3, fontsize=5.8, bbox_to_anchor=(4 / W, 0.005), columnspacing=1.2, handlelength=1.6)
for s, c in SRC.items(): pass
S.letter(axT, "a", dx_mm=-1); S.letter(axD, "b", dx_mm=-1); S.letter(axC, "c", dx_mm=-12)
S.save(fig, OUT)
print(dict(boot_median_width_T=round(wT, 3), boot_median_width_D=round(wD, 3), between_pairs_T=round(sT, 3), between_pairs_D=round(sD, 3), lmm_ci_T=round(cT, 3), lmm_ci_D=round(cD, 3)))
