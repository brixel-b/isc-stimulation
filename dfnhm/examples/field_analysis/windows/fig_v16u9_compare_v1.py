"""fig_v16u9_compare_v1 (30 Dec 2026; DESCRIPTIVE first look): fit to the field of the pairs with inj2p4 as source or observer,
v16u8 against v16u9 (v16u8 + the inj2p4 S3.1-S3.2 linking fracture), per network, from out/compare_v16u9_v1/pairs.csv.
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B fig_v16u9_compare_v1.py -> figures_out/paper/fig_v16u9_compare_v1.png"""
import os, sys, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
sys.path.insert(0, os.path.join(EX, "field_analysis"))
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import isc_style as ST
P = pd.read_csv(os.path.join(EX, "out", "compare_v16u9_v1", "pairs.csv"), encoding="utf-8"); P = P[P.inj2p4]
def per_net(st, c8, c9, how):
    g = P[P.state == st].groupby("seed"); return pd.DataFrame({"a": getattr(g[c8], how)(), "b": getattr(g[c9], how)()})
PAN = [("a", per_net("pre", "agree8", "agree9", "mean") * 100, "response agreement with field (%)", "pre-stimulation", True),
       ("b", per_net("pre", "onset_misfit8", "onset_misfit9", "median"), "onset misfit |Δlog t| (median)", "pre-stimulation", False),
       ("c", per_net("pre", "logS_misfit8", "logS_misfit9", "median"), "log S misfit (median)", "pre-stimulation", False),
       ("d", per_net("GK9o2m", "onset_misfit8", "onset_misfit9", "median"), "onset misfit |Δlog t| (median)", "after stimulation (GK9o2m)", False)]
for lt, T, yl, st, hi in PAN: print(lt, st, yl, "median v16u8 %.3f v16u9 %.3f" % (T.a.median(), T.b.median()), "n networks", int(T.a.notna().sum()), int(T.b.notna().sum()))

# Shows: inj2p4 pairs, v16u8 vs v16u9 per network (paired dots): field response agreement, onset and log S misfit before, onset misfit after stimulation. Network 231 gains its inj2p4 responses.
# Methods:
# 1. Pairs with inj2p4 as source or observer in the 9 field-like networks; model features from out/scen_gk9_v28 (v16u8) and out/scen_gk9_v29_link (v16u9), same calibration.
# 2. Agreement = share of pairs whose model response (yes/no) matches the field class (out/windows/pairs.csv), per network.
# 3. Onset misfit = |log10 model onset - log10 field onset| for pairs responding in both; log S misfit = |model - field| windowed log S where both are fitted; median per network.
# 4. Lines join the same network in the two model versions; black diamonds are medians over networks; an open marker means no value in v16u8 (network 231: no inj2p4 responses before stimulation).
ST.apply(); fig = ST.figure(183, 62)
for i, (lt, T, yl, st, hi) in enumerate(PAN):
    ax = ST.axes(fig, 13 + i * 45, 13, 31, 40)
    for sd, r in T.iterrows():
        col = ST.POST if sd == 231 else "#9a9a9a"
        if np.isfinite(r.a) and np.isfinite(r.b): ax.plot([0, 1], [r.a, r.b], color=col, lw=0.7, marker="o", ms=2.6, mec="white", mew=0.3, zorder=2)
        elif np.isfinite(r.b): ax.plot([1], [r.b], ls="none", marker="o", ms=3, mfc="white", mec=col, mew=0.8, zorder=3)
    for x, c in ((0, "a"), (1, "b")): ax.plot([x + (0.14 if x else -0.14)], [T[c].median()], marker="D", ms=3.6, color=ST.INK, ls="none", zorder=4)
    ax.set_xticks([0, 1]); ax.set_xticklabels(["v16u8", "v16u9"]); ax.set_xlim(-0.4, 1.4); ax.set_ylabel(yl)
    ax.text(0.5, 1.02, st, transform=ax.transAxes, ha="center", va="bottom", fontsize=6, color=ST.INK2)
    ax.margins(y=0.08); ST.letter(ax, lt, dx_mm=-11)
    if lt == "a":
        r = T.loc[231]; ax.annotate("network 231", xy=(0, r.a), xytext=(0.12, r.a + 6), fontsize=5.6, color=ST.POST, ha="left", va="bottom")
stem = os.path.join(ROOT, "figures_out", "paper", "fig_v16u9_compare_v1")
if os.environ.get("FIG_DEBUG"): print(ST.check(fig)); fig.savefig("/tmp/fig_v16u9_debug.png", dpi=200)
else: ST.save(fig, stem)
plt.close(fig)
