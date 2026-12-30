"""fig_critpath_prepost_v1 (30 Dec 2026, DESCRIPTIVE; plan "Flow paths, critical paths, seismicity and step-by-step states on the v16u9
reference", approved 13:10): critical-path metrics before (pre') and after (GK9o2m) stimulation, v16u9 reference, all field pairs of
out/windows/pairs.csv in the 9 field-like networks (out/critpath_prepost_v1/pairs.csv; tie-robust widest-path tree as critbond_tr_v2).
(a) bottleneck log T of the widest path before against after, one point per pair and network, key sources highlighted;
(b) fate of the pre-stimulation critical bond per source (OPENED in place / BY-PASSED / UNCHANGED / CONNECTED AFTER);
(c) where the critical bond sits before and after (fault core, damage zone, long or short background fracture);
(d) per source, median change of the bottleneck and share of after-paths that use a K9o2 bridge.
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B fig_critpath_prepost_v1.py -> figures_out/paper/fig_critpath_prepost_v1.png"""
import os, sys, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
sys.path[:0] = [os.path.join(EX, "field_analysis")]; import isc_style as ST
P = pd.read_csv(os.path.join(EX, "out", "critpath_prepost_v1", "pairs.csv"), encoding="utf-8")
KEY = {"inj1p1": "#e66101", "inj1p4": "#2e8b3a", "inj2p4": "#0072B2", "inj1p2": "#CC79A7", "prp1p1": "#7b3294"}
lab = lambda s: s.upper()[:-2] + "-" + s[-1]
ST.apply(); INK = ST.INK
fig = ST.figure(183, 172)
# (a)
ax = ST.axes(fig, 16, 96, 58, 58); B = P[P.pre_connected & P.post_connected]
o = B[~B.source.isin(KEY)]; ax.plot(o.pre_bottleneck_logT, o.post_bottleneck_logT, "o", ms=2.2, mfc="#bdbdbd", mec="none", zorder=1, label="other sources")
for s, c in KEY.items():
    q = B[B.source == s]; ax.plot(q.pre_bottleneck_logT, q.post_bottleneck_logT, "o", ms=2.8, mfc=c, mec="white", mew=0.3, zorder=3, label=lab(s))
lo, hi = np.floor(min(B.pre_bottleneck_logT.min(), B.post_bottleneck_logT.min())) - 0.2, np.ceil(max(B.pre_bottleneck_logT.max(), B.post_bottleneck_logT.max())) + 0.2
ax.plot([lo, hi], [lo, hi], color="#666666", lw=0.7, zorder=2); ax.set_xlim(lo, hi); ax.set_ylim(lo, hi); ax.set_aspect("equal")
ax.set_xlabel("bottleneck log₁₀ T before (m² s⁻¹)"); ax.set_ylabel("bottleneck log₁₀ T after")
ax.legend(loc="upper left", fontsize=5.6, handletextpad=0.2, borderaxespad=0.2, labelspacing=0.25); ST.letter(ax, "a")
ax.set_title(f"widest-path bottleneck, {len(B)} pair × network cases", fontsize=6.5, loc="left")
# (b)
srcs = sorted(P.source.unique(), key=lambda s: (s not in KEY, s)); FC = [("OPENED", "#d95f02"), ("BY-PASSED", "#1b9e77"), ("UNCHANGED", "#bdbdbd"), ("CONNECTED AFTER", "#7570b3")]
ax = ST.axes(fig, 104, 96, 74, 58); y = np.arange(len(srcs)); left = np.zeros(len(srcs))
for f, c in FC:
    v = np.array([(P[P.source == s].fate == f).mean() for s in srcs]); ax.barh(y, v, left=left, color=c, height=0.7, label=f.lower(), edgecolor="white", lw=0.3); left += v
ax.set_yticks(y); ax.set_yticklabels([lab(s) for s in srcs]); ax.invert_yaxis(); ax.set_xlim(0, 1); ax.set_xlabel("share of pairs × networks")
for t, s in zip(ax.get_yticklabels(), srcs): t.set_color(KEY.get(s, INK)); t.set_fontweight("bold" if s in KEY else "normal")
ax.legend(loc="upper center", bbox_to_anchor=(0.45, 1.16), ncol=2, fontsize=5.6, handlelength=1.0, columnspacing=0.8); ST.letter(ax, "b", dx_mm=-15)
# (c)
TY = [("core", "#2b2b2b"), ("damage", "#8c6d31"), ("background-long", "#6baed6"), ("background-short", "#c6dbef")]
ax = ST.axes(fig, 16, 16, 58, 36); C = P[P.pre_connected & P.post_connected]
for i, st in enumerate(("pre", "post")):
    left = 0
    for t, c in TY:
        v = (C[f"{st}_crit_type"] == t).mean(); ax.barh(i, v, left=left, color=c, height=0.6, edgecolor="white", lw=0.3, label=t if i == 0 else None)
        if v > 0.06: ax.text(left + v / 2, i, f"{v:.2f}", ha="center", va="center", fontsize=5.6, color="white" if t in ("core", "damage") else INK)
        left += v
ax.set_yticks([0, 1]); ax.set_yticklabels(["before", "after"]); ax.invert_yaxis(); ax.set_xlim(0, 1); ax.set_xlabel("share of critical bonds")
ax.legend(loc="upper center", bbox_to_anchor=(0.5, 1.42), ncol=2, fontsize=5.6, handlelength=1.0); ST.letter(ax, "c")
# (d)
ax = ST.axes(fig, 104, 16, 60, 60); G = P[P.pre_connected & P.post_connected].groupby("source")
md = np.array([G.get_group(s).d_bottleneck.median() for s in srcs]); q1 = np.array([G.get_group(s).d_bottleneck.quantile(0.25) for s in srcs]); q3 = np.array([G.get_group(s).d_bottleneck.quantile(0.75) for s in srcs])
cols = [KEY.get(s, "#888888") for s in srcs]
ax.hlines(y, q1, q3, color=cols, lw=1.8); ax.plot(md, y, "o", ms=3.5, mfc="white", mec=INK, mew=0.7, zorder=3); ax.axvline(0, color="#888888", lw=0.6)
ax.set_yticks(y); ax.set_yticklabels([lab(s) for s in srcs]); ax.invert_yaxis(); ax.set_xlabel("Δ bottleneck log₁₀ T (median, IQR)")
for t, s in zip(ax.get_yticklabels(), srcs): t.set_color(KEY.get(s, INK)); t.set_fontweight("bold" if s in KEY else "normal")
bs = np.array([P[P.source == s].bridge_on_post_path.mean() for s in srcs])
for yi, v in zip(y, bs): ax.text(1.04, yi, f"{v:.2f}", transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=5.6, color=INK)
ax.text(1.04, -0.9, "bridge\non path", transform=ax.get_yaxis_transform(), ha="left", va="bottom", fontsize=5.6, color=INK, linespacing=1.0)
ST.letter(ax, "d", dx_mm=-15)
fig.text(0.5, 0.995, "Critical paths before and after stimulation (v16u9, 9 field-like networks, all field pairs)", ha="center", va="top", fontsize=7, color=INK)
# Shows: Critical-path metrics: (a) scatter of bottleneck log T before vs after per pair; (b) fate of the pre critical bond by source; (c) critical-bond location before/after; (d) median bottleneck change and bridge use by source.
# Methods:
# 1. Widest (maximum-bottleneck) path from each field source to each observer in the pre' and GK9o2m apertures of the 9 v16u9 networks, tie-robust Kruskal tree.
# 2. Bottleneck = smallest log T on the path; fate compares the pre critical bond with the after path (opened in place if still on it with log b rise > 0.3).
# 3. Bond class from the fracture labels (fault core, damage zone, background by length).
# 4. Medians and quartiles over pairs × networks; bridges are the K9o2 bridges of each network.
if os.environ.get("FIG_DEBUG"): print(ST.check(fig)); fig.savefig("/tmp/fig_critpath_prepost_v1.png", dpi=150)
else: ST.save(fig, os.path.join(ROOT, "figures_out", "paper", "fig_critpath_prepost_v1"))
plt.close(fig)
