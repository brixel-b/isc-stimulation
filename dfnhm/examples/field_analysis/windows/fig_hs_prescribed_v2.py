"""fig_hs_prescribed_v2 (30 Dec 2026, DESCRIPTIVE) = v1 with the field-target wording corrected (Bernard 22:18): the targets are the
change between the pre-stimulation pulse tests (January 2017) and the post-stimulation pulse tests (6-15 March 2017, after all six
stimulations), refitted with the same method (gains_prepost_v2); they are not measured before/after each stimulation, and the
Krietsch (2020) values are not used. v1 docstring: (30 Dec 2026, DESCRIPTIVE; Bernard 22:10: "a plot that illustrates the prescribed changes for each HS experiment and
what is actually done in terms of simulation; we're not simulating the actual hydraulic stimulations").
(a) workflow: what is taken from the field, what is prescribed per stimulation, which states are built and what is simulated (and what is
not), as implemented in scen_v28/v29/v29_seq (docstrings);
(b) network 27: the aperture change each stimulation adds to the model, in field order (log10 aperture rise over the previous step,
from out/scen_gk9_v29_seq seg_27.npz), its bridge (black) and the stimulated interval (star);
(c) per stimulation: field target = near-well log T gain of the stimulated interval from its pre/post pulse tests
(January vs March 2017 pulse tests, out/gains_prepost_v2.csv, rule selection, measured compliance; bar = +-1 SE) and the gain imposed in each field-like network (GK9o2m,
matched to the target within 0.01);
(d) per stimulation and network: the bridge (sealed length <= 5 m, opened fully) and the interval it connects to, or none.
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B fig_hs_prescribed_v2.py -> figures_out/paper/fig_hs_prescribed_v2.png"""
import os, sys, json, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from matplotlib.colors import Normalize
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
sys.path[:0] = [os.path.join(EX, "field_analysis")]; import isc_style as ST
NETS = [27, 199, 218, 247]; SQ = os.path.join(EX, "out", "scen_gk9_v29_seq", "v16u8"); RS = {sd: json.load(open(os.path.join(SQ, f"r{sd}.json"), encoding="utf-8")) for sd in NETS}
ORD = RS[27]["seq"]["order"]; GP = pd.read_csv(os.path.join(EX, "out", "gains_prepost_v2.csv")); GP = GP[(GP.selection == "rule") & (GP.compliance == "measured")].set_index("interval")
TG = RS[27]["targets"]; HS2INT = {h: k for h in ORD for k, v in TG.items() if abs(v - RS[27]["gm"]["GK9o2m"]["targets"][h]) < 1e-12}
lab = lambda w: w.upper()[:4] + "-" + w[-1]
INK = ST.INK; NC = {27: ("#1b9e77", "o"), 199: ("#7570b3", "^"), 218: ("#d95f02", "s"), 247: ("#e7298a", "D")}
ST.apply(); fig = ST.figure(183, 200)
# (a) workflow
ax = ST.axes(fig, 4, 142, 175, 50); ax.set_xlim(0, 175); ax.set_ylim(0, 50); ax.axis("off"); ax.set_xticks([]); ax.set_yticks([])
def box(x, y, w, h, title, body, fc, ec):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.6,rounding_size=1.5", fc=fc, ec=ec, lw=0.7))
    ax.text(x + w / 2, y + h - 1.6, title, ha="center", va="top", fontsize=6.0, fontweight="bold", color=INK)
    ax.text(x + 1.2, y + h - 6.0, body, ha="left", va="top", fontsize=5.0, color=INK, linespacing=1.25)
def arrow(x0, x1, y): ax.add_patch(FancyArrowPatch((x0, y), (x1, y), arrowstyle="-|>", mutation_scale=7, lw=0.8, color="#555555"))
box(1, 18, 33, 30, "1  Field input", "per stimulated interval: near-\nwell log T gain between the\npulse tests of Jan 2017 (pre)\nand Mar 2017 (post, after all\nsix HS), same refit method\n(the 'target')", "#f2f2f2", "#888888")
box(39, 18, 44, 30, "2  Prescribed change (per HS)", "a) local opening: one amplitude x\n   fixed shape (1.5 m patch on the\n   host fault + interval cells), raised\n   until the interval gain = target\nb) at most one bridge: a sealed path\n   <= 5 m from the interval to another\n   borehole interval, opened fully", "#fde9d6", "#e08a3c")
box(88, 18, 38, 30, "3  Model states", "pre'  (before stimulation)\nafter HS2, HS4, ... HS1:\n  maximum of the changes of the\n  stimulations done so far\nafter HS1 = GK9o2m (all six;\n  compared with the March survey)", "#e3ecf9", "#2a6fdb")
box(131, 18, 43, 30, "4  What is simulated", "in each state, the repeat cross-hole\ntests: constant-rate injection at each\nsource interval, transient flow\n(TR-BDF2, calibrated storage), then\nthe same features as the field:\nonset, Theis T and S, flow dimension", "#e6f3e6", "#2e8b3a")
arrow(34.8, 38.4, 33); arrow(83.8, 87.4, 33); arrow(126.8, 130.4, 33)
ax.add_patch(FancyBboxPatch((1, 0.5), 173, 13, boxstyle="round,pad=0.6,rounding_size=1.5", fc="#fbe3e3", ec="#c0392b", lw=0.7))
ax.text(3, 12.6, "Not simulated", ha="left", va="top", fontsize=6.0, fontweight="bold", color="#c0392b")
ax.text(3, 7.6, "the stimulation injections themselves: no pressure build-up or diffusion during an HS, no fault slip, dilation, shear-induced opening or seismicity,\n"
        "no time between stimulations, no recovery before the March survey. The change of each HS is imposed (step 2), its size set by the field target;\n"
        "the order of the steps only adds the imposed changes in field order. Each target is the net change of its interval over all six stimulations.",
        ha="left", va="top", fontsize=5.0, color=INK, linespacing=1.25)
ST.letter(ax, "a", dx_mm=-1, dy_mm=-1)
# (b) network 27 maps of what each HS adds
G = np.load(os.path.join(EX, "out", "xh_flowpaths_v2", "v16u9_s27.npz")); X = G["X"]; si, sj = G["si"], G["sj"]; bh = G["bh"]; seg = np.stack([X[si][:, :2], X[sj][:, :2]], 1)
WP = {str(w): X[int(k)][:2] for w, k in zip(G["well_names"], G["well_nodes"])}; Zs = np.load(os.path.join(SQ, "seg_27.npz")); assert np.array_equal(Zs["seg_i"], si)
HALF = 7.5; cm = plt.cm.Oranges; nm_ = Normalize(0, 1.0); prev = Zs["b_pre"]; W_ = 26.5; xs = [6 + k * 29.0 for k in range(6)]
for k, h in enumerate(ORD):
    b = Zs[f"b_after_{h}"]; d = np.log10(b) - np.log10(prev); prev = b; nb = np.asarray(Zs[f"newbr_{h}"], bool) & ~bh; m = (d > 1e-6) & ~nb & ~bh
    w = HS2INT[h]; kk = RS[27]["k9"][h]; tgt = kk.get("target"); C0 = (WP[w] + WP[tgt]) / 2 if tgt else WP[w]
    a = ST.axes(fig, xs[k], 100, W_, W_); a.set_xlim(C0[0] - HALF, C0[0] + HALF); a.set_ylim(C0[1] - HALF, C0[1] + HALF); a.set_aspect("equal"); a.set_xticks([]); a.set_yticks([])
    for s in a.spines.values(): s.set_color("#888888"); s.set_linewidth(0.5)
    a.add_collection(LineCollection(seg[~bh], colors="#dddddd", lw=0.4, zorder=1)); a.add_collection(LineCollection(seg[bh], colors="#666666", lw=0.9, zorder=2))
    o = np.argsort(d[m]); a.add_collection(LineCollection(seg[m][o], colors=cm(0.25 + 0.75 * nm_(np.clip(d[m][o], 0, 1))), lw=1.8, zorder=3))
    a.add_collection(LineCollection(seg[nb], colors="black", lw=2.6, zorder=4))
    if k == 0: a.plot([C0[0] + HALF - 3.5, C0[0] + HALF - 1.5], [C0[1] - HALF + 4.2] * 2, color=INK, lw=1.0, zorder=7); a.text(C0[0] + HALF - 2.5, C0[1] - HALF + 4.6, "2 m", fontsize=5.0, ha="center", va="bottom", color=INK)
    a.plot(*WP[w], marker="*", ms=6.5, mfc="#ffd400", mec="black", mew=0.4, zorder=6)
    if tgt: a.plot(*WP[tgt], marker="o", ms=3.2, mfc="white", mec="black", mew=0.7, zorder=6)
    a.set_title(f"{k + 1}. {h} ({lab(w)})\ntarget +{TG[w]:.2f} log T", fontsize=5.6, color=INK, pad=1.5, linespacing=1.15)
    a.text(0.03, 0.03, f"bridge to {lab(tgt)}, {kk['sealed_len']:.1f} m" if tgt else "no bridge", transform=a.transAxes, fontsize=5.0, color=INK, ha="left", va="bottom", bbox=dict(fc="white", ec="none", alpha=0.85, pad=0.5))
    if k == 0: ST.letter(a, "b", dx_mm=-4)
cb = fig.colorbar(plt.cm.ScalarMappable(nm_, cm), cax=ST.axes(fig, 40, 95.5, 50, 1.4), orientation="horizontal", extend="max"); cb.set_label("network 27: log₁₀ aperture rise added by this stimulation (15 m windows; black: its bridge; ★ stimulated interval, ○ bridge end)", fontsize=5.4); cb.ax.tick_params(labelsize=5)
# (c) targets vs imposed gains
a = ST.axes(fig, 16, 14, 72, 60); x = np.arange(len(ORD))
tv = np.array([GP.loc[HS2INT[h], "G"] for h in ORD]); te = np.array([GP.loc[HS2INT[h], "seG"] for h in ORD])
a.bar(x, tv, width=0.62, color="#f2f2f2", ec="#888888", lw=0.6, label="field target, Jan → Mar 2017 (± 1 SE)", zorder=1); a.errorbar(x, tv, yerr=te, fmt="none", ecolor="#555555", elinewidth=0.6, capsize=1.5, zorder=2)
for j, sd in enumerate(NETS):
    g = [RS[sd]["gm"]["GK9o2m"]["gains"][h] for h in ORD]; c, mk = NC[sd]; a.plot(x - 0.21 + 0.14 * j, g, ls="", marker=mk, ms=3, mfc=c, mec="white", mew=0.3, zorder=3, label=f"imposed, network {sd}")
a.set_xticks(x); a.set_xticklabels([f"{h}\n{lab(HS2INT[h])}" for h in ORD], fontsize=5.4); a.set_ylabel("near-well gain of the stimulated\ninterval, Δlog₁₀ T", fontsize=6.2); a.tick_params(labelsize=5.6)
a.axhline(0, color="#888888", lw=0.5); a.legend(fontsize=5.2, loc="upper left", ncol=1); ST.letter(a, "c", dx_mm=-13)
a.set_title("the local opening is matched to the field target", fontsize=6.0, loc="left", color=INK)
# (d) bridges per HS and network
a = ST.axes(fig, 108, 14, 70, 60)
for j, sd in enumerate(NETS):
    c, mk = NC[sd]
    for i, h in enumerate(ORD):
        kk = RS[sd]["k9"][h]
        if kk.get("target"):
            a.plot(i - 0.3 + 0.2 * j, kk["sealed_len"], ls="", marker=mk, ms=3.4, mfc=c, mec="white", mew=0.3, zorder=3)
            a.text(i - 0.3 + 0.2 * j, kk["sealed_len"] + 0.22, lab(kk["target"]), rotation=90, fontsize=4.6, ha="center", va="bottom", color=c)
        else: a.plot(i - 0.3 + 0.2 * j, 0, ls="", marker=mk, ms=3.0, mfc="white", mec=c, mew=0.6, zorder=3)
a.axhline(5, color="#c0392b", lw=0.6, ls="--"); a.text(-0.5, 8.0, "dashed: 5 m bridge budget", fontsize=5.0, color="#c0392b", ha="left", va="top")
a.set_xticks(x); a.set_xticklabels([f"{h}\n{lab(HS2INT[h])}" for h in ORD], fontsize=5.4); a.set_ylim(-0.4, 8.2); a.set_xlim(-0.6, 5.6)
a.set_ylabel("bridge: sealed length opened (m)", fontsize=6.2); a.tick_params(labelsize=5.6); ST.letter(a, "d", dx_mm=-13)
a.set_title("one bridge at most; label = interval it reaches; open = none", fontsize=6.0, loc="left", color=INK)
fig.text(0.5, 0.997, "What each stimulation changes in the model, and what is simulated (v16u9 reference)", ha="center", va="top", fontsize=7, color=INK)
# Shows: Prescribed model changes per stimulation: workflow (field target, imposed opening and bridge, states, simulated cross-hole tests, not simulated), network 27 maps of what each HS adds, targets vs imposed gains and bridges for networks 27, 199, 218, 247.
# Methods:
# 1. Workflow as implemented in scen_v28/v29/v29_seq: one local-opening amplitude per stimulation matched by bisection to the field near-well gain (within 0.01), plus at most one bridge (sealed length <= 5 m) per stimulation.
# 2. Maps: log10 aperture rise added at each step in field order (state after the step over the state before), network 27; bridges added at the step in black.
# 3. Targets: near-well log T gain of each stimulated interval between the January 2017 and March 2017 pulse tests (after all six stimulations; gains_prepost_v2, rule selection, measured compliance), +-1 SE.
# Changed: field-target wording (January and March 2017 campaigns, not before/after each stimulation).
# 4. Imposed gains: the GK9o2m interval gains of the 4 field-like v16u9 networks; bridges from each network's K9o2 record.
stem = os.path.join(ROOT, "figures_out", "paper", "fig_hs_prescribed_v2")
if os.environ.get("FIG_DEBUG"): print(ST.check(fig)); fig.savefig("/tmp/fig_hs_prescribed_v2.png", dpi=150)
else: ST.save(fig, stem)
plt.close(fig)
