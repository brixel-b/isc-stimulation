"""Figure (24 Dec 2026, descriptive; Bernard 17:35): the one network (G1 27 of 13) where reactivating and opening sealed fractures (K6o)
reproduces the field signature. States from out/scen_seal_v14 (pre' = sealed fractures closed; K6o = sealed sub-cells within R90 of a
stimulated interval restored + field opening). (a, b) steady flow from INJ1-1 to the 160 m edge (diagnostic boundary), |q|/Q per segment,
pre' and K6o; red outline: reactivated segments. (c) ON-onset change K6o vs K0 (same post rates) for pairs fitted in the field both before
and after, drawn as source-observation chords: blue = earlier, orange = later.
v2: pairs with a non-finite onset excluded (v1: median shown as nan); same data.
usage (from dfnhm/examples/field_analysis/windows): python3 fig_shortcut_v2.py -> figures_out/paper/fig_shortcut_v2.png/.pdf"""
import os, sys, json, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_shortcut_v2"); assert not os.path.exists(STEM + ".png")
SEED, SRC = 27, "inj1p1"; os.environ["P2N_BC"] = "noflow"; sys.path[:0] = [WD, EX, os.path.dirname(EX), os.path.join(EX, "field_analysis")]
import p2n_core as C
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json")))
I = C.setup_env("v16u8", CAL, 160); M = C.Model(I, SEED); fw = M.fw; net = fw.m.net
from dfnhm.backbone import analyse
X = np.asarray(net.nodes); lo, hi = X.min(0), X.max(0); edge = np.where((np.abs(X - lo) < 1e-6).any(1) | (np.abs(X - hi) < 1e-6).any(1))[0]
type(net).outer_nodes = property(lambda self: edge)
Z = np.load(os.path.join(EX, "out", "scen_seal_v14", "v16u8", f"seg_{SEED}.npz")); R = json.load(open(os.path.join(EX, "out", "scen_seal_v14", "v16u8", f"r{SEED}.json")))
si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j); bh = np.asarray(fw.S["bh"], bool); SEG = np.stack([X[si], X[sj]], 1); k0 = ~bh
react = (np.log10(Z["b_K6o"]) - np.log10(Z["b_pre"])) > 0.3; print("reactivated segments", int(react.sum()))
Q = {}
for k in ("pre", "K6o"):
    A = analyse(fw.m, Z[f"b_{k}"], mode="radial", well=SRC); q = np.abs(A["field"]["q"]) / abs(A["Q"]); q[~A["field"]["live"]] = 0; Q[k] = q
O = pd.read_csv(os.path.join(EX, "out", "onset", "pairs.csv")); BOTH = {f"{s}>{o}" for s, o, d in zip(O.source, O.obs, O.dlog_ton) if np.isfinite(d)}
ch = []
for p in R["states"]["K0"]:
    a, b = R["states"]["K0"][p].get("ton_on"), R["states"]["K6o"][p].get("ton_on")
    if p in BOTH and a and b and np.isfinite(a) and np.isfinite(b) and a > 0 and b > 0 and not (a <= 20 and b <= 20):
        s, o = p.split(">"); ch.append((X[net.wells[s]], X[net.wells[o]], np.log10(a / b)))
print("chords", len(ch), "median %.2f" % np.median([c[2] for c in ch]))
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import LogNorm, TwoSlopeNorm, LinearSegmentedColormap
import isc_style as ST
c0 = np.array([82.0, 92.5]); XL = (c0[0] - 30.5, c0[0] + 30.5); YL = (c0[1] - 30.5, c0[1] + 30.5)
cmF = LinearSegmentedColormap.from_list("f", ["#dfe9f6", "#7fb0e0", "#2a6fdb", "#0b2e6b"]); nF = LogNorm(1e-3, 1.0)
cmD = LinearSegmentedColormap.from_list("d", ["#e66101", "#f4c8a4", "#d9d9d9", "#a6c8e8", "#1f5fa8"]); nD = TwoSlopeNorm(0, -1.0, 1.0)
ST.apply(); W, H = 180, 84; fig = ST.figure(W, H); s = 53.0; gx = 5.5; x0s = [4.0, 4.0 + s + gx, 4.0 + 2 * (s + gx)]; y0 = 20.0
def base(ax):
    ax.set_xlim(XL); ax.set_ylim(YL); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
    ax.add_collection(LineCollection(SEG[k0], colors="#ececec", lw=0.25, zorder=1)); ax.add_collection(LineCollection(SEG[bh], colors="#555555", lw=0.5, zorder=2))
for j, (k, lab) in enumerate([("pre", "Before (sealed fractures closed)"), ("K6o", "After K6o (reactivated + opened)")]):
    a = ST.axes(fig, x0s[j], y0, s, s); base(a); v = Q[k]; m = k0 & (v >= nF.vmin); o = np.argsort(v[m])
    a.add_collection(LineCollection(SEG[react], colors="#d7301f", lw=1.6, alpha=0.55, zorder=2.5))
    a.add_collection(LineCollection(SEG[m][o], colors=cmF(nF(np.clip(v[m][o], 1e-3, 1))), lw=0.3 + 1.1 * (np.log10(np.clip(v[m][o], 1e-3, 1)) + 3) / 3, capstyle="butt", zorder=3))
    a.plot(*X[net.wells[SRC]], "*", ms=6.5, mfc="#e6550d", mec="#222222", mew=0.4, zorder=7); a.set_title(f"{lab}\nsteady flow from INJ1-1", fontsize=6.4, pad=3)
    ST.letter(a, "ab"[j], dx_mm=-1.0, dy_mm=1.5)
c = ST.axes(fig, x0s[2], y0, s, s); base(c); ch.sort(key=lambda t: abs(t[2]))
c.add_collection(LineCollection([[p, q] for p, q, _ in ch], colors=[cmD(nD(np.clip(d, -1, 1))) for *_, d in ch], lw=1.0, zorder=3))
c.set_title(f"onset change per pair (field-fitted pairs)\nmedian {np.median([t[2] for t in ch]):+.2f} log, n {len(ch)}", fontsize=6.4, pad=3); ST.letter(c, "c", dx_mm=-1.0, dy_mm=1.5)
c1 = ST.axes(fig, x0s[0] + 8, 10.0, 2 * s + gx - 16, 2.0); bar = fig.colorbar(plt.cm.ScalarMappable(nF, cmF), cax=c1, orientation="horizontal", extend="min")
bar.ax.tick_params(labelsize=5.6); bar.outline.set_edgecolor(ST.SPC); fig.text((x0s[0] + 8 + (2 * s + gx - 16) / 2) / W, 2.5 / H, "steady flow share |q| / Q (a, b); red: reactivated segments", fontsize=5.8, ha="center", va="bottom")
c2 = ST.axes(fig, x0s[2] + 6, 10.0, s - 12, 2.0); bar2 = fig.colorbar(plt.cm.ScalarMappable(nD, cmD), cax=c2, orientation="horizontal"); bar2.set_ticks([-1, -0.5, 0, 0.5, 1])
bar2.ax.tick_params(labelsize=5.6); bar2.outline.set_edgecolor(ST.SPC); fig.text((x0s[2] + s / 2) / W, 2.5 / H, "log t$_{on}$(K0) / t$_{on}$(K6o): + earlier", fontsize=5.8, ha="center", va="bottom")
fig.text(x0s[0] / W, (H - 2.0) / H, "G1 network 27, the only one of 13 networks where K6o gives both earlier onsets and an apparent-storage drop. View 61 m × 61 m around the array; boreholes dark grey.",
         fontsize=5.8, color=ST.INK2, va="top")
ST.save(fig, STEM)
