"""Figure (25 Dec 2026, descriptive, display; Bernard 14:01; definitions in the running log before computing): change in flow across all
field constant-rate test sources, G1 network 27, pre' (sealed fractures closed) vs after all six (GK9o = local gain-matched opening + bridges).
For each of the 12 field sources: steady flow with the 160 m edge drained, flow share q = |flux|/Q; segments used if max(q_pre, q_post) >= 1e-3
(boreholes excluded); change d = log10(q_post / q_pre) (floors 1e-6). Per segment: flow-weighted mean change over the sources using it
(w = max(q_pre, q_post)) and the number of sources. (a) map: colour = mean change, width = number of tests; bridges red outline, local opening
orange outline. (b) per zone (S1, S3, background fractures): length x flow-weighted mean change; (c) shares of the used length with mean change
> +0.3 (strengthened) and < -0.3 (bypassed).
usage (from dfnhm/examples/field_analysis/windows): python3 fig_flowchange27_v1.py -> figures_out/paper/fig_flowchange27_v1.png/.pdf, out/flowchange27_v1.json"""
import os, sys, json, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_flowchange27_v1"); OUTJ = os.path.join(EX, "out", "flowchange27_v1.json")
assert not os.path.exists(STEM + ".png") and not os.path.exists(OUTJ)
os.environ["P2N_BC"] = "noflow"; sys.path[:0] = [WD, EX, os.path.dirname(EX), os.path.join(EX, "field_analysis")]
import p2n_core as C
from dfnhm.backbone import steady_field
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"))); I = C.setup_env("v16u8", CAL, 160)
M = C.Model(I, 27); fw = M.fw; net = fw.m.net; Zm = fw.Z; X = np.asarray(net.nodes); lo, hi = X.min(0), X.max(0)
edge = np.where((np.abs(X - lo) < 1e-6).any(1) | (np.abs(X - hi) < 1e-6).any(1))[0]; type(net).outer_nodes = property(lambda self: edge)
Z = np.load(os.path.join(EX, "out", "scen_gk9_v25", "v16u8", "seg_27.npz")); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j); assert np.array_equal(si, Z["seg_i"])
bh = np.asarray(fw.S["bh"], bool); L = np.asarray(net.seg_len); SEG = np.stack([X[si], X[sj]], 1)
fid = np.asarray(net.seg_fid); zone = np.asarray(net.fr.zone)[fid]; FN = list(Zm.FNAMES); zs = np.array([FN[z][:2] if 0 <= z < len(FN) else "bg" for z in zone])
b0, b1 = Z["b_pre"], Z["b_GK9o"]; bridged = ((np.log10(Z["b_K9o"]) - np.log10(b0)) > 0.3) & ~bh; local = ((np.log10(b1) - np.log10(b0)) > 0.1) & ~bridged & ~bh
SRC = sorted(pd.read_csv(os.path.join(EX, "out", "windows", "pairs.csv")).source.unique()); print("sources", SRC)
num = np.zeros(len(L)); den = np.zeros(len(L)); cnt = np.zeros(len(L), int)
for s in SRC:
    qs = []
    for b in (b0, b1):
        f = steady_field(fw.m, b, "radial", s); q = np.abs(f["q"]) / abs(f["Q"]); q[~f["live"]] = 0; qs.append(q)
    q0, q1 = qs; use = (np.maximum(q0, q1) >= 1e-3) & ~bh; d = np.log10(np.maximum(q1, 1e-6) / np.maximum(q0, 1e-6)); w = np.maximum(q0, q1)
    num[use] += w[use] * d[use]; den[use] += w[use]; cnt[use] += 1
used = cnt > 0; mc = np.where(used, num / np.where(den > 0, den, 1), np.nan)
ZONES = [("S1", "S1"), ("S3", "S3"), ("bg", "background")]; ZS = {}
for z, lab in ZONES:
    m = used & (zs == z); wl = L[m] * den[m]
    ZS[lab] = dict(mean=float(np.sum(wl * mc[m]) / np.sum(wl)), len_used=float(L[m].sum()), share_up=float(L[m & (mc > 0.3)].sum() / L[m].sum()), share_down=float(L[m & (mc < -0.3)].sum() / L[m].sum()))
print({k: {a: round(b, 3) for a, b in v.items()} for k, v in ZS.items()})
# per fracture
FR = {}
for f_ in np.unique(fid[used]):
    m = used & (fid == f_); wl = L[m] * den[m]; FR[int(f_)] = dict(zone=str(zs[m][0]), mean=float(np.sum(wl * mc[m]) / np.sum(wl)), len_used=float(L[m].sum()), max_tests=int(cnt[m].max()))
top = sorted(FR.items(), key=lambda kv: -abs(kv[1]["mean"]) * kv[1]["len_used"])[:10]; print("fractures with largest |change| x length", [(k, v["zone"], round(v["mean"], 2), round(v["len_used"], 1)) for k, v in top])
json.dump(dict(sources=SRC, zones=ZS, n_used=int(used.sum()), fractures_top=dict(top)), open(OUTJ, "x"), indent=1)
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import TwoSlopeNorm
from matplotlib.lines import Line2D
import isc_style as ST
c0 = np.array([82.0, 92.5]); XL = (c0[0] - 30.5, c0[0] + 30.5); YL = (c0[1] - 30.5, c0[1] + 30.5)
ST.apply(); W, H = 180, 118; fig = ST.figure(W, H); ax = ST.axes(fig, 4, 14, 96, 96); ax.set_xlim(XL); ax.set_ylim(YL); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
ax.add_collection(LineCollection(SEG[~bh & ~used], colors="#ececec", lw=0.25, zorder=1))
ax.add_collection(LineCollection(SEG[bridged], colors="#d62728", lw=3.4, alpha=0.55, capstyle="round", zorder=2)); ax.add_collection(LineCollection(SEG[local], colors="#ff7f0e", lw=2.6, alpha=0.5, capstyle="round", zorder=2))
o = np.where(used)[0]; o = o[np.argsort(np.abs(mc[o]))]; nrm = TwoSlopeNorm(0, -1.5, 1.5)
lc = LineCollection(SEG[o], array=np.clip(mc[o], -1.5, 1.5), cmap="RdBu_r", norm=nrm, linewidths=0.3 + 1.6 * (cnt[o] - 1) / (len(SRC) - 1), zorder=3); ax.add_collection(lc)
for w_ in sorted(set(SRC)): ax.plot(*X[net.wells[w_]][:2], "o", ms=2.8, mfc="white", mec="#222222", mew=0.5, zorder=5)
ax.set_title(f"Mean change in flow over the {len(SRC)} constant-rate test sources (network 27)", fontsize=6.6, pad=3); ST.letter(ax, "a", dx_mm=-1.0, dy_mm=1.5)
cb = fig.colorbar(lc, cax=ST.axes(fig, 102.5, 30, 2.0, 64)); cb.set_label("flow-weighted mean Δlog |flux| (red = more flow)", fontsize=5.6); cb.ax.tick_params(labelsize=5.2); cb.outline.set_edgecolor(ST.SPC)
bx = ST.axes(fig, 132, 70, 44, 36); labs = [l for _, l in ZONES]; cols = ["#e66101", "#2e8b3a", "#8a8a8a"]
bx.bar(range(3), [ZS[l]["mean"] for l in labs], color=cols, width=0.6); bx.axhline(0, c=ST.SPC, lw=0.6); bx.set_xticks(range(3)); bx.set_xticklabels(["S1", "S3", "background"], fontsize=5.8)
bx.set_ylabel("weighted mean Δlog |flux|"); bx.set_title("by zone", fontsize=6.2, pad=3); ST.letter(bx, "b", dx_mm=-11, dy_mm=1.5)
cx = ST.axes(fig, 132, 22, 44, 34); xx = np.arange(3); wd = 0.36
cx.bar(xx - wd / 2, [100 * ZS[l]["share_up"] for l in labs], wd, color="#b2182b", label="strengthened (> +0.3)"); cx.bar(xx + wd / 2, [100 * ZS[l]["share_down"] for l in labs], wd, color="#2166ac", label="bypassed (< −0.3)")
cx.set_xticks(xx); cx.set_xticklabels(["S1", "S3", "background"], fontsize=5.8); cx.set_ylabel("% of used length"); cx.legend(fontsize=5.0, frameon=False, loc="upper right", handlelength=1.0)
cx.set_title("strengthened vs bypassed", fontsize=6.2, pad=3); ST.letter(cx, "c", dx_mm=-11, dy_mm=1.5)
fig.legend(handles=[Line2D([], [], c="#555555", lw=0.4, label="used by 1 test"), Line2D([], [], c="#555555", lw=1.9, label=f"used by all {len(SRC)}"),
                    Line2D([], [], c="#d62728", lw=3, alpha=0.55, label="bridge"), Line2D([], [], c="#ff7f0e", lw=2.4, alpha=0.5, label="local opening"),
                    Line2D([], [], ls="", marker="o", ms=3, mfc="white", mec="#222222", label="test interval")], loc="lower left", bbox_to_anchor=(4 / W, 6.5 / H), ncol=5, fontsize=5.4, frameon=False, handlelength=1.6)
fig.text(4 / W, 0.8 / H, "Steady flow from each source with the 160 m edge drained, before (sealed fractures closed) and after all six stimulations (local gain-matched opening + best-placed bridges).\n"
         "Segments counted where they carry ≥ 0.1 % of a test's flow in either state; mean weighted by flow share; boreholes not drawn. Model network 27, display only; view 61 m × 61 m.", fontsize=5.0, color=ST.INK2, va="bottom")
ST.save(fig, STEM)
