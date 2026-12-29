"""fig_seis_bridges_v1 (29 Dec 2026, DESCRIPTIVE, display only; Bernard 10:39 "plot the seismicity on the bridges"): induced seismicity of
the stimulations (HS1-HS8) on the K9o2 bridges and the gain-matched local openings of GK9o2m (out/scen_gk9_v28), for the 9 field-like
networks, in the model section plane.
Events: data/seismic_catalogue_viewer.csv (4342 events, HS1, HS2, HS3, HS4, HS5, HS8; the fs8_moment catalogue, catalog/cat.csv, is not
in this workspace), projected onto the section plane with the site model's own projection (fw.Z._pr + SHIFT, as p2m_metrics.projected_events),
keeping events within 5 m of the plane (OOP of p2m_metrics). Bridges: segments whose log aperture rises by > 0.3 in K9o2 against pre';
local opening: GK9o2m rise > 0.1 elsewhere (as fig_reroute27_v1). No statistics: a spatial test needs its own pre-registration.
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B fig_seis_bridges_v1.py -> figures_out/paper/fig_seis_bridges_v1.png + out/seis_bridges_v1.json"""
import os, sys, json, numpy as np, pandas as pd
for k, v in dict(P2N_BC="noflow", OVR_SITESEC="sitesec_v16", IV_T0="refit_v2").items(): os.environ[k] = v
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
sys.path[:0] = [WD, EX, os.path.dirname(EX), os.path.join(EX, "field_analysis")]
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_seis_bridges_v1"); JS = os.path.join(EX, "out", "seis_bridges_v1.json")
assert not os.path.exists(STEM + ".png") and not os.path.exists(JS)
import p2n_core as C
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
import isc_style as ST
OOP = 5.0; SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]
HSC = {"HS1": "#a6761d", "HS2": "#b2182b", "HS3": "#CC79A7", "HS4": "#2e8b3a", "HS5": "#0072B2", "HS8": "#7b3294"}
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"), encoding="utf-8")); I = C.setup_env("v16u8", CAL, 160)
cat = pd.read_csv(os.path.join(ROOT, "data", "seismic_catalogue_viewer.csv"), encoding="utf-8")
ST.apply(); W, H = 180.0, 214.0; fig = ST.figure(W, H); s = 54.0; g = 4.5; x0, y0 = 6.0, 30.0; INFO = {}
C0 = np.array([82.0, 92.5]); HALF = 26.5
for k, sd in enumerate(SEEDS):
    M = C.Model(I, sd); fw = M.fw; net = fw.m.net; X = np.asarray(net.nodes); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j)
    Z = np.load(os.path.join(EX, "out", "scen_gk9_v28", "v16u8", f"seg_{sd}.npz")); assert np.array_equal(si, Z["seg_i"])
    bh = np.asarray(fw.S["bh"], bool); b0 = Z["b_pre"]
    br = ((np.log10(Z["b_K9o2"]) - np.log10(b0)) > 0.3) & ~bh; op = ((np.log10(Z["b_GK9o2m"]) - np.log10(b0)) > 0.1) & ~br & ~bh
    G = fw.Z.G; c0, Vt = np.array(G["c0"]), np.array(G["Vt"]); P = cat[["x", "y", "z"]].values.astype(float)
    oop = np.abs((P - c0) @ Vt[2]); keep = oop <= OOP; xy = fw.Z._pr(P[keep]) + fw.Z.SHIFT; hs = cat.hs.values[keep]
    if k == 0:   # window fixed once from the projected events (98 % of them, +3 m), the same for every panel
        lo_, hi_ = np.percentile(xy, 1, axis=0), np.percentile(xy, 99, axis=0); C0 = (lo_ + hi_) / 2; HALF = float(np.max(hi_ - lo_) / 2 + 3.0)
    SEG = np.stack([X[si], X[sj]], 1); r, c = divmod(k, 3); ax = ST.axes(fig, x0 + c * (s + g), y0 + (2 - r) * (s + g + 3.0), s, s)
    ax.add_collection(LineCollection(SEG[~bh], colors="#e4e4e4", lw=0.25, zorder=1))
    ax.add_collection(LineCollection(SEG[bh], colors="#9a9a9a", lw=0.6, zorder=2))
    for h_ in ["HS4", "HS5", "HS8", "HS1", "HS2", "HS3"]:
        m = hs == h_; ax.plot(xy[m, 0], xy[m, 1], "o", ms=1.3, mfc=HSC[h_], mec="none", alpha=0.35 if h_ == "HS4" else 0.6, zorder=3)
    ax.add_collection(LineCollection(SEG[op], colors="#f28e2b", lw=1.0, alpha=0.9, zorder=4))
    ax.add_collection(LineCollection(SEG[br], colors="#111111", lw=2.6, capstyle="round", zorder=5)); ax.add_collection(LineCollection(SEG[br], colors="#f0c419", lw=1.3, capstyle="round", zorder=5.1))
    for w in net.wells:
        if str(w).startswith(("inj", "prp")): ax.plot(*X[int(net.wells[w])], "o", ms=1.8, mfc="white", mec="#222222", mew=0.4, zorder=6)
    ax.set_xlim(C0[0] - HALF, C0[0] + HALF); ax.set_ylim(C0[1] - HALF, C0[1] + HALF); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values(): sp.set_visible(True); sp.set_linewidth(1.1 if sd == 27 else 0.6)
    inw = (np.abs(xy[:, 0] - C0[0]) <= HALF) & (np.abs(xy[:, 1] - C0[1]) <= HALF)
    INFO[sd] = dict(window_center=[float(C0[0]), float(C0[1])], window_half_m=HALF, n_events_slab=int(keep.sum()), n_events_window=int(inw.sum()), bridge_length_m=float(np.asarray(net.seg_len)[br].sum()), n_bridge_segments=int(br.sum()))
    bb = ax.get_position(); fig.text(bb.x0, bb.y1 + 1.0 / H, f"network {sd}" + ("  (best field-like)" if sd == 27 else "") + f";  bridges {INFO[sd]['bridge_length_m']:.1f} m",
                                       fontsize=6.2, fontweight="bold" if sd == 27 else "normal", color=ST.INK, va="bottom")
    if k == 0:   # 10 m scale bar
        ax.plot([C0[0] + HALF - 7, C0[0] + HALF - 2], [C0[1] + HALF - 2.5] * 2, c=ST.INK, lw=1.2, zorder=7); ax.text(C0[0] + HALF - 4.5, C0[1] + HALF - 3.0, "5 m", ha="center", va="top", fontsize=5.4, color=ST.INK)
h = [Line2D([], [], ls="", marker="o", ms=3, mfc=HSC[k_], mec="none", label=k_) for k_ in HSC]
h += [Line2D([], [], c="#f0c419", lw=2.2, path_effects=None, label="bridges (K9o2)"), Line2D([], [], c="#f28e2b", lw=1.2, label="local opening (GK9o2m)"),
      Line2D([], [], c="#9a9a9a", lw=0.8, label="boreholes"), Line2D([], [], ls="", marker="o", ms=2.6, mfc="white", mec="#222222", label="packed intervals")]
fig.legend(handles=h, loc="lower left", ncol=5, fontsize=5.9, bbox_to_anchor=(5 / W, 11.0 / H), frameon=False, columnspacing=1.1, handletextpad=0.4)
fig.text(6 / W, 5.0 / H, f"Model section plane (dip 41° towards 303°); events of data/seismic_catalogue_viewer.csv within {OOP:g} m of the plane, coloured by stimulation.\n"
         "Same window in every panel (98 % of the projected events + 3 m). Display only: no spatial statistics (a test would need its own pre-registration).", fontsize=5.4, color=ST.INK2, va="center", linespacing=1.35)
ST.save(fig, STEM); json.dump(INFO, open(JS, "x", encoding="utf-8"), indent=1); print(json.dumps(INFO))
