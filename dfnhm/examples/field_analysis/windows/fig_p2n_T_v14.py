"""v14 (Bernard 18:37): map colour scale changed to a single-hue blue ramp (light = low T, dark navy = high T), which stays distinct from
the S1 orange / S3 green of panels c and d; same data.
v13: subtitle wrapped on three lines (v12: second line ran past the right edge); same data.
v12: shorter axis labels and a three-line subtitle (v11 failed the layout check); same data.
v11 (Bernard 18:34): per fracture instead of per segment. Maps: each fracture drawn in its length-weighted geometric-mean T
(10^(sum l log T / sum l) over its segments). Panel c: fracture geometric-mean log T against the fracture's distance to the nearest core
trace (length-weighted mean of its segment distances), binned in log-spaced distance bins (>= 10 fractures per bin, median and 16-84 %);
fractures of >= 2 m in c and d (as d before); core fractures at 0.02 m. Field points and regression as v10.
v10: legend of (c) moved above the maps in three columns (v9: it covered the field points); same data.
v9 (Bernard 17:08): panel c adds the field data behind the trend: single-hole pulse-test log T against distance to the fault core,
digitised from Brixel et al. (2020, JGR Solid Earth) (dfnhm/examples/data_digitised/brixel2020_logT_offfault_digitised_v1.csv, n 87;
along-borehole distance converted to perpendicular with f = 0.86 as in fig_m14_check_v2), their least-squares regression (refit of the
digitised points, not the published coefficients), and the model rule M14 both unshifted (field level) and shifted by the calibrated +3.0.
v8: subtitle describes the binned panel c (v7 kept the scatter wording); same data.
v7 (Bernard 17:05): panel c binned: per group, median log T in log-spaced distance bins (both networks pooled) with the 16-84 % range
as a band; fault-core segments (distance 0) as one point at 0.02 m with their range. y range widened to show the full spread.
v6: maps 50 mm (v5: label of d touched map b); same data.
v5: maps 52 mm (v4: map b ran under the labels of c and d); same data.
v4 (25 Dec 2026; Bernard 'update this one'): current model instead of the step-2 M-B 80 m networks: G1 (v16 upper bound, 8 m), 160 m
closed edge, global scaling out/p2n/v16u8_L160_noflow/2a_choice.json (+3.0), field-like networks 27 and 59, pre-stimulation state pre'
(generator-sealed fractures closed; b_pre of out/scen_gk9_v25), the state from which all stimulation scenarios start. Maps cropped to
the 60 m square around the boreholes. Prior trend shifted by the calibrated +3.0. PNG only.
v3 (23 Dec 2026): panel d moved right (v2: its labels touched map b).
v2 (23 Dec 2026): thinner butt-capped segments (v1 drew beads), legend of (c) on a white background, new panel (d): per fracture,
the length-weighted geometric-mean T of its segments vs its along-fracture series (harmonic) T, by group, with median fracture length.
Original v1 docstring:
Figure (23 Dec 2026; descriptive): segment transmissivity of the step-2 (P2N) M-B networks 32 and 33 at 80 m (best fits,
tag p2n-80m-results-20261223), as used in fig_p2n_flow_v1. (a, b) maps of log T per segment; (c) log T against distance to the nearest
fault-core trace, by element, with the prior trend of sitesec_v15 (M14: log T = -9.4 - 2.4 log10 x, plus the calibrated shift +2.5) and the
prior core medians (S1 -8.6, S3 -7.7, plus shift). T = rho g b^3 / (12 mu) from fw.properties at the fitted element multipliers.
usage (from dfnhm/examples/field_analysis/windows): python3 fig_p2n_T_v1.py -> figures_out/paper/fig_p2n_T_v1.png/.pdf"""
import os, sys, json, glob, numpy as np
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); sys.path[:0] = [WD, os.path.join(EX, "field_analysis"), os.path.dirname(EX)]
ROOT = os.path.abspath(os.path.join(EX, "..", "..")); STEM = os.path.join(ROOT, "figures_out", "paper", "fig_p2n_T_v14"); assert not os.path.exists(STEM + ".png")
sys.path[:0] = [EX]
import p2n_core as C
os.environ["P2N_BC"] = "noflow"
O = os.path.join(EX, "out", "p2n", "v16u8_L160_noflow"); cal = json.load(open(os.path.join(O, "2a_choice.json"))); I = C.setup_env("v16u8", cal, 160)
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import Normalize, LinearSegmentedColormap
from scipy.spatial import cKDTree
import isc_style as ST
SEEDS = [27, 59]; XL, YL = (52.0, 112.0), (62.5, 122.5); SH = float(cal["M14_SHIFT"])
R = {}
for sd in SEEDS:
    M = C.Model(I, sd); fw = M.fw; net = fw.m.net; u = fw.u; Zs = np.load(os.path.join(EX, "out", "scen_gk9_v25", "v16u8", f"seg_{sd}.npz"))
    assert np.array_equal(np.asarray(net.seg_i), Zs["seg_i"]); b = Zs["b_pre"]; x = np.zeros(18)
    X = np.asarray(net.nodes); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j); n = len(si); ln = np.asarray(net.seg_len)
    bh = np.asarray(fw.S["bh"], bool); lT = np.log10(fw.m.fluid.rho_g * b ** 3 / (12 * fw.m.fluid.mu))
    segel = np.full(n, -2)
    for e in sorted(set(fw.el)):
        w = np.bincount(u["sid"], u["l"] * (fw.el == e), n); segel = np.where(w > 0.5 * ln, e, segel)
    core = u["core"] & ~u["bh"]; mid = 0.5 * (X[si] + X[sj]); d = cKDTree(u["mid"][core]).query(mid)[0]
    fid = np.asarray(net.seg_fid); TT = 10 ** lT; fr = []
    for f in np.unique(fid[~bh]):
        k = (fid == f) & ~bh; L = ln[k].sum()
        if L < 2: continue
        e = np.bincount(segel[k] + 2, ln[k]).argmax() - 2; fr.append((e, L, np.log10(np.exp(np.sum(ln[k] * np.log(TT[k])) / L)), np.log10(L / np.sum(ln[k] / TT[k])), float(np.sum(ln[k] * d[k]) / L)))
    fgm = np.full(n, np.nan)
    for f in np.unique(fid[~bh]):
        k = (fid == f) & ~bh; fgm[k] = np.sum(ln[k] * lT[k]) / max(ln[k].sum(), 1e-12)
    R[sd] = dict(fgm=fgm, fr=np.array(fr), seg=np.stack([X[si], X[sj]], 1), lT=lT, bh=bh, el=segel, d=d, wells={k: X[v] for k, v in net.wells.items()}, x=x)
ST.apply(); W, H = 180, 118; fig = ST.figure(W, H)
cm = LinearSegmentedColormap.from_list("t", ["#e8f1fa", "#9ecae1", "#4292c6", "#08519c", "#08214a"]); nrm = Normalize(-10, -4.5)
h = 50.0; w = h * (XL[1] - XL[0]) / (YL[1] - YL[0])
for i, sd in enumerate(SEEDS):
    d = R[sd]; ax = ST.axes(fig, 4 + i * (w + 5), 36, w, h); ax.set_xlim(XL); ax.set_ylim(YL); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
    k = ~d["bh"] & np.isfinite(d["fgm"]); o = np.argsort(d["fgm"][k]); seg, lt = d["seg"][k][o], d["fgm"][k][o]
    ax.add_collection(LineCollection(seg, colors=cm(nrm(lt)), lw=np.clip(0.2 + 0.17 * (lt + 10), 0.2, 1.1), capstyle="butt", zorder=2))
    ax.add_collection(LineCollection(d["seg"][d["bh"]], colors="#444444", lw=0.6, zorder=4))
    for kk, p in d["wells"].items(): ax.plot(*p, "o", ms=1.4, mfc="white", mec="#222222", mew=0.35, zorder=5)
    ax.set_title(f"network {sd}", fontsize=6.8, pad=3); ST.letter(ax, "ab"[i], dx_mm=-1.0, dy_mm=1.5)
cb = ST.axes(fig, 4 + 0.25 * w, 15.0, 1.5 * w + 6, 2.0); bar = fig.colorbar(plt.cm.ScalarMappable(nrm, cm), cax=cb, orientation="horizontal", extend="both")
bar.set_label("log T of each fracture, geometric mean (m²/s)", fontsize=6.4); bar.ax.tick_params(labelsize=5.8); bar.outline.set_edgecolor(ST.SPC)
ax = ST.axes(fig, 131, 66, 46, 38)
GRP = [("background", lambda e: e == -1, "#bdbdbd"), ("damage zone S1", lambda e: e == 6, "#e66101"), ("damage zone S3", lambda e: e == 7, "#2e8b3a"), ("fault-core traces", lambda e: (e >= 0) & (e <= 5), "#222222")]
ED = np.geomspace(0.03, 40, 11); XC = np.sqrt(ED[:-1] * ED[1:])
for nm, f, col in GRP:
    FR = np.concatenate([R[sd]["fr"][f(R[sd]["fr"][:, 0])] for sd in SEEDS]); dd = np.maximum(FR[:, 4], 0.02); tt = FR[:, 2]
    if nm == "fault-core traces":
        q = np.percentile(tt, [16, 50, 84]); ax.plot([0.02] * 2, [q[0], q[2]], c=col, lw=1.2, zorder=4); ax.plot(0.02, q[1], "s", ms=4, mfc=col, mec="white", mew=0.4, zorder=5); continue
    m, lo, hi, xs = [], [], [], []
    for a, b, xc in zip(ED[:-1], ED[1:], XC):
        k = (dd > a) & (dd <= b)
        if k.sum() >= 10: q = np.percentile(tt[k], [16, 50, 84]); lo.append(q[0]); m.append(q[1]); hi.append(q[2]); xs.append(xc)
    ax.fill_between(xs, lo, hi, color=col, alpha=0.18, lw=0, zorder=2); ax.plot(xs, m, "-o", c=col, ms=2.6, lw=1.0, mec="white", mew=0.3, zorder=3)
xx = np.geomspace(0.05, 30, 50); ax.plot(xx, -9.4 - 2.4 * np.log10(xx) + SH, "-", color=ST.POST, lw=1.0, zorder=5)
ax.plot(xx, -9.4 - 2.4 * np.log10(xx), ":", color=ST.POST, lw=1.0, zorder=5)
from scipy import stats
FD = np.loadtxt(os.path.join(EX, "data_digitised", "brixel2020_logT_offfault_digitised_v1.csv"), delimiter=","); FX = np.maximum(0.86 * np.clip(FD[:, 0], 0, None), 0.02); FY = FD[:, 1]
ax.plot(FX, FY, "o", ms=2.2, mfc="white", mec="#257de0", mew=0.5, zorder=6)
FR = stats.linregress(np.log10(np.maximum(FX, 0.05)), FY); xf = np.geomspace(0.05, FX.max(), 30); ax.plot(xf, FR.intercept + FR.slope * np.log10(xf), "--", color="#257de0", lw=1.0, zorder=6)
print("field refit (perpendicular):", round(FR.intercept, 2), round(FR.slope, 2), "R2", round(FR.rvalue ** 2, 2), "n", len(FX))
for v, lab in ((-8.6 + SH, "S1 core prior"), (-7.7 + SH, "S3 core prior")): ax.axhline(v, color=ST.INK2, lw=0.6, ls=":", zorder=4); ax.text(26, v + 0.08, lab, fontsize=5.4, color=ST.INK2, ha="right", va="bottom")
ax.set_xscale("log"); ax.set_xlim(0.015, 40); ax.set_ylim(-14.5, -2.5); ax.set_xlabel("fracture distance to core trace (m)", labelpad=1.5); ax.set_ylabel("fracture log T (m²/s)")
ST.letter(ax, "c", dx_mm=-12, dy_mm=0.5)
fig.legend([plt.Line2D([], [], marker="o", ms=3, lw=1.0, color=c) for _, _, c in GRP[:3]] + [plt.Line2D([], [], ls="", marker="s", ms=3.5, color=GRP[3][2])] + [plt.Line2D([], [], color=ST.POST, lw=1.0), plt.Line2D([], [], color=ST.POST, lw=1.0, ls=":"), plt.Line2D([], [], ls="", marker="o", ms=2.6, mfc="white", mec="#257de0", mew=0.6), plt.Line2D([], [], color="#257de0", lw=1.0, ls="--")],
          [g[0] for g in GRP] + [f"M14 rule + calibrated shift (+{SH:.1f})", "M14 rule, field level", "field pulse tests (Brixel 2020)", "regression of field tests"], loc="upper left", bbox_to_anchor=(4 / W, 104 / H), ncol=3, fontsize=5.6, frameon=False, handlelength=1.6, columnspacing=1.4, labelspacing=0.35, title="(c)", title_fontsize=5.6, alignment="left")
ax = ST.axes(fig, 131, 24, 46, 26); ST.letter(ax, "d", dx_mm=-12)
for j, (nm, f, col) in enumerate(GRP):
    v = np.concatenate([R[sd]["fr"][f(R[sd]["fr"][:, 0])] for sd in SEEDS]); g, se, L = np.median(v[:, 2]), np.median(v[:, 3]), np.median(v[:, 1])
    ax.plot([g, se], [j, j], "-", color=col, lw=1.0, zorder=2); ax.plot(g, j, "o", ms=3.5, mfc=col, mec=col, zorder=3); ax.plot(se, j, "o", ms=3.5, mfc="white", mec=col, mew=0.8, zorder=3)
    ax.text(-4.4, j, f"{L:.0f} m", fontsize=5.4, color=ST.INK2, va="center", ha="right")
ax.set_yticks(range(len(GRP))); ax.set_yticklabels([g[0] for g in GRP], fontsize=5.4); ax.set_ylim(-0.6, len(GRP) - 0.4); ax.set_xlim(-10.6, -4.2)
ax.set_xlabel("log T: ● typical segment  ○ whole fracture", fontsize=5.8, labelpad=1.5); ax.invert_yaxis()
ax.text(-4.4, -0.75, "median length", fontsize=5.0, color=ST.INK2, ha="right", va="bottom")
fig.text(4 / W, 115.5 / H, "Current model (G1, 160 m, closed edge), field-like networks 27 and 59: fracture transmissivity before stimulation (pre'),\nlength-weighted geometric mean over each fracture's segments.\nIn (c), median per log-spaced distance bin (band: 16–84 %; fractures ≥ 2 m); fault-core fractures shown at 0.02 m.",
         fontsize=6.2, color=ST.INK2, va="top")
ST.save(fig, STEM)
for sd in SEEDS:
    d = R[sd]
    for nm, f, _ in GRP:
        k = f(d["el"]) & ~d["bh"]; print(sd, nm, "median logT", round(float(np.median(d["lT"][k])), 2), "n", int(k.sum()))
    pass
