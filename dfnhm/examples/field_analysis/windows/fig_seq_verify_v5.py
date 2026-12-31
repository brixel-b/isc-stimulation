"""fig_seq_verify_v5 (31 Dec 2026): writes fig_seq_verify_v4 (v3 with gaps between a-c and the event totals moved above a), a tighter, publication version of fig_seq_verify_v2 (same data and panels).
Changes: no figure title or footnote (caption carries them); 52 mm less height; one legend per panel group, aligned with its panels;
network markers keyed once (d, f); strain ticks and the p = 0.05 line keyed in the legends; smallest text 5 pt."""
import numpy as np, pandas as pd, json, sys, datetime as dt, pathlib, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.transforms import blended_transform_factory as BT
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
R = str(pathlib.Path(__file__).resolve().parents[4]); sys.path[:0] = [R, R + "/dfnhm/examples/field_analysis"]; import isc_style as ST
O = R + "/dfnhm/examples/out"
J = json.load(open(O + "/seq_v16u9_dates_v1.json", encoding="utf-8")); M = pd.read_csv(O + "/verify_seq_v1/metrics.csv"); P = pd.read_csv(O + "/verify_seq_v1/pathways.csv")
MT = pd.read_csv(O + "/verify_transient_v1/metrics.csv")
EV = pd.read_csv(R + "/data/seismic_catalogue_viewer.csv", parse_dates=["time_utc"]).sort_values("time_utc"); NT = len(EV); TE = [t.to_pydatetime() for t in EV.time_utc]; CN = np.arange(1, NT + 1); FR = 0.85
D = lambda m, d, h=0: dt.datetime(2017, m, d, h); STIM = [("HS2", D(2, 8, 18)), ("HS4", D(2, 9, 18)), ("HS5", D(2, 10, 18)), ("HS3", D(2, 13, 18)), ("HS8", D(2, 14, 18)), ("HS1", D(2, 15, 18))]
ORDER = [h for h, _ in STIM]; TD = dict(STIM); TPRE, TPOST = D(1, 15, 12), D(3, 11, 12); KS = [f"after_{h}" for h in ORDER]; NETS = J["networks"]
med = {k: J["steps"][k]["median"] for k in KS}; ci = {k: J["steps"][k]["ci"] for k in KS}; pn = {k: np.array(J["steps"][k]["per_network"]) for k in KS}
FV, FCI = J["field"]["median"], J["field"]["ci"]; i27 = NETS.index(27)
SEGS = [(D(1, 13, 12), D(1, 17, 12)), (D(2, 7, 12), D(2, 16, 12)), (D(3, 9, 12), D(3, 13, 12))]; WSEG = [11.0, 96.0, 11.0]; GAP = 1.6; X0 = 20; XL = X0 + sum(WSEG) + 2 * GAP + 2.5
ST.apply(); WF, HF = 183, 174; fig = ST.figure(WF, HF); FS_LEG = 5.4
LIMS = [(-0.05, 0.66), (-0.30, 0.08), (-0.06, 0.80)]; LAB = ["\u0394log T", "\u0394log S", "\u0394log D"]
def seg_axes(y0, h):
    axs = []; xx = X0
    for si, (a_, b_) in enumerate(SEGS):
        ax = ST.axes(fig, xx, y0, WSEG[si], h); axs.append(ax); xx += WSEG[si] + GAP; ax.set_xlim(a_, b_)
        ax.set_xticks([td for _, td in STIM] if si == 1 else [TPRE if si == 0 else TPOST]); ax.set_xticklabels([])
        if si > 0: ax.set_yticklabels([]); ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0)
        if si < 2: ax.spines["right"].set_visible(False)
    for k_ in range(2):
        for ax_, xs_ in ((axs[k_], 1.0), (axs[k_ + 1], 0.0)):
            sc = 0.012 * WSEG[1] / WSEG[k_ if xs_ == 1.0 else k_ + 1]; ax_.plot([xs_ - sc, xs_ + sc], [-0.03, 0.03], transform=ax_.transAxes, color=ST.SPC, lw=0.7, clip_on=False)
    return axs
H3 = 23; Y = [143, 116, 89]
for j in range(3):
    axs = seg_axes(Y[j], H3)
    for si, ax in enumerate(axs):
        ax.set_ylim(*LIMS[j]); ax.axhline(0, c=ST.SPC, lw=0.5); trb = BT(ax.transData, ax.transAxes); a_, b_ = SEGS[si]
        if si == 1:
            tt_e = [a_] + TE + [b_]; yy_e = np.r_[0, CN, NT] / NT * FR; ax.fill_between(tt_e, 0, yy_e, step="post", transform=trb, color="#e4e4e4", alpha=0.75, lw=0, zorder=1); ax.step(tt_e, yy_e, where="post", transform=trb, color="#c4c4c4", lw=0.5, zorder=1)
            if j == 0:
                for h, td in STIM:
                    n_ = int((EV.time_utc.values <= np.datetime64(td.replace(hour=23, minute=59))).sum()); ax.text(td, 1.03, f"{n_:,}".replace(",", " "), transform=trb, ha="center", va="bottom", fontsize=5.0, color=ST.INK2, zorder=2)
        elif si == 2:
            ax.fill_between([a_, b_], 0, FR, transform=trb, color="#e4e4e4", alpha=0.75, lw=0, zorder=1); ax.plot([a_, b_], [FR, FR], transform=trb, color="#c4c4c4", lw=0.5, zorder=1)
        t = [TPRE] + [td for _, td in STIM] + [TPOST]
        lo_r = np.r_[0, [pn[k][:, j].min() for k in KS], pn[KS[-1]][:, j].min(), pn[KS[-1]][:, j].min()]; hi_r = np.r_[0, [pn[k][:, j].max() for k in KS], pn[KS[-1]][:, j].max(), pn[KS[-1]][:, j].max()]
        ax.fill_between(t + [SEGS[2][1]], lo_r, hi_r, step="post", color="#2a6fdb", alpha=0.13, lw=0, zorder=2)
        y27 = np.r_[0, [pn[k][i27, j] for k in KS], pn[KS[-1]][i27, j]]; tt = [x - dt.timedelta(hours=2.5) for x in t]
        ax.step(tt, y27, where="post", color="#5a5a5a", lw=0.7, zorder=3); ax.plot(tt, y27, ls="", marker="o", ms=2.6, mfc="white", mec="#5a5a5a", mew=0.7, zorder=4)
        y = np.r_[0, [med[k][j] for k in KS], med[KS[-1]][j]]; lo = np.r_[0, [ci[k][j][0] for k in KS], ci[KS[-1]][j][0]]; hi = np.r_[0, [ci[k][j][1] for k in KS], ci[KS[-1]][j][1]]; tt = [x + dt.timedelta(hours=2.5) for x in t]
        ax.step(tt, y, where="post", color="#2a6fdb", lw=1.2, zorder=3); ax.errorbar(tt, y, yerr=[y - lo, hi - y], fmt="none", ecolor="#2a6fdb", elinewidth=0.55, capsize=1.1, zorder=3)
        ax.plot(tt, y, ls="", marker="s", ms=2.6, mfc="white", mec="#2a6fdb", mew=0.8, zorder=4)
        if si == 2:
            tf = TPOST + dt.timedelta(hours=20); ax.errorbar([tf], [FV[j]], yerr=[[FV[j] - FCI[j][0]], [FCI[j][1] - FV[j]]], fmt="none", ecolor="#111111", elinewidth=0.7, capsize=1.4, zorder=4); ax.plot([tf], [FV[j]], marker="D", ms=3.6, c="#111111", ls="", zorder=5)
        if j == 2 and si != 1: ax.set_xticklabels(["before\n15 Jan" if si == 0 else "after\n11 Mar"], fontsize=5.4)
    axs[0].set_ylabel(LAB[j], fontsize=6.6); ST.letter(axs[0], "abc"[j], dx_mm=-15, dy_mm=1.0)
MK = {27: "o", 199: "s", 218: "^", 247: "D"}; dxh = {27: -5, 199: -1.7, 218: 1.7, 247: 5}
def mid_ax(y0, h): ax = ST.axes(fig, X0 + WSEG[0] + GAP, y0, WSEG[1], h); ax.set_xlim(*SEGS[1]); ax.set_xticks([td for _, td in STIM]); ax.set_xticklabels([]); return ax
HM = 20; YD, YE, YF = 57, 32, 8
d = mid_ax(YD, HM); A_ = MT[MT.state == "after"]; B_ = MT[MT.state == "before"]; ga = A_.groupby("hs").spearman.median(); gb = B_.groupby("hs").spearman.median()
d.axhline(0.714, color="#9a9a9a", lw=0.5, ls=(0, (2, 2)))
for sd in NETS:
    q = A_[A_.seed == sd].set_index("hs"); d.plot([TD[h] + dt.timedelta(hours=dxh[sd]) for h in ORDER], [q.loc[h, "spearman"] for h in ORDER], ls="none", marker=MK[sd], ms=3, mfc="white", mec="#333333", mew=0.6)
d.plot([TD[h] - dt.timedelta(hours=10) for h in ORDER], [gb.loc[h] for h in ORDER], ls="none", marker="_", ms=6, mew=1.2, color="#8c8c8c")
d.plot([TD[h] for h in ORDER], [ga.loc[h] for h in ORDER], ls="none", marker="_", ms=11, mew=1.6, color=ST.POST); d.axhline(0, color="#bbbbbb", lw=0.5); d.set_ylim(-0.2, 1.05); d.set_yticks([0, 0.5, 1])
d.set_ylabel("rank corr.,\nfield vs model", fontsize=6.3); ST.letter(d, "d", dx_mm=-15, dy_mm=1.0)
e = mid_ax(YE, HM); gm = M.groupby("hs").mean(numeric_only=True); bot = np.zeros(6); wbar = dt.timedelta(hours=14)
for col_, cl in (("share_inside", "#4d9221"), ("share_fringe", "#c7e9b4"), ("share_beyond", "#d6604d")):
    v = np.nan_to_num(np.array([gm.loc[h, col_] for h in ORDER])); e.bar([TD[h] for h in ORDER], v, width=wbar, bottom=bot, color=cl); bot += v
zl = {"HS5": "S3.2 \u2713  S1.1 \u2717", "HS8": "S1.0 \u2713  S3.1 \u2717"}
for h, s in zl.items(): e.text(TD[h], 1.04, s, ha="center", va="bottom", fontsize=5.0, color="#444444")
e.set_ylim(0, 1.3); e.set_yticks([0, 0.5, 1]); e.set_ylabel("changed\nlength share", fontsize=6.3); ST.letter(e, "e", dx_mm=-15, dy_mm=1.0)
f = mid_ax(YF, HM)
for sd in NETS:
    q = P[P.seed == sd].pivot(index="hs", columns="state", values="wp_bottleneck_med")
    for h in ORDER:
        x_ = TD[h] + dt.timedelta(hours=dxh[sd]); f.plot([x_, x_], [q.loc[h, "before"], q.loc[h, "after"]], color="#999999", lw=0.7)
        f.plot([x_], [q.loc[h, "before"]], marker=MK[sd], ms=2.8, mfc="white", mec="#666666", mew=0.6, ls="none"); f.plot([x_], [q.loc[h, "after"]], marker=MK[sd], ms=2.8, color=ST.POST, ls="none")
f.set_ylabel("weakest link\nlog T", fontsize=6.3); ST.letter(f, "f", dx_mm=-15, dy_mm=1.0)
f.set_xticklabels([f"{h}\n{td.day} Feb" for h, td in STIM], fontsize=5.6)
for tl, (h, _) in zip(f.get_xticklabels(), STIM): tl.set_color(ST.HSC[h] if h != "HS1" else "#c46a9b")
LK = dict(loc="upper left", fontsize=FS_LEG, frameon=False, handlelength=1.6, handletextpad=0.6, borderaxespad=0, borderpad=0, labelspacing=0.45)
def leg(h, l, ytop_mm, **kw): fig.legend(h, l, bbox_to_anchor=(XL / WF, ytop_mm / HF), **{**LK, **kw})
leg([Line2D([], [], color="#2a6fdb", lw=1.2, marker="s", ms=2.6, mfc="white"), Patch(fc="#2a6fdb", alpha=0.13, lw=0), Line2D([], [], color="#5a5a5a", lw=0.7, marker="o", ms=2.6, mfc="white"),
     Line2D([], [], ls="none", marker="D", color="#111111", ms=3.6), Patch(fc="#e4e4e4", ec="#c4c4c4", lw=0.5)],
    ["model, median of 4 field-like\nnetworks (95 % interval)", "range of network medians", "network 27", "field, Jan \u2192 Mar (95 % int.)", "cumulative events\n(totals above a)"], Y[0] + H3)
leg([Line2D([], [], ls="none", marker=MK[s], ms=3, mfc="white", mec="#333333") for s in NETS], [f"network {s}" for s in NETS], YD + HM + 1, ncols=2, columnspacing=0.8)
leg([Line2D([], [], ls="none", marker="_", ms=10, mew=1.6, color=ST.POST), Line2D([], [], ls="none", marker="_", ms=6, mew=1.2, color="#8c8c8c"), Line2D([], [], color="#9a9a9a", lw=0.5, ls=(0, (2, 2)))],
    ["median, state after step", "median, state before step", "one-sided p = 0.05 (n = 7)"], YD + HM - 6.5)
leg([Patch(fc="#4d9221"), Patch(fc="#c7e9b4"), Patch(fc="#d6604d")], ["inside seismic reach (p90)", "fringe (p90 to max)", "beyond"], YE + HM + 1)
fig.text(XL / WF, (YE + HM - 11.5) / HF, "\u2713 / \u2717  fault zone straddled by\nlasting strain changed / not\nchanged by the step", fontsize=FS_LEG, va="top", color=ST.INK2, linespacing=1.25)
leg([Line2D([], [], ls="none", marker="o", ms=3, mfc="white", mec="#666666"), Line2D([], [], ls="none", marker="o", ms=3, color=ST.POST)], ["before the step", "after the step"], YF + HM + 1)
# Shows: Step-by-step reconstruction on the v16u9 reference (a-c: median cross-hole dlog T, dlog S, dlog D after each stimulation, field after all six) and its verification (d: rank correlation of the largest net rise, field vs transient model; e: changed length vs seismic reach; f: weakest links). d medians 0.43-0.88 after the step, nearly the same before it.
# Changed: gaps between a, b and c; event totals above panel a, clear of the error bars; 174 mm high. Earlier: tighter layout (was 222 mm); no figure title or footnote; legends grouped beside their panels, network markers keyed once, strain ticks and p = 0.05 line in the legend; shorter axis labels; smallest text 5 pt. Same data and panels.
# Methods:
# 1. a-c: seq_v16u9_dates_v1 (medians over pairs pooled over networks 27, 199, 218, 247, two-stage bootstrap; band = range of network medians; field by bootstrap over sources).
# 2. d: verify_transient_v1: 1 mL/min unit response at the 7 monitoring intervals in the model (TR-BDF2, QC gated), superposed over the day's measured flow in 60 s bins; largest net rise over the injection periods (screen v4 rule); Spearman against the field's largest net rise, per network, state after (and before) each step.
# 3. e: mean share of the length whose aperture rose > 1 % or became a bridge, by in-plane distance from the source vs the stimulation's event reach; strain straddles from fbg_allhs_v1.
# 4. f: widest path on log T to each responding interval; median of the weakest links, each network.
ST.save(fig, "fig_seq_verify_v4")
import shutil; shutil.copy("fig_seq_verify_v4.png", R + "/figures_out/paper/fig_seq_verify_v4.png")
