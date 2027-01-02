"""fig_seq_verify_v12 (2 Jan 2027): writes fig_seq_verify_v12_c1 = v11 with the lower limit of d from the data (v11 cut the HS3 range). fig_seq_verify_v11: writes fig_seq_verify_v11_c1: v10 redrawn on the v16u10 reference (C1, +3.5/H20/line1), pooled over all 9
networks (Bernard 12:58). Inputs: seq_steps_summary_v2_c1.json (a-c), verify_transient_v2_c1 (d), verify_seq_v3_c1 (e, f). y limits of a-c from the
data; 9 network symbols in f. Network 87 INJ1-3 before HS5 is isolated (verify_seq_amend1): its row is empty in e-f. v10 docstring follows.
fig_seq_verify_v10 (31 Dec 2026): writes fig_seq_verify_v9: v8 (117 mm) with panel d pooled over the 4 networks (median and range per stimulation) and event totals without spaces. (v7: model lines stop short of the field diamond; v6: steps change at each stimulation), fig_seq_verify_v4 20 % narrower (146 mm, same 174 mm height) with an
ordinal x axis (before, HS2, HS4, HS5, HS3, HS8, HS1, after) in place of the broken date axis; same data and panels, all six panels aligned."""
import numpy as np, pandas as pd, json, sys, pathlib, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
R = str(pathlib.Path(__file__).resolve().parents[4]); sys.path[:0] = [R, R + "/dfnhm/examples/field_analysis"]; import isc_style as ST
O = R + "/dfnhm/examples/out"
J = json.load(open(O + "/seq_steps_summary_v2_c1.json", encoding="utf-8")); M = pd.read_csv(O + "/verify_seq_v3_c1/metrics.csv"); P = pd.read_csv(O + "/verify_seq_v3_c1/pathways.csv")
MT = pd.read_csv(O + "/verify_transient_v2_c1/metrics.csv")
EV = pd.read_csv(R + "/data/seismic_catalogue_viewer.csv", parse_dates=["time_utc"]); NT = len(EV); FR = 0.85
STIM = [("HS2", "2017-02-08"), ("HS4", "2017-02-09"), ("HS5", "2017-02-10"), ("HS3", "2017-02-13"), ("HS8", "2017-02-14"), ("HS1", "2017-02-15")]
ORDER = [h for h, _ in STIM]; KS = [f"after_{h}" for h in ORDER]; NETS = J["networks"]
NEV = [int((EV.time_utc.values <= np.datetime64(d_ + "T23:59")).sum()) for _, d_ in STIM]   # cumulative events by the end of each stimulation day
med = {k: J["steps"][k]["median"] for k in KS}; ci = {k: J["steps"][k]["ci"] for k in KS}; pn = {k: np.array(J["steps"][k]["per_network"]) for k in KS}
FV, FCI = J["field"]["median"], J["field"]["ci"]; i27 = NETS.index(27)
XC = np.arange(8); XE = np.r_[XC, 7.22]; ext = lambda a: np.r_[a, a[-1]]; XH = XC[1:7]; XLAB = ["before"] + ORDER + ["after"]; XLIM = (-0.55, 7.65)
ST.apply(); WF, HF = 117, 174; fig = ST.figure(WF, HF); FS_LEG = 5.4
X0 = 16; W = 66; XL = X0 + W + 2.5
def ax_(y0, h):
    a = ST.axes(fig, X0, y0, W, h); a.set_xlim(*XLIM); a.set_xticks(XC); a.set_xticklabels([]); return a
_v = lambda j: np.r_[[pn[k][:, j] for k in KS], [ci[k][j] for k in KS], [FCI[j]], [[FV[j], 0.0]]].ravel(); _pad = lambda a: (np.nanmin(a) - 0.08 * np.ptp(a[np.isfinite(a)]), np.nanmax(a) + 0.08 * np.ptp(a[np.isfinite(a)]))
LIMS = [_pad(np.concatenate([np.ravel(x) for x in ([pn[k][:, j] for k in KS] + [ci[k][j] for k in KS] + [FCI[j], [FV[j], 0.0]])])) for j in range(3)]; LAB = ["\u0394log T", "\u0394log S", "\u0394log D"]; H3 = 23; Y = [140, 112, 84]
for j in range(3):
    ax = ax_(Y[j], H3); ax.set_ylim(*LIMS[j]); ax.axhline(0, c=ST.SPC, lw=0.5)
    ev = np.r_[0, NEV, NT] / NT; ax.fill_between(XE, 0, ext(ev) * FR, step="post", transform=ax.get_xaxis_transform(), color="#e4e4e4", alpha=0.75, lw=0, zorder=1)
    ax.step(XE, ext(ev) * FR, where="post", transform=ax.get_xaxis_transform(), color="#c4c4c4", lw=0.5, zorder=1)
    if j == 0:
        for x_, n_ in zip(XH, NEV): ax.text(x_, 1.03, f"{n_}", transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=5.0, color=ST.INK2)
    lo_r = np.r_[0, [pn[k][:, j].min() for k in KS], pn[KS[-1]][:, j].min()]; hi_r = np.r_[0, [pn[k][:, j].max() for k in KS], pn[KS[-1]][:, j].max()]
    ax.fill_between(XE, ext(lo_r), ext(hi_r), step="post", color="#2a6fdb", alpha=0.13, lw=0, zorder=2)
    y27 = np.r_[0, [pn[k][i27, j] for k in KS], pn[KS[-1]][i27, j]]
    ax.step(np.r_[XC - 0.13, 7.22], ext(y27), where="post", color="#5a5a5a", lw=0.7, zorder=3); ax.plot(XC - 0.13, y27, ls="", marker="o", ms=2.6, mfc="white", mec="#5a5a5a", mew=0.7, zorder=4)
    y = np.r_[0, [med[k][j] for k in KS], med[KS[-1]][j]]; lo = np.r_[0, [ci[k][j][0] for k in KS], ci[KS[-1]][j][0]]; hi = np.r_[0, [ci[k][j][1] for k in KS], ci[KS[-1]][j][1]]
    ax.step(np.r_[XC + 0.08, 7.22], ext(y), where="post", color="#2a6fdb", lw=1.2, zorder=3); ax.errorbar(XC + 0.08, y, yerr=[y - lo, hi - y], fmt="none", ecolor="#2a6fdb", elinewidth=0.55, capsize=1.1, zorder=3)
    ax.plot(XC + 0.08, y, ls="", marker="s", ms=2.6, mfc="white", mec="#2a6fdb", mew=0.8, zorder=4)
    ax.errorbar([7.43], [FV[j]], yerr=[[FV[j] - FCI[j][0]], [FCI[j][1] - FV[j]]], fmt="none", ecolor="#111111", elinewidth=0.7, capsize=1.4, zorder=4); ax.plot([7.43], [FV[j]], marker="D", ms=3.6, c="#111111", ls="", zorder=5)
    ax.set_ylabel(LAB[j], fontsize=6.6); ST.letter(ax, "abc"[j], dx_mm=-14, dy_mm=1.0)
MK = dict(zip(NETS, ["o", "s", "^", "D", "v", "P", "X", "<", ">"])); DX = dict(zip(NETS, np.linspace(-0.34, 0.34, len(NETS)))); HM = 20; YD, YE, YF = 57, 32, 7
d = ax_(YD, HM); A_ = MT[MT.state == "after"]; B_ = MT[MT.state == "before"]; ga = A_.groupby("hs").spearman.median(); gb = B_.groupby("hs").spearman.median()
d.axhline(0.714, color="#9a9a9a", lw=0.5, ls=(0, (2, 2)))
for x0, G_, col, mw in ((-0.15, B_, "#8c8c8c", 1.0), (0.15, A_, ST.POST, 1.3)):
    g_ = G_.groupby("hs").spearman; lo_, md_, hi_ = g_.min().reindex(ORDER).values, g_.median().reindex(ORDER).values, g_.max().reindex(ORDER).values
    d.vlines(XH + x0, lo_, hi_, color=col, lw=mw); d.plot(XH + x0, md_, ls="none", marker="o", ms=3.2, color=col, mec="white" if col == ST.POST else col, mew=0.4)
d.axhline(0, color="#bbbbbb", lw=0.5); d.set_ylim(min(-0.2, float(MT.spearman.min()) - 0.06), 1.05); d.set_yticks([0, 0.5, 1])
d.set_ylabel("rank corr.,\nfield vs model", fontsize=6.3); ST.letter(d, "d", dx_mm=-14, dy_mm=1.0)
e = ax_(YE, HM); gm = M.groupby("hs").mean(numeric_only=True); bot = np.zeros(6)
for col_, cl in (("share_inside", "#4d9221"), ("share_fringe", "#c7e9b4"), ("share_beyond", "#d6604d")):
    v = np.nan_to_num(np.array([gm.loc[h, col_] for h in ORDER])); e.bar(XH, v, width=0.55, bottom=bot, color=cl); bot += v
for h, s in {"HS5": "S3.2 \u2713\nS1.1 \u2717", "HS8": "S1.0 \u2713\nS3.1 \u2717"}.items(): e.text(XH[ORDER.index(h)], 1.04, s, ha="center", va="bottom", fontsize=5.0, color="#444444", linespacing=1.1)
e.set_ylim(0, 1.5); e.set_yticks([0, 0.5, 1]); e.set_ylabel("changed\nlength share", fontsize=6.3); ST.letter(e, "e", dx_mm=-14, dy_mm=1.0)
f = ax_(YF, HM)
for sd in NETS:
    q = P[P.seed == sd].pivot(index="hs", columns="state", values="wp_bottleneck_med")
    for x_, h in zip(XH, ORDER):
        if h not in q.index: continue
        xx = x_ + DX[sd]; f.plot([xx, xx], [q.loc[h, "before"], q.loc[h, "after"]], color="#999999", lw=0.7)
        f.plot([xx], [q.loc[h, "before"]], marker=MK[sd], ms=2.8, mfc="white", mec="#666666", mew=0.6, ls="none"); f.plot([xx], [q.loc[h, "after"]], marker=MK[sd], ms=2.8, color=ST.POST, ls="none")
f.set_ylabel("weakest link\nlog T", fontsize=6.3); ST.letter(f, "f", dx_mm=-14, dy_mm=1.0)
f.set_xticklabels(XLAB, fontsize=5.8)
for tl, h in zip(f.get_xticklabels(), XLAB): tl.set_color(ST.HSC[h] if h in ST.HSC and h != "HS1" else ("#c46a9b" if h == "HS1" else ST.INK2 if hasattr(ST, "INK2") else "black"))
LK = dict(loc="upper left", fontsize=FS_LEG, frameon=False, handlelength=1.6, handletextpad=0.6, borderaxespad=0, borderpad=0, labelspacing=0.45)
def leg(h, l, ytop_mm, **kw): fig.legend(h, l, bbox_to_anchor=(XL / WF, ytop_mm / HF), **{**LK, **kw})
leg([Line2D([], [], color="#2a6fdb", lw=1.2, marker="s", ms=2.6, mfc="white"), Patch(fc="#2a6fdb", alpha=0.13, lw=0), Line2D([], [], color="#5a5a5a", lw=0.7, marker="o", ms=2.6, mfc="white"),
     Line2D([], [], ls="none", marker="D", color="#111111", ms=3.6), Patch(fc="#e4e4e4", ec="#c4c4c4", lw=0.5)],
    ["model, median of\n9 networks\n(95 % interval)", "range of network\nmedians", "network 27", "field, Jan \u2192 Mar\n(95 % interval)", "cumulative events\n(totals above a)"], Y[0] + H3)
leg([Line2D([], [], color=ST.POST, lw=1.3, marker="o", ms=3.2, mec="white", mew=0.4), Line2D([], [], color="#8c8c8c", lw=1.0, marker="o", ms=3.2), Line2D([], [], color="#9a9a9a", lw=0.5, ls=(0, (2, 2)))],
    ["state after step:\nmedian and range\nof 9 networks", "state before step", "one-sided p = 0.05\n(n = 7)"], YD + HM + 1)
leg([Patch(fc="#4d9221"), Patch(fc="#c7e9b4"), Patch(fc="#d6604d")], ["inside reach (p90)", "fringe (p90\u2013max)", "beyond reach"], YE + HM + 1)
fig.text(XL / WF, (YE + HM - 11.5) / HF, "\u2713 / \u2717 fault zone straddled\nby lasting strain changed\n/ not changed by the step", fontsize=FS_LEG, va="top", color=ST.INK2, linespacing=1.25)
leg([Line2D([], [], ls="none", marker="o", ms=3, mfc="white", mec="#666666"), Line2D([], [], ls="none", marker="o", ms=3, color=ST.POST)], ["before the step", "after the step"], YF + HM + 1)
leg([Line2D([], [], ls="none", marker=MK[s], ms=3, mfc="white", mec="#333333") for s in NETS], [f"{s}" for s in NETS], YF + HM - 9, ncols=3, columnspacing=0.5, title="network", title_fontsize=FS_LEG, alignment="left", handlelength=1.0, handletextpad=0.4)
# Shows: Step-by-step reconstruction on the v16u10 (C1) reference, ordinal axis (before, six stimulations, after): a-c pooled median cross-hole dlog T, S, D over 9 networks with field after all six; d rank correlation field vs transient model; e changed length vs seismic reach; f weakest links.
# Changed: v12 sets the lower limit of d from the data. v11 drew the C1 reference pooled over 9 networks (v10: C0, 4 field-like networks); y limits of a-c from the data; 9 network symbols in f.
# Methods:
# 1. a-c: seq_steps_summary_v2_c1 (medians over pairs pooled over the 9 networks, two-stage bootstrap over networks then sources; band = range of network medians; field by bootstrap over sources); grey = cumulative catalogue events by the end of each stimulation day, as a share of all events.
# 2. d: verify_transient_v2_c1: 1 mL/min unit response at the monitoring intervals (TR-BDF2, QC gated), superposed over the day's measured flow in 60 s bins; largest net rise over the injection periods; Spearman against the field's, per network, state after (and before) each step; median and range over 9 networks.
# 3. e: verify_seq_v3_c1: mean share of the changed length by in-plane distance from the source vs the stimulation's event reach; strain straddles from fbg_allhs_v1.
# 4. f: widest path on log T to each responding interval; median of the weakest links, each network (network 87, INJ1-3 before HS5: isolated, not drawn).
ST.save(fig, R + "/figures_out/paper/fig_seq_verify_v12_c1")
