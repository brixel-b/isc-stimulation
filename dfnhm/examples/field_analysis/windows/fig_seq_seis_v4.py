"""fig_seq_seis_v4 (2 Jan 2027) = v3 with the (d) legend in one row at upper centre (v3 legend still touched the HS1 bar). fig_seq_seis_v3 = v2 + y headroom in (d) (the legend sat on the HS1 bar in v2). fig_seq_seis_v2 (2 Jan 2027, DESCRIPTIVE) = fig_seq_seis_v16u9_v1 with its inputs as arguments: --cal-file, --states (step
states folder holding v16u8/), --seis (seis_seq_v2 output), --seeds, --tag (model label), --suffix (file name suffix). Default: v16u10 (C1),
network 27 (the only field-like network at C1, fieldlike_v2_c1). The rest is unchanged. v1 docstring follows.
fig_seq_seis_v16u9_v1 (30 Dec 2026, DESCRIPTIVE; plan "Flow paths, critical paths, seismicity and step-by-step states on the v16u9
reference", approved 13:10): step-by-step kinematic reconstruction of the v16u9 reference (out/scen_gk9_v29_seq) with the seismicity
of each stimulation, one figure per best network (27, 218, 199).
Top: six maps, one per stimulation in field order: cumulative local opening (orange, log aperture rise > 0.1 against pre', bridges
excluded), bridges so far (dark grey) and those added at that step (black), events of that stimulation within 5 m of the section (dots,
data/seismic_catalogue_viewer.csv projected with the site model's projection), stimulated interval (star).
Bottom: per step (a) model onset speed-up after the step (median log10 t_on,pre / t_on,step over the field-responding pairs, as
signature s1) and the field value after the whole sequence; (b) cumulative bridge and opened length; (c) cumulative events and
cumulative seismic moment (M0 from MA, Hanks & Kanamori); (d) length of the bridges added at each step by distance class from the
stimulated interval relative to that stimulation's event cloud (inside <= p90, fringe <= max, beyond > max; out/seis_seq_v16u9_v1).
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B fig_seq_seis_v16u9_v1.py -> figures_out/paper/fig_seq_seis_s<seed>_v1.png"""
import os, sys, json, argparse, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
sys.path[:0] = [WD, EX, os.path.dirname(EX), os.path.join(EX, "field_analysis")]
for k, v in dict(P2N_BC="noflow", IV_T0="refit_v2", OVR_SITESEC="sitesec_v17", LINK_FILE=os.path.join(EX, "out", "link_inj2p4_v1.json")).items(): os.environ[k] = v
import p2n_core as C
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
import isc_style as ST
ap = argparse.ArgumentParser(); ap.add_argument("--cal-file", default="p2n_pp_v16u9_s2/2a_choice.json"); ap.add_argument("--states", default="scen_gk9_v30_seq/s+3.5_H20_L1")
ap.add_argument("--seis", default="seis_seq_v2_c1"); ap.add_argument("--seeds", default="27"); ap.add_argument("--tag", default="v16u10, C1"); ap.add_argument("--suffix", default="v4_c1"); A = ap.parse_args()
CAL = json.load(open(os.path.join(EX, "out", A.cal_file), encoding="utf-8")); I = C.setup_env("v16u8", CAL, 160)
SEEDS = [int(v) for v in A.seeds.split(",")]; OOP = 5.0; SQ = os.path.join(EX, "out", A.states, "v16u8")
HSC = {"HS1": "#a6761d", "HS2": "#b2182b", "HS3": "#CC79A7", "HS4": "#2e8b3a", "HS5": "#0072B2", "HS8": "#7b3294"}
cat = pd.read_csv(os.path.join(ROOT, "data", "seismic_catalogue_viewer.csv"), encoding="utf-8"); cat["M0"] = 10 ** (1.5 * cat.MA + 9.1)
STP = pd.read_csv(os.path.join(EX, "out", A.seis, "steps.csv"), encoding="utf-8"); BRG = pd.read_csv(os.path.join(EX, "out", A.seis, "bridges.csv"), encoding="utf-8")
FIELD_S1 = json.load(open(os.path.join(EX, "out", "gk9c_summary_v3.json"), encoding="utf-8"))["field"]["dDapp"]   # field onset speed-up (dDapp, as gk9c FIELD)
C0 = np.array([81.0, 88.5]); HALF = 24.0
ST.apply()
for sd in SEEDS:
    M = C.Model(I, sd); fw = M.fw; net = fw.m.net; X = np.asarray(net.nodes); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j)
    Zs = np.load(os.path.join(SQ, f"seg_{sd}.npz")); assert np.array_equal(Zs["seg_i"], si); R = json.load(open(os.path.join(SQ, f"r{sd}.json"), encoding="utf-8"))
    bh = np.asarray(Zs["bh"], bool); seg = np.stack([X[si], X[sj]], 1); order = R["seq"]["order"]; G = fw.Z.G; c0, Vt = np.array(G["c0"]), np.array(G["Vt"])
    P = cat[["x", "y", "z"]].values.astype(float); keep = np.abs((P - c0) @ Vt[2]) <= OOP; xy = fw.Z._pr(P) + fw.Z.SHIFT
    fig = ST.figure(183, 166); s = 26.0; g = 2.6; x0 = 5.0; ytop = 130.0
    br_so_far = np.zeros(len(si), bool)
    for k, h in enumerate(order):
        b = Zs[f"b_after_{h}"]; newbr = np.asarray(Zs[f"newbr_{h}"], bool) & ~bh; br_so_far |= newbr
        opened = ((np.log10(b) - np.log10(Zs["b_pre"])) > 0.1) & ~br_so_far & ~bh
        ax = ST.axes(fig, x0 + k * (s + g + 1.6), ytop, s, s); ax.set_xlim(C0[0] - HALF, C0[0] + HALF); ax.set_ylim(C0[1] - HALF, C0[1] + HALF); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values(): sp.set_color("#888888"); sp.set_linewidth(0.5)
        ax.add_collection(LineCollection(seg[~bh], colors="#e2e2e2", lw=0.25, zorder=1)); ax.add_collection(LineCollection(seg[bh], colors="#8a8a8a", lw=0.6, zorder=2))
        m = keep & (cat.hs.values == h); ax.plot(xy[m, 0], xy[m, 1], "o", ms=1.0, mfc=HSC[h], mec="none", alpha=0.55, zorder=3)
        ax.add_collection(LineCollection(seg[opened], colors="#f28e2b", lw=0.9, zorder=4))
        ax.add_collection(LineCollection(seg[br_so_far & ~newbr], colors="#666666", lw=1.4, zorder=5)); ax.add_collection(LineCollection(seg[newbr], colors="black", lw=2.0, zorder=6))
        ax.plot(*X[int(net.wells[fw.Z.INJ[h]])], marker="*", ms=6, mfc="#ffd400", mec="black", mew=0.4, zorder=7)
        st = STP[(STP.seed == sd) & (STP.hs == h)].iloc[0]
        ax.set_title(f"{k + 1}. {h} ({fw.Z.INJ[h].upper()[:4]}-{fw.Z.INJ[h][-1]})\n{int(st.n_events)} events, bridges +{st.new_bridge_len:.1f} m", fontsize=5.4, color=ST.INK, pad=1.5, linespacing=1.15)
        if k == 0:
            ax.plot([C0[0] + HALF - 7, C0[0] + HALF - 2], [C0[1] - HALF + 2.5] * 2, c=ST.INK, lw=1.0, zorder=8); ax.text(C0[0] + HALF - 4.5, C0[1] - HALF + 3.2, "5 m", ha="center", va="bottom", fontsize=5.0, color=ST.INK)
    S_ = STP[STP.seed == sd].sort_values("step"); xs = S_.step.values; lab = list(S_.hs)
    ax = ST.axes(fig, 16, 66, 70, 40); ax.plot(xs, S_.s1_like, "o-", color="#1f77b4", ms=3, lw=1.0); ax.axhline(0, color="#888888", lw=0.6)
    ax.set_xticks(xs); ax.set_xticklabels(lab, fontsize=5.4)
    ax.set_ylabel("model onset speed-up\nmedian log₁₀ t_pre / t_step", fontsize=6); ax.tick_params(labelsize=5.5); ST.letter(ax, "a", dx_mm=-13)
    ax = ST.axes(fig, 106, 66, 70, 40); cb = np.cumsum(S_.new_bridge_len.values); ax.plot(xs, cb, "s-", color="black", ms=3, lw=1.0, label="bridges (cumulative)")
    ax.plot(xs, S_.opened_len.cumsum().values, "o-", color="#f28e2b", ms=3, lw=1.0, label="local opening added (cumulative)"); ax.set_xticks(xs); ax.set_xticklabels(lab, fontsize=5.4)
    ax.set_ylabel("length (m)", fontsize=6); ax.tick_params(labelsize=5.5); ax.legend(fontsize=5.4, loc="upper left"); ST.letter(ax, "b", dx_mm=-11)
    ax = ST.axes(fig, 16, 12, 70, 36); ne = S_.n_events.cumsum().values; m0 = S_.M0_sum.cumsum().values
    ax.plot(xs, ne, "o-", color="#555555", ms=3, lw=1.0); ax.set_ylabel("cumulative events", fontsize=6); ax.tick_params(labelsize=5.5); ax.set_xticks(xs); ax.set_xticklabels(lab, fontsize=5.4)
    ax2 = ax.twinx(); ax2.plot(xs, m0, "d--", color="#7b3294", ms=3, lw=0.9); ax2.set_yscale("log"); ax2.tick_params(axis="x", labelbottom=False, bottom=False); ax2.set_ylabel("cumulative M0 (N m)", fontsize=6, color="#7b3294"); ax2.tick_params(labelsize=5.5, colors="#7b3294")
    for sp in ("top",): ax2.spines[sp].set_visible(False)
    ST.letter(ax, "c", dx_mm=-13)
    ax = ST.axes(fig, 106, 12, 70, 36); B_ = BRG[BRG.seed == sd]; bottom = np.zeros(len(xs))
    for cls, col in (("inside", "#4d9221"), ("fringe", "#e6ab02"), ("beyond", "#c51b7d")):
        v = np.array([B_[(B_.step == x) & (B_.cls == cls)].length.sum() for x in xs]); ax.bar(xs, v, bottom=bottom, color=col, width=0.6, label=cls); bottom += v
    ax.set_xticks(xs); ax.set_xticklabels(lab, fontsize=5.4); ax.set_ylabel("bridges added (m)", fontsize=6); ax.tick_params(labelsize=5.5)
    ax.set_ylim(0, 1.45 * max(bottom.max(), 1e-9))   # v3: headroom so the legend clears the bars
    ax.legend(fontsize=5.4, loc="upper center", ncol=3, title="bridge position vs event cloud", title_fontsize=5.4, columnspacing=0.8); ST.letter(ax, "d", dx_mm=-11)
    fig.text(0.5, 0.995, f"Network {sd} ({A.tag}): step-by-step reconstruction of the stimulations with their seismicity", ha="center", va="top", fontsize=7, color=ST.INK)
    h = [Line2D([], [], color="#f28e2b", lw=1.2, label="local opening so far"), Line2D([], [], color="#666666", lw=1.4, label="bridges so far"), Line2D([], [], color="black", lw=2.0, label="bridges added at this step"),
         Line2D([], [], ls="", marker="o", ms=2.5, mfc="#777777", mec="none", label="events of this stimulation (within 5 m)"), Line2D([], [], ls="", marker="*", ms=5, mfc="#ffd400", mec="black", label="stimulated interval")]
    fig.legend(handles=h, loc="lower center", ncol=5, fontsize=5.4, bbox_to_anchor=(0.5, 117.0 / 166), frameon=False, columnspacing=1.0, handletextpad=0.4)
    # Shows: Step-by-step reconstruction of one network: six maps (one per stimulation, field order) of openings, bridges and that stimulation's events, then onset speed-up, cumulative lengths, cumulative events and moment, and bridge distance class per step.
    # Changed: v4 puts the (d) legend in one row at upper centre, clear of the bars. v2 drew the v16u10 (C1) step states and seismicity steps (seis_seq_v2_c1); layout unchanged.
    # Methods:
    # 1. Step states from scen_v30_seq at C1 (+3.5/H20/line1): after each stimulation, the maximum of the GK9o2m increments of the stimulations done so far; the last step equals GK9o2m (asserted).
    # 2. Local opening: log10 aperture rise > 0.1 against pre', bridges excluded; bridges added per step from the per-stimulation K9o2 masks.
    # 3. Events within 5 m of the section plane, projected with the site model's projection; M0 = 10^(1.5 MA + 9.1).
    # 4. Onset speed-up: median log10(t_on pre / t_on step) over field-responding pairs, onsets below 20 s floored.
    # 5. Bridge class: distance from the stimulated interval against that stimulation's event reach (p90, max) in the section.
    stem = os.path.join(ROOT, "figures_out", "paper", f"fig_seq_seis_s{sd}_{A.suffix}")
    if os.environ.get("FIG_DEBUG"): print(sd, ST.check(fig)); fig.savefig(f"/tmp/{os.path.basename(stem)}.png", dpi=150)
    else: ST.save(fig, stem)
    plt.close(fig)
