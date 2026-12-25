"""Figure (25 Dec 2026, descriptive; Bernard 11:22; procedure abl_bb_prereg.md part B): how the 125 passing networks differ in structure
before stimulation (pre'), field-like (9, blue; network 27 black) vs other (116, grey). Metrics from out/structure_v1.json; field-like from
out/routes_v1.json. Row 1: (a) flow-backbone length from INJ1-1 (|q|/Q >= 1e-3), (b) L90 from INJ1-1 (share of flowing length carrying 90 % of
the flow; low = channelled), (c) S3 share of the INJ1-4 backbone, (d) S3-S1 constriction: median pair bottleneck log T* between the S3 and S1
intervals, (e) sealed fracture length and (f) damage-zone fracture length within 10 m of the stimulated intervals; title: Mann-Whitney p.
Row 2 (g-k): pre' flow backbone from INJ1-1 for network 27, the two field-like and two other networks closest to their group's median backbone length.
v2: example maps narrower so panel k is not cut at the right edge; rows closer; same data.
usage (from dfnhm/examples/field_analysis/windows): python3 fig_structure_v2.py -> figures_out/paper/fig_structure_v2.png/.pdf"""
import os, sys, json, numpy as np, pandas as pd
from scipy.stats import mannwhitneyu, spearmanr
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_structure_v2"); assert not os.path.exists(STEM + ".png")
os.environ["P2N_BC"] = "noflow"; sys.path[:0] = [WD, EX, os.path.dirname(EX), os.path.join(EX, "field_analysis")]
S = pd.json_normalize(json.load(open(os.path.join(EX, "out", "structure_v1.json"))), sep="_")
R = pd.DataFrame(json.load(open(os.path.join(EX, "out", "routes_v1.json")))["networks"])[["ens", "seed", "field_like", "dS", "dDapp"]]
T = S.merge(R, on=["ens", "seed"]); is27 = (T.ens == "first") & (T.seed == 27); FL = T.field_like
MET = [("inj1p1_L_bb", "backbone length\nfrom INJ1-1 (m)"), ("inj1p1_L90", "L90 from INJ1-1\n(low = channelled)"), ("inj1p4_share_S3", "S3 share of the\nINJ1-4 backbone"),
       ("T_S3S1_median", "S3–S1 constriction\nmedian log T* (m²/s)"), ("sealed_len_10m", "sealed fractures\n≤ 10 m of intervals (m)"), ("dz_len_10m", "damage-zone fractures\n≤ 10 m of intervals (m)")]
STAT = {}
for k, _ in MET:
    v = T[k].astype(float); ok = np.isfinite(v)
    STAT[k] = dict(fl=float(v[FL & ok].median()), other=float(v[~FL & ok].median()), p=float(mannwhitneyu(v[FL & ok], v[~FL & ok]).pvalue), v27=float(v[is27].iloc[0]),
                   rho_dS=float(spearmanr(v[ok], T.dS[ok])[0]), rho_dA=float(spearmanr(v[ok & np.isfinite(T.dDapp)], T.dDapp[ok & np.isfinite(T.dDapp)])[0]))
    print(k, {a: round(b, 3) for a, b in STAT[k].items()})
# example networks
def closest(mask):
    v = T.inj1p1_L_bb[mask]; return list(T[mask].iloc[np.argsort(np.abs(v - v.median()).values)[:2]][["ens", "seed"]].itertuples(index=False, name=None))
EXS = [("first", 27)] + closest(FL & ~is27) + closest(~FL); print("examples", EXS)
import p2n_core as C
from dfnhm.backbone import analyse
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"))); I = C.setup_env("v16u8", CAL, 160); MAPS = []
for ens, sd in EXS:
    M = C.Model(I, sd); fw = M.fw; net = fw.m.net; Zm = fw.Z; X = np.asarray(net.nodes); lo, hi = X.min(0), X.max(0)
    edge = np.where((np.abs(X - lo) < 1e-6).any(1) | (np.abs(X - hi) < 1e-6).any(1))[0]; type(net).outer_nodes = property(lambda self: edge)
    d = "scen_k9_v18" if ens == "first" else "scen_e1_v24"; Z = np.load(os.path.join(EX, "out", d, "v16u8", f"seg_{sd}.npz"))
    si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j); assert np.array_equal(si, Z["seg_i"]); bh = np.asarray(fw.S["bh"], bool)
    fid = np.asarray(net.seg_fid); zone = np.asarray(net.fr.zone)[fid]; FN = list(Zm.FNAMES); zs = np.array([FN[z][:2] if 0 <= z < len(FN) else "bg" for z in zone])
    A = analyse(fw.m, Z["b_pre"], mode="radial", well="inj1p1"); q = np.abs(A["field"]["q"]) / abs(A["Q"]); q[~A["field"]["live"]] = 0
    MAPS.append(dict(ens=ens, sd=sd, SEG=np.stack([X[si], X[sj]], 1), bh=bh, zs=zs, q=q, src=X[net.wells["inj1p1"]], fl=bool(T.field_like[(T.ens == ens) & (T.seed == sd)].iloc[0])))
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import LogNorm
import isc_style as ST
CG, CB, C27, CZ = "#b5b5b5", "#2a6fdb", "#111111", dict(S1="#e66101", S3="#2e8b3a", bg="#7a7a7a")
ST.apply(); W, H = 180, 126; fig = ST.figure(W, H); rng = np.random.default_rng(3)
for j, (k, lab) in enumerate(MET):
    ax = ST.axes(fig, 12 + j * 28.5, 70, 19, 40); v = T[k].astype(float)
    for g, (m, c, s_) in enumerate(((~FL, CG, 6), (FL & ~is27, CB, 12))):
        x = g + rng.uniform(-0.22, 0.22, int(m.sum())); ax.scatter(x, v[m], s=s_, c=c, lw=0, zorder=2)
        ax.plot([g - 0.3, g + 0.3], [np.nanmedian(v[m | (is27 if g else False)])] * 2, c="#333333", lw=1.0, zorder=3)
    ax.scatter([1 + 0.25], v[is27], s=20, c=C27, ec="white", lw=0.4, zorder=4); ax.annotate("27", (1.25, float(v[is27].iloc[0])), xytext=(3, 0), textcoords="offset points", fontsize=5.2, va="center", fontweight="bold")
    ax.set_xlim(-0.6, 1.75); ax.set_xticks([0, 1]); ax.set_xticklabels(["other", "field-\nlike"], fontsize=5.4); ax.tick_params(axis="y", labelsize=5.4)
    ax.set_title(f"{lab}\np = {STAT[k]['p']:.2f}", fontsize=5.6, pad=2.5); ST.letter(ax, "abcdef"[j], dx_mm=-7.0, dy_mm=8.5)
c0 = np.array([82.0, 92.5]); XL = (c0[0] - 30.5, c0[0] + 30.5); YL = (c0[1] - 30.5, c0[1] + 30.5); nF = LogNorm(1e-3, 1.0); s = 32.4
for j, Mp in enumerate(MAPS):
    ax = ST.axes(fig, 3 + j * (s + 2.9), 18, s, s); ax.set_xlim(XL); ax.set_ylim(YL); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
    SEG, bh, zs, q = Mp["SEG"], Mp["bh"], Mp["zs"], Mp["q"]; ax.add_collection(LineCollection(SEG[~bh], colors="#efefef", lw=0.2, zorder=1)); ax.add_collection(LineCollection(SEG[bh], colors="#555555", lw=0.4, zorder=2))
    m = (q >= 1e-3) & ~bh
    for z in ("bg", "S1", "S3"):
        mm = m & (zs == z); ax.add_collection(LineCollection(SEG[mm], colors=CZ[z], lw=0.25 + 0.9 * (np.log10(np.clip(q[mm], 1e-3, 1)) + 3) / 3, zorder=3))
    ax.plot(*Mp["src"][:2], "*", ms=5, mfc="#e6550d", mec="#222222", mew=0.4, zorder=5)
    ttl = "network 27" if Mp["sd"] == 27 else f"{'field-like' if Mp['fl'] else 'other'} E1 {Mp['sd']}"
    ax.set_title(ttl, fontsize=5.8, pad=2.5, color=C27 if Mp["sd"] == 27 else (CB if Mp["fl"] else "#555555")); ST.letter(ax, "ghijk"[j], dx_mm=-0.5, dy_mm=1.0)
from matplotlib.lines import Line2D
fig.legend(handles=[Line2D([], [], c=CZ["S1"], lw=1, label="backbone in S1"), Line2D([], [], c=CZ["S3"], lw=1, label="backbone in S3"), Line2D([], [], c=CZ["bg"], lw=1, label="backbone in background fractures"),
                    Line2D([], [], ls="", marker="*", ms=5, mfc="#e6550d", mec="#222222", label="INJ1-1"), Line2D([], [], ls="", marker="o", ms=4, mfc=CB, mec="none", label="field-like network"),
                    Line2D([], [], ls="", marker="o", ms=3, mfc=CG, mec="none", label="other network")], loc="lower left", bbox_to_anchor=(4 / W, 7.5 / H), ncol=6, fontsize=5.4, frameon=False, handlelength=1.4, columnspacing=1.0)
fig.text(4 / W, 0.8 / H, "All 125 passing networks before stimulation (pre', sealed fractures closed). Bars: group medians. g-k: flow backbone (|q|/Q ≥ 1e-3, width by flow share) from INJ1-1 to the\n160 m edge; examples = network 27 and the two networks of each group closest to the group median backbone length. View 61 m × 61 m.", fontsize=5.3, color=ST.INK2, va="bottom")
ST.save(fig, STEM); json.dump(dict(stats=STAT, examples=EXS), open(os.path.join(EX, "out", "structure_stats_v2.json"), "x"), indent=1)
