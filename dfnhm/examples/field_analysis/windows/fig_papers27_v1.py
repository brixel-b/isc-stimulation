"""Figure (25 Dec 2026, descriptive; Bernard 11:43; definitions in the running log before computing): linking Villiger et al. (2021, GJI; HS4)
and Krietsch et al. (2020, GRL; HS5) with the kinematic DFN reconstruction of network 27.
(a) HS4: located HS4 events projected on the model section (|out-of-plane| <= 5 m), coloured by time since the first event, with the HS4 bridge
    (yellow) from INJ1-4 to PRP1-3. (b) HS5: HS5 events coloured by injection cycle (C1-C2 grey, C3 blue, C4 red; cycles from the injection
    pressure, see log), the second bridge (yellow, to PRP1-2) and Krietsch's monitoring intervals P1 = PRP2-1, P2 = PRP1-2, P3 = INJ2-1.
(c) Model: change of the steady flow share from INJ1-3 when the second bridge is added (K9o:HS4 -> K9o:HS4+HS3).
(d) Pressure transmission from INJ1-3 to P1-P3: field peak interval pressure / injection pressure in C3 and C4 (Krietsch et al. 2020) and the
    model steady normalised pressure (p - p0)/dp before (K9o:HS4) and after the second bridge (K9o:HS4+HS3). Model = post-stimulation apertures,
    field = transient peaks during injection: compare directions only.
(e) Repeat cross-hole tests on the network-27 bridge targets: field vs model (K9o vs pre') dlog S and onset-based dlog D_app.
usage (from dfnhm/examples/field_analysis/windows): python3 fig_papers27_v1.py /tmp/hs_x -> figures_out/paper/fig_papers27_v1.png/.pdf"""
import os, sys, glob, json, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_papers27_v1"); assert not os.path.exists(STEM + ".png"); SRC = sys.argv[1]
os.environ["P2N_BC"] = "noflow"; sys.path[:0] = [WD, EX, os.path.dirname(EX), os.path.join(EX, "field_analysis")]
import p2n_core as C
from dfnhm.backbone import steady_field
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"))); I = C.setup_env("v16u8", CAL, 160)
M = C.Model(I, 27); fw = M.fw; net = fw.m.net; Zm = fw.Z; X = np.asarray(net.nodes); lo, hi = X.min(0), X.max(0)
edge = np.where((np.abs(X - lo) < 1e-6).any(1) | (np.abs(X - hi) < 1e-6).any(1))[0]; type(net).outer_nodes = property(lambda self: edge)
Z = np.load(os.path.join(EX, "out", "scen_k9abl_v20", "v16u8", "seg_27.npz")); R = json.load(open(os.path.join(EX, "out", "scen_k9abl_v20", "v16u8", "r27.json")))
si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j); assert np.array_equal(si, Z["seg_i"]); bh = np.asarray(fw.S["bh"], bool); SEG = np.stack([X[si], X[sj]], 1)
fid = np.asarray(net.seg_fid); zone = np.asarray(net.fr.zone)[fid]; isf = np.asarray(net.fr.is_fault, bool)[fid]; FN = list(Zm.FNAMES)
zs = np.array([FN[z][:2] if 0 <= z < len(FN) else "bg" for z in zone])
lb = lambda k: np.log10(Z[f"b_{k}"]); BR4 = (lb("K9o:HS4") - lb("pre")) > 0.3; BR3 = (lb("K9o:HS4+HS3") - lb("K9o:HS4")) > 0.3
# events projected on the section (as field_bridges_v1)
G = Zm.G; c0g, Vt = np.array(G["c0"]), np.array(G["Vt"]); E = pd.read_csv(os.path.join(ROOT, "data", "seismic_catalogue_viewer.csv"), parse_dates=["time_utc"])
P3 = E[["x", "y", "z"]].values; E["oop"] = np.abs((P3 - c0g) @ Vt[2]); xy = Zm._pr(P3) + Zm.SHIFT; E["X"], E["Y"] = xy[:, 0], xy[:, 1]; E = E[E.oop <= 5.0]
# HS5 cycles from the injection pressure (log amendment 25 Dec ~13:20)
d = pd.read_csv(glob.glob(f"{SRC}/HS5/HS5/Injection_protocol/*.dat")[0]); t = d.time_datenum.values; Pi = d.Injection_Pressure_MPa.values
idx = np.where(Pi > 1.0)[0]; gp = np.where(np.diff(t[idx]) * 1440 > 10)[0]; st = [idx[0]] + [idx[g + 1] for g in gp]; en = [idx[g] for g in gp] + [idx[-1]]
CY = [(t[s], t[e]) for s, e in zip(st, en) if Pi[s:e + 1].max() >= 2.0]; assert len(CY) == 4, CY
e5 = E[E.hs == "HS5"].copy(); dn = e5.time_utc.map(pd.Timestamp.toordinal).values + 366 + (e5.time_utc.dt.hour * 3600 + e5.time_utc.dt.minute * 60 + e5.time_utc.dt.second).values / 86400.0
e5["cy"] = [next((k + 1 for k, (a_, b_) in enumerate(CY) if a_ - 1e-4 <= v <= b_ + 5 / 1440), 0) for v in dn]; print("HS5 events per cycle", e5.cy.value_counts().sort_index().to_dict())
e4 = E[E.hs == "HS4"].copy(); e4["tm"] = (e4.time_utc - e4.time_utc.min()).dt.total_seconds() / 3600
# model pressure transmission and flow share
def pnorm(k, well, obs):
    f = steady_field(fw.m, Z[f"b_{k}"], "radial", well); p0 = fw.m.p0; return {o: float((f["p"][net.wells[o]] - p0) / 1e4) for o in obs}, f
OBS5 = ["prp2p1", "prp1p2", "inj2p1"]; PB, fB = pnorm("K9o:HS4", "inj1p3", OBS5); PA, fA = pnorm("K9o:HS4+HS3", "inj1p3", OBS5)
P4b, _ = pnorm("pre", "inj1p4", ["prp1p2", "prp1p3"]); P4a, _ = pnorm("K9o:HS4", "inj1p4", ["prp1p2", "prp1p3"])
print("INJ1-3 -> P1,P2,P3 before/after second bridge", PB, PA); print("INJ1-4 -> PRP1-2, PRP1-3 pre / after HS4 bridge", P4b, P4a)
qB, qA = np.abs(fB["q"]) / abs(fB["Q"]), np.abs(fA["q"]) / abs(fA["Q"])
# per-pair field vs model
W = pd.read_csv(os.path.join(EX, "out", "windows", "pairs.csv")).set_index(["source", "obs"]); O = pd.read_csv(os.path.join(EX, "out", "onset", "pairs.csv")).set_index(["source", "obs"])
PAIRS = [("inj1p4", "prp1p2"), ("inj1p4", "prp1p3")]; s0, sK = R["states"]["pre"], R["states"]["K9o"]
FV = [(float(W.loc[p, "logS_post"] - W.loc[p, "logS_pre"]), float(O.loc[p, "dlog_ton"])) for p in PAIRS]
MV = [(sK[f"{a}>{b}"]["logS"] - s0[f"{a}>{b}"]["logS"], float(np.log10(s0[f"{a}>{b}"]["ton_on"] / sK[f"{a}>{b}"]["ton_on"]))) for a, b in PAIRS]
print("pairs field", FV, "model", MV)
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import Normalize, TwoSlopeNorm, LinearSegmentedColormap
from matplotlib.lines import Line2D
import isc_style as ST
CZ = dict(S1="#e66101", S3="#2e8b3a"); c0 = np.array([82.0, 92.5]); XL = (c0[0] - 22.5, c0[0] + 22.5); YL = (64.0, 109.0)
CC = {0: "#cfcfcf", 1: "#bdbdbd", 2: "#9e9e9e", 3: "#2a6fdb", 4: "#d7301f"}
ST.apply(); W_, H_ = 180, 150; fig = ST.figure(W_, H_); s = 53.0; gx = 5.5; x0s = [4.0, 4.0 + s + gx, 4.0 + 2 * (s + gx)]; yA = 84.0
def base(ax, faults=True):
    ax.set_xlim(XL); ax.set_ylim(YL); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
    ax.add_collection(LineCollection(SEG[~bh], colors="#eeeeee", lw=0.25, zorder=1)); ax.add_collection(LineCollection(SEG[bh], colors="#555555", lw=0.5, zorder=2))
    if faults:
        for z in ("S1", "S3"): ax.add_collection(LineCollection(SEG[(zs == z) & isf & ~bh], colors=CZ[z], lw=1.0, alpha=0.8, zorder=2))
def bridge(ax, m): ax.add_collection(LineCollection(SEG[m], colors="#111111", lw=2.8, zorder=6, capstyle="round")); ax.add_collection(LineCollection(SEG[m], colors="#ffd92f", lw=1.5, zorder=7, capstyle="round"))
def iv(ax, w, lab, mk="o", dx=1.2, dy=1.0, ha="left"):
    p = X[net.wells[w]]; ax.plot(*p[:2], mk, ms=4.2 if mk == "o" else 6.5, mfc="white" if mk == "o" else "#e6550d", mec="#222222", mew=0.6, zorder=8)
    ax.text(p[0] + dx, p[1] + dy, lab, fontsize=5.4, ha=ha, zorder=9, bbox=dict(fc="white", ec="none", pad=0.2, alpha=0.85))
a = ST.axes(fig, x0s[0], yA, s, s); base(a); tn = Normalize(0, e4.tm.max())
a.scatter(e4.X, e4.Y, s=1.4, c=plt.cm.Purples(0.35 + 0.65 * tn(e4.tm.values)), lw=0, zorder=4, rasterized=True); bridge(a, BR4)
iv(a, "inj1p4", "INJ1-4 (HS4)", "*", 1.4, -2.6); iv(a, "prp1p3", "PRP1-3", "o", -1.2, 1.0, "right"); iv(a, "prp1p2", "PRP1-2", "o", -1.2, 1.0, "right")
a.set_title(f"HS4 (Villiger et al. 2021): {len(e4)} events\nand the model HS4 bridge", fontsize=6.2, pad=3); ST.letter(a, "a", dx_mm=-1.0, dy_mm=1.5)
b = ST.axes(fig, x0s[1], yA, s, s); base(b)
for k in (1, 2, 0, 3, 4):
    q = e5[e5.cy == k]; b.scatter(q.X, q.Y, s=2.0 if k >= 3 else 1.4, c=CC[k], lw=0, zorder=4 if k < 3 else 5, rasterized=True)
bridge(b, BR3); iv(b, "inj1p3", "INJ1-3 (HS5)", "*", 1.4, -2.6); iv(b, "prp2p1", "P1 = PRP2-1", "o", 1.2, -3.0); iv(b, "prp1p2", "P2 = PRP1-2", "o", 1.2, 1.0); iv(b, "inj2p1", "P3 = INJ2-1", "o", -1.2, 1.0, "right")
b.set_title(f"HS5 (Krietsch et al. 2020): {len(e5)} events\nby cycle and the model second bridge", fontsize=6.2, pad=3); ST.letter(b, "b", dx_mm=-1.0, dy_mm=1.5)
b.legend(handles=[Line2D([], [], ls="", marker="o", ms=3, mfc=CC[2], mec="none", label="C1-C2"), Line2D([], [], ls="", marker="o", ms=3, mfc=CC[3], mec="none", label="C3 (main)"),
                  Line2D([], [], ls="", marker="o", ms=3, mfc=CC[4], mec="none", label="C4")], loc="upper right", fontsize=5.0, frameon=True, framealpha=0.9, edgecolor="none", handletextpad=0.1, borderpad=0.3)
c = ST.axes(fig, x0s[2], yA, s, s); base(c, faults=False); m = ((qB >= 1e-3) | (qA >= 1e-3)) & ~bh
dl = np.log10(np.clip(qA[m], 1e-6, None) / np.clip(qB[m], 1e-6, None)); o = np.argsort(np.abs(dl))
cmD = LinearSegmentedColormap.from_list("d", ["#2166ac", "#92c5de", "#e6e6e6", "#f4a582", "#b2182b"]); nD = Normalize(-1.5, 1.5)
c.add_collection(LineCollection(SEG[m][o], colors=cmD(nD(np.clip(dl[o], -1.5, 1.5))), lw=0.4 + 0.9 * np.clip(np.abs(dl[o]), 0, 1.5) / 1.5, zorder=3)); bridge(c, BR3)
iv(c, "inj1p3", "INJ1-3", "*", 1.4, -2.6); iv(c, "prp2p1", "P1", "o", 1.2, -3.0); iv(c, "prp1p2", "P2", "o", 1.2, 1.0); iv(c, "inj2p1", "P3", "o", -1.2, 1.0, "right")
c.set_title("model: flow-share change from INJ1-3\nwhen the second bridge opens", fontsize=6.2, pad=3); ST.letter(c, "c", dx_mm=-1.0, dy_mm=1.5)
cb = ST.axes(fig, x0s[2] + 6, yA - 6.5, s - 12, 1.8); bar = fig.colorbar(plt.cm.ScalarMappable(nD, cmD), cax=cb, orientation="horizontal", extend="both")
bar.ax.tick_params(labelsize=5.2); bar.outline.set_edgecolor(ST.SPC); bar.set_label("log$_{10}$(flow share after / before)", fontsize=5.4, labelpad=1)
# (d) pressure transmission
dax = ST.axes(fig, 16, 16, 74, 46); lab = ["P1\nPRP2-1", "P2\nPRP1-2", "P3\nINJ2-1"]; xx = np.arange(3); w = 0.19
FIELD = dict(C3=[0.74, 0.19, 0.06], C4=[0.09, 0.68, 0.32])
dax.bar(xx - 1.5 * w, FIELD["C3"], w, color="#9ecae1", ec="#2a6fdb", lw=0.6, label="field C3 (main)"); dax.bar(xx - 0.5 * w, FIELD["C4"], w, color="#fcbba1", ec="#d7301f", lw=0.6, label="field C4")
dax.bar(xx + 0.5 * w, [PB[o] for o in OBS5], w, color="white", ec="#555555", lw=0.8, hatch="////", label="model before 2nd bridge"); dax.bar(xx + 1.5 * w, [PA[o] for o in OBS5], w, color="#555555", ec="#333333", lw=0.6, label="model after 2nd bridge")
dax.set_xticks(xx); dax.set_xticklabels(lab, fontsize=5.6); dax.set_ylabel("pressure at interval / injection"); dax.set_ylim(0, 1.0); dax.set_yticks([0, 0.2, 0.4, 0.6, 0.8]); dax.axhline(0, c=ST.SPC, lw=0.5)
dax.legend(loc="upper right", fontsize=5.0, frameon=False, ncol=1, handlelength=1.2); dax.set_title("pressure transmission from INJ1-3 (HS5)", fontsize=6.0, pad=3); ST.letter(dax, "d", dx_mm=-12, dy_mm=1.5)
# (e) per pair
eax = ST.axes(fig, 112, 16, 62, 46); xx = np.arange(2); w = 0.2; cols = ("#222222", "#2a6fdb")
for j, (nm, k) in enumerate((("Δlog S", 0), ("Δlog D$_{app}$ (onsets)", 1))):
    eax.bar(xx + (2 * j - 1.5) * w, [v[k] for v in FV], w, color=cols[j], alpha=0.85, lw=0, label=f"field {nm}")
    eax.bar(xx + (2 * j - 0.5) * w, [v[k] for v in MV], w, color="white", ec=cols[j], lw=0.9, hatch="////", label=f"model 27 {nm}")
eax.axhline(0, c=ST.SPC, lw=0.6); eax.set_xticks(xx); eax.set_xticklabels(["INJ1-4 → PRP1-2", "INJ1-4 → PRP1-3"], fontsize=5.6); eax.set_ylabel("change after the six stimulations")
eax.set_ylim(-0.42, 0.42); eax.legend(loc="lower left", fontsize=5.0, frameon=False, ncol=2, handlelength=1.2, columnspacing=0.8)
eax.set_title("repeat cross-hole tests on the bridge targets", fontsize=6.0, pad=3); ST.letter(eax, "e", dx_mm=-12, dy_mm=1.5)
fig.text(4 / W_, 1.0 / H_, "Network 27, section view 45 m × 45 m. Bridges: best-placed ≤ 5 m reactivated sealed fractures; HS4 bridge (a), second bridge placed after HS5 following the seismicity (b, c). Events within 5 m of\n"
         "the section. d: field = peak interval pressure / peak injection pressure during HS5 (Krietsch et al. 2020); model = steady normalised pressure with post-stimulation apertures; compare directions only.", fontsize=5.0, color=ST.INK2, va="bottom")
ST.save(fig, STEM)
