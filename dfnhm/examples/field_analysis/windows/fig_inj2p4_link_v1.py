"""fig_inj2p4_link_v1 (30 Dec 2026, 08:30; Bernard 08:12 "plot two DFNs zoomed in with each fracture"): the model network around inj2p4
(network 27, v16u8, 160 m) with one candidate S3.1-S3.2 linking fracture from the INJ2 log added per panel:
(a) 23.14 m, 058/53 (the only pick inside inj2p4); (b) 23.89 m, 055/62 (0.39 m below the bottom packer).
Each candidate is drawn through its log position along its in-section trace, between the model S3.1 and S3.2 traces (T-junction, no crossing).
Drawing only: the candidates are NOT in any model run.
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B fig_inj2p4_link_v1.py -> figures_out/paper/fig_inj2p4_link_v1.png"""
import os, sys, json, numpy as np
for k, v in dict(P2N_BC="noflow", OVR_SITESEC="sitesec_v16", IV_T0="refit_v2").items(): os.environ[k] = v
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
sys.path[:0] = [WD, EX, os.path.dirname(EX), os.path.join(EX, "field_analysis")]
import p2n_core as C
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"), encoding="utf-8")); I = C.setup_env("v16u8", CAL, 160)
import concept_model_v15 as CM
CAP = {}; _bd = CM.build
def _wb(*a, **k): m, info = _bd(*a, **k); CAP["pop"] = np.asarray(info["pop"]); return m, info
CM.build = _wb
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
import isc_style as ST

SD = 27
M = C.Model(I, SD); fw = M.fw; net = fw.m.net; si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j); nodes = np.asarray(net.nodes, float)
Z = np.load(os.path.join(EX, "out", "scen_gk9_v28", "v16u8", f"seg_{SD}.npz")); assert np.array_equal(Z["seg_i"], si) and np.array_equal(Z["seg_j"], sj)
pop = CAP["pop"]; fid = np.asarray(net.seg_fid); zone = np.asarray(net.fr.zone)
G = json.load(open(os.path.join(ROOT, "dfnhm", "field", "site_geom.json"), encoding="utf-8")); c0 = np.array(G["c0"]); V = np.array(G["Vt"])
# site_geom section frame -> model frame: translation checked on two intervals
off = nodes[net.wells["inj2p4"]] - np.array(G["intervals"]["inj2p4"])
chk = nodes[net.wells["inj1p4"]] - np.array(G["intervals"]["inj1p4"]); assert np.allclose(off, chk, atol=0.01), (off, chk)   # well nodes snapped to the mesh: agree to ~1 mm
P2 = lambda P: np.array([(P - c0) @ V[1], -(P - c0) @ V[0]]) + off; D2 = lambda d: np.array([d @ V[1], -d @ V[0]])
top, bot = np.array([59.551, 103.988, 18.041]), np.array([58.878, 105.269, 16.66]); u = (bot - top) / 2.0   # INJ2.P4 21.5-23.5 m
pt = lambda z: P2(top + (z - 21.5) * u); u2 = D2(u) / np.linalg.norm(D2(u))
def trace(dd, dip):
    dd, dip = np.radians(dd), np.radians(dip); n = np.array([np.sin(dip) * np.sin(dd), np.sin(dip) * np.cos(dd), np.cos(dip)])
    t = D2(np.cross(n, V[2])); return t / np.linalg.norm(t)
FT = {k: (np.array(G["faults"][k]["c"]) + off, np.array(G["faults"][k]["t"])) for k in ("S3.1", "S3.2")}
def link(z, dd, dip):
    p = pt(z); t = trace(dd, dip); s = {k: np.linalg.solve(np.c_[t, -tf], c - p)[0] for k, (c, tf) in FT.items()}
    return p, p + s["S3.2"] * t, p + s["S3.1"] * t, s
CAND = [("a", 23.14, 58.04, 52.57, "23.14 m, 058/53 (inside inj2p4)"), ("b", 23.89, 55.43, 61.84, "23.89 m, 055/62 (0.39 m below inj2p4)")]
PICKS = [(20.29, "S3.1"), (24.96, "S3.2")]
for _, z, dd, dip, lab in CAND:
    p, a, b, s = link(z, dd, dip); print(lab, "length S3.2->S3.1 %.2f m" % np.hypot(*(b - a)), {k: round(float(v), 2) for k, v in s.items()})

cx, cy = nodes[net.wells["inj2p4"]]; H = 7.0; X0, X1, Y0, Y1 = cx - H, cx + H, cy - H, cy + H
mid = 0.5 * (nodes[si] + nodes[sj]); inb = (mid[:, 0] > X0 - 2) & (mid[:, 0] < X1 + 2) & (mid[:, 1] > Y0 - 2) & (mid[:, 1] < Y1 + 2)
cls = np.array([str(pop[f]) for f in fid]); core_nm = np.array([fw.Z.FNAMES[zone[f]] if cls[k] == "core" else "" for k, f in enumerate(fid)])
GREY, DMG = "#a9a9a9", "#8fc79a"

# Shows: Model network 27 around inj2p4 (14 m window), two panels: (a) log fracture 23.14 m and (b) 23.89 m added as a link between the S3.1 and S3.2 cores.
# Changed: labels moved inside the panels (layout check), candidate named in the panel corner instead of a leader line, S3 labels along their traces.
# Methods:
# 1. Network 27 of the v16u8 model (160 m domain) rebuilt as in the critical-bond analyses; fractures drawn as model segments by type (background, damage zone, S3/S1 fault cores).
# 2. INJ2 borehole and the inj2p4 interval (21.5-23.5 m) from data/ISC_interval_coordinates.csv, projected into the model section with dfnhm/field/site_geom.json.
# 3. Candidate linking fractures from the INJ2 log picks (field_analysis/gen_v15/out/picks_projected.csv): their plane is cut with the section plane to give the trace direction.
# 4. Each candidate is drawn through its log position from the model S3.2 trace to the model S3.1 trace (T-junction, ending on both cores); it is not part of any model run.
# 5. Log picks of the S3.1 and S3.2 shear zones (20.29 m, 24.96 m) are marked on the borehole.
def inside(c, t, f, m=1.0):
    """point at fraction f of the part of line c + s t that lies inside the window shrunk by m."""
    ss = np.linspace(-60, 60, 24001); P = c[None, :] + ss[:, None] * t[None, :]
    ok = (P[:, 0] > X0 + m) & (P[:, 0] < X1 - m) & (P[:, 1] > Y0 + m) & (P[:, 1] < Y1 - m); s_ = ss[ok]
    return c + (s_.min() + f * (s_.max() - s_.min())) * t
ST.apply(); fig = ST.figure(183, 100)
for i, (lt, z, dd, dip, lab) in enumerate(CAND):
    ax = ST.axes(fig, 14 + i * 88, 21, 72, 72)
    for m_, col, lw, zo in ((cls == "background", GREY, 0.45, 1), (cls == "damage", DMG, 0.55, 2)):
        m_ = m_ & inb; ax.add_collection(LineCollection(np.stack([nodes[si[m_]], nodes[sj[m_]]], 1), colors=col, linewidths=lw, zorder=zo))
    for fam in ("S1", "S3"):
        m_ = (cls == "core") & np.char.startswith(core_nm.astype(str), fam) & inb
        if m_.any(): ax.add_collection(LineCollection(np.stack([nodes[si[m_]], nodes[sj[m_]]], 1), colors=ST.FAULT[fam], linewidths=1.6, zorder=3))
    b0, b1 = pt(14.0), pt(31.0); ax.plot([b0[0], b1[0]], [b0[1], b1[1]], color=ST.INK, lw=0.8, zorder=4)
    i0, i1 = pt(21.5), pt(23.5); ax.plot([i0[0], i1[0]], [i0[1], i1[1]], color=ST.INK, lw=3.2, solid_capstyle="butt", zorder=5)
    for zp, nm in PICKS:
        q = pt(zp); ax.plot(*q, marker="^", ms=4.5, mfc=ST.FAULT["S3"], mec="white", mew=0.5, zorder=7, ls="none")
    p, a, b, s = link(z, dd, dip)
    ax.plot([a[0], b[0]], [a[1], b[1]], color=ST.POST, lw=1.8, zorder=6, solid_capstyle="round")
    ax.plot(*p, marker="o", ms=4, mfc=ST.POST, mec="white", mew=0.5, zorder=8, ls="none")
    ax.text(X1 - 0.4, Y1 - 0.4, f"candidate: {lab.split(' (')[0]}", fontsize=6, color=ST.POST, ha="right", va="top", zorder=9,
            bbox=dict(facecolor="white", edgecolor="none", alpha=0.9, pad=1.0))
    ax.text(*(i1 + np.array([-0.5, 0.15])), "inj2p4", fontsize=6, color=ST.INK, ha="right", va="center", zorder=9, bbox=dict(facecolor="white", edgecolor="none", alpha=0.9, pad=0.6))
    q = inside(pt(21.5), u2, 0.06); ax.text(*(q + np.array([0.35, 0.0])), "INJ2", fontsize=6, color=ST.INK, ha="left", va="center", zorder=9, bbox=dict(facecolor="white", edgecolor="none", alpha=0.9, pad=0.6))
    for k, (c, tf) in FT.items():
        q = inside(c, tf, 0.78 if k == "S3.1" else 0.18, m=1.2); rot = np.degrees(np.arctan2(tf[1], tf[0])); rot = rot - 180 if rot > 90 else rot
        ax.text(*q, k, fontsize=6.5, color=ST.FAULT["S3"], fontweight="bold", ha="center", va="center", rotation=rot, rotation_mode="anchor", zorder=9,
                bbox=dict(facecolor="white", edgecolor="none", alpha=0.9, pad=0.6))
    ax.set_xlim(X0, X1); ax.set_ylim(Y0, Y1); ax.set_aspect("equal"); ax.set_xlabel("section x (m)")
    if i == 0: ax.set_ylabel("section y (m)")
    ST.letter(ax, lt, dx_mm=-12 if i == 0 else -6)
from matplotlib.lines import Line2D
h = [Line2D([], [], color=GREY, lw=0.8), Line2D([], [], color=DMG, lw=0.8), Line2D([], [], color=ST.FAULT["S3"], lw=1.6), Line2D([], [], color=ST.FAULT["S1"], lw=1.6),
     Line2D([], [], color=ST.POST, lw=1.8, marker="o", ms=3.5, mec="white"), Line2D([], [], color="none", marker="^", mfc=ST.FAULT["S3"], mec="white", ms=4.5),
     Line2D([], [], color=ST.INK, lw=3.2)]
fig.legend(h, ["background fracture", "damage-zone fracture", "S3 fault core (model)", "S1 fault core (model)", "candidate linking fracture (log pick, not in model runs)",
               "S3 shear-zone log pick", "inj2p4 interval"], loc="lower center", ncol=4, bbox_to_anchor=(0.5, 0.0), handlelength=2.2, columnspacing=1.2, fontsize=5.8)
stem = os.path.join(ROOT, "figures_out", "paper", "fig_inj2p4_link_v1")
if os.environ.get("FIG_DEBUG"): print(ST.check(fig)); fig.savefig("/tmp/fig_inj2p4_debug.png", dpi=200)
else: ST.save(fig, stem)
plt.close(fig)
