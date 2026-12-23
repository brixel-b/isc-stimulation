"""Figure (23 Dec 2026; descriptive): fracture generator vs borehole structure logs.
Logs: field_analysis/gen_v15/out (13 Dec; INJ1, INJ2, PRP1-3 televiewer picks, Terzaghi-weighted, projected on the model section):
open fractures ('Fracture'), in-section trace angle and weight w*sx, perpendicular distance to the nearest logged S1/S3 shear-zone pick;
intensity profile P32_open(d) converted to in-section P21 with the logged ratio 0.904.
Model: networks 32 and 33 as generated for M-B (GEN v13, all fractures carry flow: SEALED_IMP 0) and for v15 (GEN v15, sealed fractures
impermeable, shown: open only). Each fracture segment is classified exactly like the picks: by distance to the nearest fault-core trace and
that trace's family; core traces and boreholes excluded. Angles: model convention of concept_model._seg (direction (sin a, cos a)).
(a-c) in-section orientation, length-weighted share per 15 deg bin: background (> 2 m from a core), S1 and S3 damage zones (<= 2 m);
(d, e) in-section intensity P21 against distance to the nearest S1 / S3 core.
usage (from dfnhm/examples/field_analysis/windows): python3 fig_generator_vs_logs_v1.py -> figures_out/paper/fig_generator_vs_logs_v1.png/.pdf"""
import os, sys, json, subprocess, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_generator_vs_logs_v1"); CACHE = os.path.join(EX, "out", "generator_vs_logs_v1.json")
EDGES = [0.0, 0.5, 1.0, 2.0, 3.0, 5.0, 8.0, 12.0, 20.0]; ABIN = np.arange(0, 181, 15)
if len(sys.argv) > 1 and sys.argv[1] == "--model":          # worker: one model family, writes stats to stdout
    model = sys.argv[2]; sys.path[:0] = [WD, EX, os.path.dirname(EX)]
    import p2n_core as C
    from scipy.spatial import cKDTree
    I = C.setup_env(model, dict(M14_SHIFT=2.5, H=40.0, LINE=1), 80); out = {}
    for sd in (32, 33):
        fw = I.Forward(sd); net = fw.m.net; Z = fw.Z; X = np.asarray(net.nodes); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j)
        fid = np.asarray(net.seg_fid); bh = np.asarray(fw.S["bh"], bool); fr = net.fr; xy = np.asarray(fr.xy, float)
        core_f = np.asarray(fr.is_fault, bool); fam_f = np.array([Z.FNAMES[z][:2] if (z >= 0 and core_f[i]) else "" for i, z in enumerate(fr.zone)])
        sealed_f = np.asarray(fr.sealed, bool); core_seg = core_f[fid] & ~bh
        mid = 0.5 * (X[si] + X[sj]); ln = np.hypot(*(X[sj] - X[si]).T)
        keep = ~bh & ~core_seg & ((~sealed_f[fid]) if model == "v15" else True)
        d = {}; famseg = {}
        for fam in ("S1", "S3"):
            cs = core_seg & (fam_f[fid] == fam); d[fam] = cKDTree(mid[cs]).query(mid)[0]
        near = np.where(d["S1"] <= d["S3"], "S1", "S3"); dmin = np.minimum(d["S1"], d["S3"])
        dv = xy[fid, 2:] - xy[fid, :2]; ang = np.degrees(np.arctan2(dv[:, 0], dv[:, 1])) % 180.0
        lo, hi = X.min(0), X.max(0); g = np.stack(np.meshgrid(np.arange(lo[0], hi[0], 0.25) + 0.125, np.arange(lo[1], hi[1], 0.25) + 0.125), -1).reshape(-1, 2)
        gd = {fam: cKDTree(mid[core_seg & (fam_f[fid] == fam)]).query(g)[0] for fam in ("S1", "S3")}; gnear = np.where(gd["S1"] <= gd["S3"], "S1", "S3"); gmin = np.minimum(gd["S1"], gd["S3"])
        S = {}
        for grp, m in (("bg", keep & (dmin > 2)), ("S1", keep & (dmin <= 2) & (near == "S1")), ("S3", keep & (dmin <= 2) & (near == "S3"))):
            h, _ = np.histogram(ang[m], ABIN, weights=ln[m]); S[f"ang_{grp}"] = (h / h.sum()).tolist()
        for fam in ("S1", "S3"):
            p = []
            for a, b in zip(EDGES[:-1], EDGES[1:]):
                m = keep & (near == fam) & (dmin >= a) & (dmin < b); area = np.sum((gnear == fam) & (gmin >= a) & (gmin < b)) * 0.0625
                p.append(float(ln[m].sum() / area) if area > 0 else np.nan)
            S[f"p21_{fam}"] = p
        core_ang = {fam: float(np.median(ang[core_seg & (fam_f[fid] == fam)])) for fam in ("S1", "S3")}
        S["core_ang"] = core_ang; out[sd] = S
    print("JSON" + json.dumps(out)); sys.exit(0)
assert not os.path.exists(STEM + ".png")
if not os.path.exists(CACHE):
    M = {}
    for model in ("mb", "v15"):
        r = subprocess.run([sys.executable, __file__, "--model", model], capture_output=True, text=True, cwd=WD)
        M[model] = json.loads([l for l in r.stdout.splitlines() if l.startswith("JSON")][-1][4:])
    json.dump(M, open(CACHE, "x"), indent=1)
M = json.load(open(CACHE))
G = os.path.join(ROOT, "field_analysis", "gen_v15", "out"); D = pd.read_csv(os.path.join(G, "picks_projected.csv")); D = D[D.type == "Fracture"]
wt = (D.w * D.sx).values; L = {}
for grp, m in (("bg", D.dperp > 2), ("S1", (D.dperp <= 2) & (D.fam == "S1")), ("S3", (D.dperp <= 2) & (D.fam == "S3"))):
    h, _ = np.histogram(D.ang.values[m.values], ABIN, weights=wt[m.values]); L[f"ang_{grp}"] = h / h.sum(); L[f"n_{grp}"] = int(m.sum())
PRO = json.load(open(os.path.join(G, "gen_v15_inputs.json")))["alpha10"]["P32_vs_dperp"]; RAT = 0.904
sys.path[:0] = [os.path.join(EX, "field_analysis")]
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import isc_style as ST
ST.apply(); W, H = 180, 120; fig = ST.figure(W, H); CMB, CV15, CLOG = ST.MODEL["M-B"], ST.MODEL["v15"], ST.INK
ctr = 0.5 * (ABIN[:-1] + ABIN[1:]); TIT = dict(bg="background (> 2 m)", S1="S1 damage zone (≤ 2 m)", S3="S3 damage zone (≤ 2 m)")
for i, grp in enumerate(("bg", "S1", "S3")):
    ax = ST.axes(fig, 14 + i * 57, 70, 44, 34)
    ax.bar(ctr, L[f"ang_{grp}"], width=13, color="#d9d9d9", edgecolor="none", zorder=1)
    for mdl, col in (("mb", CMB), ("v15", CV15)):
        v = np.mean([M[mdl][s][f"ang_{grp}"] for s in ("32", "33")], 0); ax.plot(ctr, v, "-o", color=col, ms=2.2, lw=1.0, zorder=3)
    for fam, ls in (("S1", "--"), ("S3", ":")):
        ax.axvline(np.mean([M["mb"][s]["core_ang"][fam] for s in ("32", "33")]), color=ST.INK2, lw=0.7, ls=ls, zorder=2)
    ax.set_xlim(0, 180); ax.set_xticks([0, 45, 90, 135, 180]); ax.set_ylim(0, None); ax.set_xlabel("in-section trace angle (°)")
    if i == 0: ax.set_ylabel("share of trace length")
    ax.set_title(f"{TIT[grp]}\nlogs: n = {L['n_' + grp]} fractures", fontsize=6.0, loc="left", pad=2); ST.letter(ax, "abc"[i], dx_mm=-11)
dm = 0.5 * (np.array(EDGES[:-1]) + np.array(EDGES[1:]))
for i, fam in enumerate(("S1", "S3")):
    ax = ST.axes(fig, 14 + i * 57, 12, 44, 38); Lb = np.array(PRO[fam]["L"]); ok = Lb >= 1
    y = np.array(PRO[fam]["P32"]) * RAT; err = np.sqrt(np.array(PRO[fam]["P32"]) * Lb) / np.maximum(Lb, 1e-9) * RAT
    ax.errorbar(dm[ok], y[ok], yerr=err[ok], fmt="s", ms=3, color=CLOG, mfc="white", lw=0.7, capsize=1.5, zorder=4)
    for mdl, col in (("mb", CMB), ("v15", CV15)):
        v = np.nanmean([M[mdl][s][f"p21_{fam}"] for s in ("32", "33")], 0); ax.plot(dm, v, "-o", color=col, ms=2.2, lw=1.0, zorder=3)
    ax.set_xscale("log"); ax.set_xlim(0.2, 20); ax.set_ylim(0, 4.5); ax.set_xlabel(f"distance to nearest {fam} core (m)")
    if i == 0: ax.set_ylabel("in-section intensity P21 (m⁻¹)")
    ST.letter(ax, "de"[i], dx_mm=-11)
fig.legend([Line2D([], [], color="#d9d9d9", lw=5), Line2D([], [], ls="", marker="s", ms=3.5, mfc="white", mec=CLOG), Line2D([], [], color=CMB, marker="o", ms=3, lw=1),
            Line2D([], [], color=CV15, marker="o", ms=3, lw=1), Line2D([], [], color=ST.INK2, ls="--", lw=0.8), Line2D([], [], color=ST.INK2, ls=":", lw=0.8)],
           ["logs (a–c)", "logs, ± Poisson (d, e)", "M-B generator (v13), networks 32/33", "v15 generator (log-conditioned), open", "S1 core trace angle", "S3 core trace angle"],
           loc="upper left", bbox_to_anchor=(128 / W, 49 / H), ncol=1, frameon=False, fontsize=6.0, handlelength=1.8, labelspacing=0.5)
fig.text(14 / W, 116 / H, "Fracture generator vs ISC borehole structure logs (INJ1, INJ2, PRP1–3; Terzaghi-weighted, projected on the model section).",
         fontsize=6.3, color=ST.INK2, va="top")
ST.save(fig, STEM)
for mdl in M:
    print(mdl, {fam: np.round(np.nanmean([M[mdl][s][f"p21_{fam}"] for s in ("32", "33")], 0), 2).tolist() for fam in ("S1", "S3")}, "core angles", M[mdl]["32"]["core_ang"])
print("logs", {fam: np.round(np.array(PRO[fam]["P32"]) * RAT, 2).tolist() for fam in ("S1", "S3")})
for grp in ("bg", "S1", "S3"): print(grp, "logs", np.round(L[f"ang_{grp}"], 2).tolist(), "mb", np.round(np.mean([M["mb"][s][f"ang_{grp}"] for s in ("32", "33")], 0), 2).tolist())
