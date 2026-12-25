"""Figure (25 Dec 2026, descriptive; Bernard 10:44): DFN view of network 27 next to the 8 field-like networks of ensemble E1.
Each panel: model section (61 m x 61 m around the array), all fractures light grey, fault-zone traces and damage-zone fractures (S1 orange,
S3 green), boreholes dark grey, the K9o bridges (yellow, black edge; best-placed <= 5 m per stimulation) labelled with the stimulation that
placed them, stimulated intervals (stars) of those stimulations and the bridge targets (white circles). Title: final-state per-network medians
(dlog T, dlog S, onset-based dlog D_app) relative to pre'. Network 27 from out/scen_k9abl_v20; the 8 from the local runs out/scen_seq_e1_v20
(+ v20b for 231; bridges of 194 and 231 differ from the server run, see running log 25 Dec ~10:45). Bridges per stimulation = segments whose
aperture rises by > 0.3 log between consecutive cumulative states.
v2: each label placed at its bridge's largest connected piece (v1: centroid of all pieces, which fell between pieces for HS1 in a).
usage (from dfnhm/examples/field_analysis/windows): python3 fig_dfn27_vs_e1_v2.py -> figures_out/paper/fig_dfn27_vs_e1_v2.png/.pdf"""
import os, sys, json, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_dfn27_vs_e1_v2"); assert not os.path.exists(STEM + ".png")
os.environ["P2N_BC"] = "noflow"; sys.path[:0] = [WD, EX, os.path.dirname(EX), os.path.join(EX, "field_analysis")]
import p2n_core as C
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"))); I = C.setup_env("v16u8", CAL, 160)
ORD = ["HS2", "HS4", "HS5", "HS3", "HS8", "HS1"]
O = pd.read_csv(os.path.join(EX, "out", "onset", "pairs.csv")); O = O[np.isfinite(O.dlog_ton)]; FO = [f"{a}>{b}" for a, b in zip(O.source, O.obs)]
SC = {int(l.split()[0]): l.split()[1].split(",") for l in open(os.path.join(WD, "seq_e1_scen.txt")) if l.strip()}
def finals(r):
    p0, st = r["states"]["pre"], r["states"]["K9o"]; c = [p for p in p0 if "logT" in p0[p] and "logT" in st.get(p, {})]
    t = np.array([st[p]["logT"] - p0[p]["logT"] for p in c]); s = np.array([st[p]["logS"] - p0[p]["logS"] for p in c]); on = []
    for p in FO:
        a, b = p0.get(p, {}).get("ton_on"), st.get(p, {}).get("ton_on")
        if a and b and np.isfinite(a) and np.isfinite(b) and a > 0 and b > 0 and not (a <= 20 and b <= 20): on.append(np.log10(a / b))
    return float(np.median(t)), float(np.median(s)), float(np.median(on))
NETS = []
for sd in [27] + sorted(SC):
    if sd == 27:
        Z = np.load(os.path.join(EX, "out", "scen_k9abl_v20", "v16u8", "seg_27.npz")); r = json.load(open(os.path.join(EX, "out", "scen_k9abl_v20", "v16u8", "r27.json")))
        seq = [("HS4", "b_K9o:HS4"), ("HS3", "b_K9o:HS4+HS3"), ("HS1", "b_K9o")]
    else:
        Z = np.load(os.path.join(EX, "out", "scen_seq_e1_v20", "v16u8", f"seg_{sd}.npz")); r = json.load(open(os.path.join(EX, "out", "scen_seq_e1_v20", "v16u8", f"r{sd}.json")))
        full = [h for h in ORD if r["seal"]["k9"].get(h, {}).get("target")]
        seq = [(h, "b_K9o" if i == len(full) - 1 else "b_K9o:" + "+".join(full[:i + 1])) for i, h in enumerate(full)]
        if sd == 231: seq = [(h, k) for h, k in seq if k in Z.files]   # 'K9o:HS4+HS3' state not in this npz: HS3 and HS8 bridges shown together under K9o
    M = C.Model(I, sd); fw = M.fw; net = fw.m.net; Zm = fw.Z; X = np.asarray(net.nodes); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j)
    assert np.array_equal(si, Z["seg_i"]); bh = np.asarray(fw.S["bh"], bool); SEG = np.stack([X[si], X[sj]], 1)
    fid = np.asarray(net.seg_fid); zone = np.asarray(net.fr.zone)[fid]; isf = np.asarray(net.fr.is_fault, bool)[fid]; FN = list(Zm.FNAMES)
    zs = np.array([FN[z][:2] if 0 <= z < len(FN) else "bg" for z in zone])
    prev = np.log10(Z["b_pre"]); BR = []
    for h, k in seq:
        cur = np.log10(Z[k]); m = (cur - prev) > 0.3; prev = cur
        if m.any(): BR.append((h if not (sd == 231 and k == "b_K9o") else "HS3+HS8", m, r["seal"]["k9"].get(h, {}).get("target")))
    tgt = {h: r["seal"]["k9"][h]["target"] for h in ORD if r["seal"]["k9"].get(h, {}).get("target")}
    NETS.append(dict(sd=sd, SEG=SEG, bh=bh, zs=zs, isf=isf, BR=BR, tgt=tgt, X=X, wells=dict(net.wells), XY=Zm.XY, INJ=Zm.INJ, L=float(r["seal"]["k9_length"]), F=finals(r)))
    print(sd, "bridges", [(b[0], int(b[1].sum())) for b in BR], "L %.1f" % NETS[-1]["L"], "final dT dS dDapp", np.round(NETS[-1]["F"], 3))
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
import isc_style as ST
CZ = dict(S1="#e66101", S3="#2e8b3a"); c0 = np.array([82.0, 92.5]); XL = (c0[0] - 30.5, c0[0] + 30.5); YL = (c0[1] - 30.5, c0[1] + 30.5)
ST.apply(); W, H = 180, 214; fig = ST.figure(W, H); s = 53.0; gx = 5.5; x0s = [4.0, 4.0 + s + gx, 4.0 + 2 * (s + gx)]; rows = [148.0, 84.0, 20.0]
for n_, N in enumerate(NETS):
    a = ST.axes(fig, x0s[n_ % 3], rows[n_ // 3], s, s); a.set_xlim(XL); a.set_ylim(YL); a.set_aspect("equal"); a.set_xticks([]); a.set_yticks([])
    SEG, bh, zs, isf = N["SEG"], N["bh"], N["zs"], N["isf"]
    a.add_collection(LineCollection(SEG[~bh], colors="#ececec", lw=0.25, zorder=1)); a.add_collection(LineCollection(SEG[bh], colors="#555555", lw=0.5, zorder=2))
    for z in ("S1", "S3"):
        a.add_collection(LineCollection(SEG[(zs == z) & ~isf & ~bh], colors=CZ[z], lw=0.35, alpha=0.45, zorder=2)); a.add_collection(LineCollection(SEG[(zs == z) & isf & ~bh], colors=CZ[z], lw=1.2, zorder=3))
    placed = []
    for h, m, t in N["BR"]:
        a.add_collection(LineCollection(SEG[m], colors="#111111", lw=2.8, zorder=4, capstyle="round")); a.add_collection(LineCollection(SEG[m], colors="#ffd92f", lw=1.5, zorder=5, capstyle="round"))
        ii = np.where(m)[0]; par = {k: k for k in ii}
        def fnd(k):
            while par[k] != k: par[k] = par[par[k]]; k = par[k]
            return k
        ends = {}
        for k in ii:
            for e in (tuple(np.round(SEG[k][0], 4)), tuple(np.round(SEG[k][1], 4))):
                if e in ends: par[fnd(k)] = fnd(ends[e])
                else: ends[e] = k
        comp = {}
        for k in ii: comp.setdefault(fnd(k), []).append(k)
        big = max(comp.values(), key=lambda c: np.linalg.norm(SEG[c][:, 1] - SEG[c][:, 0], axis=1).sum())
        mid = SEG[big].reshape(-1, 2).mean(0); wl, hl = 1.25 * len(h) + 0.8, 2.6
        for dx, dy in ((1.6, 1.2), (-1.6 - wl, 1.2), (1.6, -1.2 - hl), (-1.6 - wl, -1.2 - hl), (1.6, 4.2), (-1.6 - wl, 4.2), (1.6, -4.2 - hl), (-1.6 - wl, -4.2 - hl)):
            bx = (mid[0] + dx, mid[1] + dy, mid[0] + dx + wl, mid[1] + dy + hl)
            if all(bx[2] < q[0] or bx[0] > q[2] or bx[3] < q[1] or bx[1] > q[3] for q in placed): break
        placed.append(bx); a.text(bx[0] + 0.4, bx[1] + 0.3, h, fontsize=5.0, fontweight="bold", ha="left", va="bottom", zorder=9, bbox=dict(fc="white", ec="none", pad=0.25, alpha=0.8))
    for h, t in N["tgt"].items():
        a.plot(*N["XY"][N["INJ"][h]], "*", ms=5.5, mfc="#e6550d", mec="#222222", mew=0.4, zorder=8); a.plot(*N["X"][N["wells"][t]][:2], "o", ms=3.4, mfc="white", mec="#222222", mew=0.6, zorder=7)
    dT, dS, dA = N["F"]
    a.set_title(("network 27" if N["sd"] == 27 else f"E1 network {N['sd']}") + f", bridges {N['L']:.1f} m\nΔT {dT:+.2f}  ΔS {dS:+.2f}  ΔD$_{{app}}$ {dA:+.2f}", fontsize=6.0, pad=3)
    if N["sd"] == 27:
        for sp in a.spines.values(): sp.set_edgecolor("#111111"); sp.set_linewidth(1.3)
    ST.letter(a, "abcdefghi"[n_], dx_mm=-1.0, dy_mm=1.5)
fig.legend(handles=[Line2D([], [], c=CZ["S1"], lw=1.2, label="S1 fault trace / damage zone"), Line2D([], [], c=CZ["S3"], lw=1.2, label="S3 fault trace / damage zone"),
                    Line2D([], [], c="#ffd92f", lw=2.2, path_effects=None, label="reactivated bridge (stimulation)"), Line2D([], [], ls="", marker="*", ms=6, mfc="#e6550d", mec="#222222", label="stimulated interval"),
                    Line2D([], [], ls="", marker="o", ms=4, mfc="white", mec="#222222", label="bridge target interval"), Line2D([], [], c="#555555", lw=0.8, label="borehole")],
           loc="lower left", bbox_to_anchor=(4 / W, 7.0 / H), ncol=3, fontsize=5.6, frameon=False, handlelength=1.6, columnspacing=1.2)
fig.text(4 / W, 0.8 / H, "Field after all six: ΔT +0.18, ΔS −0.18, ΔD$_{app}$ +0.19. Values: medians over pairs of each network, final state vs pre' (sealed fractures closed). Networks 194 and 231:\n"
         "bridges from the local re-run (differ from the server run by one bridge each); in 231 the HS3 and HS8 bridges are shown together. View 61 m × 61 m around the array.", fontsize=5.4, color=ST.INK2, va="bottom")
ST.save(fig, STEM)
