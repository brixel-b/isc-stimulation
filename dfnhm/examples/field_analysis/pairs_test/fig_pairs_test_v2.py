"""Figure: pair-by-pair coupling test, field vs calibrated DFN (draft v2, 15 Dec 2026; v2: panel-d legend and statistics separated, y label inside the page, taller bottom row, footnote shortened, network 36 marked in e). Style of fig_spacetime_v4.
Reads the frozen out/pairs_test/*.json and results.json (tag pairs-results-20261215); recomputes model classes with the pre-registered rule.
a: pre-stimulation couplings, M-B network 36 vs field, in the borehole-plane section (field interval positions, site_geom.json).
b: couplings gained, M-B network 36 vs field.  c: kappa of the pre-stimulation couplings vs the within-source permutation null (network 36).
d: gained couplings per interval, field vs M-B and v15 (network 36, variant A).  e: all accepted networks: kappa (P1) and rho (P2, A and B).
usage: python3 field_analysis/pairs_test/fig_pairs_test_v1.py <out stem>"""
import os, sys, json, glob, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D as L
EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); OUT = sys.argv[1]
for e in (".png", ".pdf"): assert not os.path.exists(OUT + e), OUT + e
INK, INK2, SPC = "#222222", "#6b6b6b", "#8a8a8a"
plt.rcParams.update({"font.size": 7, "font.family": "DejaVu Sans", "axes.linewidth": 0.9, "axes.edgecolor": SPC,
                     "xtick.major.width": 0.7, "ytick.major.width": 0.7, "xtick.major.size": 2.5, "ytick.major.size": 2.5})
CM_ = {"mb": "#8e44ad", "v15": "#2a6fdb"}; LAB = {"mb": "M-B", "v15": "v15"}
C_AG, C_MO, C_FO = "#2a6fdb", "#e08214", "#555555"; C_G = "#d7301f"
F = pd.read_csv(os.path.join(EX, "out", "fld3", "pairs.csv")); F["pair"] = F.source + ">" + F.obs
CAL = pd.read_csv(os.path.join(EX, "..", "..", "data", "cri_paired_D_v12.csv")); CALP = set(CAL.source + ">" + CAL.obs)
RES = json.load(open(os.path.join(EX, "out", "pairs_test", "results.json")))
G = json.load(open(os.path.join(EX, "..", "field", "site_geom.json"))); IV = {k: np.array(v) for k, v in G["intervals"].items()}
def cls(A, s, q, k=3.0): return "R" if A > k*s + q else ("N" if A < s + q else "ND")
def table(model, seed=36):
    res = json.load(open(os.path.join(EX, "out", "pairs_test", f"{model}_r{seed}.json"))); rows = []
    for p, v in res["pairs"].items():
        f = F[F.pair == p].iloc[0]
        rows.append(dict(pair=p, source=f.source, obs=f.obs, cal=p in CALP, f_pre={"RESPONDS": "R", "NO RESPONSE": "N"}.get(f.pre_3, "ND"), f_cls=f.class_3,
                         m_pre=cls(v["A_pre"], f.pre_sigma, f.pre_q), m_A=cls(v["A_A"], f.post_sigma, f.post_q)))
    T = pd.DataFrame(rows); T["m_gain"] = (T.m_pre == "N") & (T.m_A == "R"); T["f_gain"] = T.f_cls == "gained"; return T
def kappa(a, b):
    a, b = np.asarray(a), np.asarray(b); po = np.mean(a == b); pe = np.mean(a == "R")*np.mean(b == "R") + np.mean(a == "N")*np.mean(b == "N"); return (po - pe)/(1 - pe)
T = {m: table(m) for m in ("mb", "v15")}
FH = 150.0; fig = plt.figure(figsize=(180/25.4, FH/25.4))
XL, YL = (-17.05, 14.45), (-25.0, 6.5); S_ = 1.75                                                            # mm per m for the maps
mw, mh = S_*(XL[1] - XL[0]), S_*(YL[1] - YL[0])
def mapax(x0, y0, title):
    ax = fig.add_axes([x0/180, y0/FH, mw/180, mh/FH]); ax.set_aspect("equal")
    for z, f in G["faults"].items():
        ss = np.linspace(f["smin"], f["smax"], 200); p = np.array(f["c"]) + ss[:, None]*np.array(f["t"]); ax.plot(p[:, 0], p[:, 1], c="#b0b0b0", lw=0.6, ls=(0, (3, 2)), zorder=1)
    for k, p in IV.items(): ax.plot(*p, "o", ms=2.4, mfc="white", mec="#333333", mew=0.6, zorder=6)
    ax.set_xlim(*XL); ax.set_ylim(*YL); ax.set_xticks([]); ax.set_yticks([]); ax.set_title(title, loc="left", fontsize=7, fontweight="bold")
    for s_ in ax.spines.values(): s_.set_color(SPC); s_.set_linewidth(0.7)
    return ax
seg = lambda D: [np.vstack([IV[a], IV[b]]) for a, b in zip(D.source, D.obs) if a in IV and b in IV]
t = T["mb"]; d = t[(t.f_pre != "ND") & (t.m_pre != "ND")]
ax = mapax(4, 82, "a. Coupled before stimulation (M-B)")
ax.add_collection(LineCollection(seg(d[(d.f_pre == "R") & (d.m_pre == "R")]), colors=C_AG, lw=0.9, zorder=3))
ax.add_collection(LineCollection(seg(d[(d.f_pre == "N") & (d.m_pre == "R")]), colors=C_MO, lw=0.9, zorder=2))
ax.add_collection(LineCollection(seg(d[(d.f_pre == "R") & (d.m_pre == "N")]), colors=C_FO, lw=0.9, ls=(0, (2, 1.5)), zorder=2))
ax.plot([XL[1] - 6.5, XL[1] - 1.5], [YL[0] + 1.3]*2, c="k", lw=1); ax.text(XL[1] - 4, YL[0] + 2, "5 m", ha="center", fontsize=5.5)
ax.legend(handles=[L([], [], c=C_AG, lw=1, label=f"both ({int(((d.f_pre == 'R') & (d.m_pre == 'R')).sum())})"), L([], [], c=C_MO, lw=1, label=f"model only ({int(((d.f_pre == 'N') & (d.m_pre == 'R')).sum())})"),
                   L([], [], c=C_FO, lw=1, ls=(0, (2, 1.5)), label=f"field only ({int(((d.f_pre == 'R') & (d.m_pre == 'N')).sum())})")], fontsize=5.3, frameon=False, loc="upper right", handlelength=1.4)
ax = mapax(4 + mw + 4, 82, "b. Gained after stimulation (M-B, A)")
both = t[t.f_gain & t.m_gain]; fo = t[t.f_gain & ~t.m_gain]; mo = t[~t.f_gain & t.m_gain]
ax.add_collection(LineCollection(seg(fo), colors=C_G, lw=0.9, ls=(0, (2, 1.5)), alpha=0.9, zorder=2))
ax.add_collection(LineCollection(seg(mo), colors=C_MO, lw=0.9, zorder=2)); ax.add_collection(LineCollection(seg(both), colors=C_G, lw=1.8, zorder=3))
ax.plot(*IV["inj1p2"], "o", ms=8, mfc="none", mec="#c51b7d", mew=1.3, zorder=7); ax.text(IV["inj1p2"][0] + 1, IV["inj1p2"][1] - 2.2, "HS3\nINJ1-2", fontsize=5.5, color="#c51b7d", fontweight="bold")
ax.legend(handles=[L([], [], c=C_G, lw=1.8, label=f"both ({len(both)})"), L([], [], c=C_MO, lw=1, label=f"model only ({len(mo)})"), L([], [], c=C_G, lw=1, ls=(0, (2, 1.5)), label=f"field only ({len(fo)})")],
          fontsize=5.3, frameon=False, loc="upper right", handlelength=1.4)
# c. kappa vs null (network 36, out-of-sample pairs)
ax = fig.add_axes([132/180, 86/FH, 44/180, 48/FH]); rng = np.random.default_rng(20261215)
for j, m in enumerate(("mb", "v15")):
    tt = T[m]; D = tt[(tt.f_pre != "ND") & (tt.m_pre != "ND") & ~tt.cal]; g = [np.where(D.source.values == s)[0] for s in D.source.unique()]; mv = D.m_pre.values; nul = []
    for i in range(2000):
        mm = mv.copy()
        for ix in g: mm[ix] = mv[rng.permutation(ix)]
        nul.append(kappa(D.f_pre.values, mm))
    vp = ax.violinplot([nul], positions=[j], widths=0.6, showextrema=False); [b.set_facecolor("#d9d9d9") or b.set_alpha(1) for b in vp["bodies"]]
    k0 = RES["models"][m]["36"]["P1"]["kappa"]; ax.plot(j, k0, "o", ms=6, c=CM_[m], zorder=3); ax.text(j + 0.12, k0, f"{k0:.2f}", va="center", fontsize=6)
ax.axhline(0, c=SPC, lw=0.5); ax.set_xticks([0, 1]); ax.set_xticklabels(["M-B", "v15"]); ax.set_xlim(-0.6, 1.6); ax.set_ylim(-0.35, 0.8); ax.set_ylabel("Cohen's κ")
ax.set_title("c. Before: agreement\n(out-of-sample pairs)", loc="left", fontsize=7, fontweight="bold"); ax.text(0.5, 0.06, "grey: shuffled within source", transform=ax.transAxes, ha="center", fontsize=5.3, color=INK2)
for s_ in ("top", "right"): ax.spines[s_].set_visible(False)
# d. gained per interval
ax = fig.add_axes([17/180, 13/FH, 92/180, 60/FH]); pi = RES["models"]["mb"]["36"]["P2_A"]["per_interval"]; pv = RES["models"]["v15"]["36"]["P2_A"]["per_interval"]
iv = [k for k in pi if pi[k] != [0, 0] or pv[k] != [0, 0]]; x = np.arange(len(iv)); w = 0.27
ax.bar(x - w, [pi[k][0] for k in iv], w, color="#555555", label="field (19 pairs)"); ax.bar(x, [pi[k][1] for k in iv], w, color=CM_["mb"], label=f"M-B ({RES['models']['mb']['36']['P2_A']['n_model_gained']})")
ax.bar(x + w, [pv[k][1] for k in iv], w, color=CM_["v15"], label=f"v15 ({RES['models']['v15']['36']['P2_A']['n_model_gained']})")
ax.set_xticks(x); ax.set_xticklabels([k[:-2].upper() + "-" + k[-1] for k in iv], rotation=40, ha="right", fontsize=6); ax.set_ylabel("gained couplings\n(pair counted at both ends)")
r1, r2 = RES["models"]["mb"]["36"]["P2_A"], RES["models"]["v15"]["36"]["P2_A"]
ax.text(0.99, 0.70, f"ρ = {r1['rho']:.2f} (p {r1['p']:.3f}) M-B\nρ = {r2['rho']:.2f} (p {r2['p']:.3f}) v15", transform=ax.transAxes, ha="right", va="top", fontsize=6)
ax.legend(fontsize=5.8, frameon=False, loc="upper right", ncol=1); ax.set_ylim(0, 12.5)
ax.set_title("d. Where couplings were gained (network 36, variant A)", loc="left", fontsize=7, fontweight="bold")
for s_ in ("top", "right"): ax.spines[s_].set_visible(False)
# e. ensembles + sensitivity
ax = fig.add_axes([126/180, 13/FH, 50/180, 60/FH]); rows = [("P1", "κ before", "P1", "kappa"), ("P2_A", "ρ gained (A)", "P2_A", "rho"), ("P2_B", "ρ gained (B)", "P2_B", "rho")]
for j, (key, lab, k1, k2) in enumerate(rows):
    for m, dx in (("mb", -0.15), ("v15", 0.15)):
        for sd, e in RES["models"][m].items():
            v, p = e[k1][k2], e[k1]["p"]
            if v is None: continue
            sig = p < 0.05; ax.plot(j + dx + (0.06 if sd == "36" else 0)*0, v, "o", ms=5.5 if sd == "36" else 3, mfc=CM_[m] if sig else "white", mec=CM_[m], mew=0.8, alpha=1 if sd == "36" else 0.75, zorder=3 if sd == "36" else 2)
ax.axhline(0, c=SPC, lw=0.5); ax.set_xticks(range(3)); ax.set_xticklabels([r[1] for r in rows], fontsize=6, rotation=20, ha="right"); ax.set_ylim(-0.1, 1.0); ax.set_ylabel("statistic")
ax.set_title("e. All accepted networks", loc="left", fontsize=7, fontweight="bold")
ax.legend(handles=[L([], [], ls="", marker="o", ms=4, mfc=CM_["mb"], mec=CM_["mb"], label="M-B (10)"), L([], [], ls="", marker="o", ms=4, mfc=CM_["v15"], mec=CM_["v15"], label="v15 (8)"),
                   L([], [], ls="", marker="o", ms=4, mfc="white", mec="#555555", label="p ≥ 0.05"), L([], [], ls="", marker="o", ms=5.5, mfc="#555555", mec="#555555", label="large: network 36")], fontsize=5.3, frameon=False, loc="lower left", ncol=1)
for s_ in ("top", "right"): ax.spines[s_].set_visible(False)
fig.text(0.01, 0.005, "Pre-registered test. Field: repeat cross-hole tests (3σ rule). Model: calibrated DFN, same rule with each pair's field noise.", fontsize=5.5, color=INK2)
fig.savefig(OUT + ".png", dpi=300); fig.savefig(OUT + ".pdf"); print("saved", OUT)
