"""Figure (25 Dec 2026, descriptive; Bernard 07:03): evolution of cross-hole connectivity (median dlog T, dlog S, dlog D over pairs fitted
before and after, Theis fits in the field windows) through the six stimulations in field order, G1 network 27, bridge states from
out/scen_k9abl_v20 (relative to pre', sealed fractures closed). Two assignments of the second bridge: activated by HS3 (model placement)
or by HS5 (where the seismicity at that location occurred). Field values after the whole sequence (TW windows, out/windows/pairs.csv).
v2: legend moved below the panels, "field" labels placed clear of the lines (v1: legend crossed the frame of a, label on the line in c).
usage (from dfnhm/examples/field_analysis/windows): python3 fig_seq27_tsd_v2.py -> figures_out/paper/fig_seq27_tsd_v2.png/.pdf"""
import os, sys, json, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_seq27_tsd_v2"); assert not os.path.exists(STEM + ".png"); sys.path.insert(0, os.path.join(EX, "field_analysis"))
R = json.load(open(os.path.join(EX, "out", "scen_k9abl_v20", "v16u8", "r27.json"))); pre = R["states"]["pre"]
def med(k):
    if k == "pre": return (0.0, 0.0, 0.0)
    st = R["states"][k]; c = [p for p in pre if "logT" in pre[p] and "logT" in st.get(p, {})]
    dT = np.median([st[p]["logT"] - pre[p]["logT"] for p in c]); dS = np.median([st[p]["logS"] - pre[p]["logS"] for p in c]); return dT, dS, dT - dS
P = pd.read_csv(os.path.join(EX, "out", "windows", "pairs.csv")); ok = P.theis_pre_ok.astype(bool) & P.theis_post_ok.astype(bool) & P.logT_pre.notna() & P.logT_post.notna()
FT, FS = float((P.logT_post - P.logT_pre)[ok].median()), float((P.logS_post - P.logS_pre)[ok].median()); FV = (FT, FS, FT - FS)
ORD = ["pre", "HS2", "HS4", "HS5", "HS3", "HS8", "HS1"]
SEQ = {"second bridge by HS3 (model placement)": ["pre", "pre", "K9o:HS4", "K9o:HS4", "K9o:HS4+HS3", "K9o:HS4+HS3", "K9o"],
       "second bridge by HS5 (seismicity)": ["pre", "pre", "K9o:HS4", "K9o:HS4+HS3", "K9o:HS4+HS3", "K9o:HS4+HS3", "K9o"]}
VAL = {k: med(k) for k in set(sum(SEQ.values(), []))}
for k, v in VAL.items(): print(k, np.round(v, 2))
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import isc_style as ST
ZN = dict(HS2="S1", HS4="S3", HS5="S3", HS3="S1", HS8="S1", HS1="S1"); CZ = dict(S1="#e66101", S3="#2e8b3a")
ST.apply(); W, H = 180, 74; fig = ST.figure(W, H); AX = [ST.axes(fig, 15 + j * 58, 24, 44, 40) for j in range(3)]; x = np.arange(7)
LS = {"second bridge by HS3 (model placement)": dict(c="#555555", ls="-", marker="o"), "second bridge by HS5 (seismicity)": dict(c="#2a6fdb", ls=(0, (3, 1.5)), marker="s")}
for j, (ax, lab, lim) in enumerate(zip(AX, ["cross-hole Δlog T", "cross-hole Δlog S", "cross-hole Δlog D"], [(-0.05, 0.42), (-0.25, 0.12), (-0.05, 0.42)])):
    for i, h in enumerate(ORD[1:]): ax.axvspan(i + 0.5, i + 1.5, color=CZ[ZN[h]], alpha=0.09, lw=0, zorder=0)
    ax.axhline(0, c=ST.SPC, lw=0.5)
    for name, seq in SEQ.items():
        off = -0.06 if "HS3" in name.split("by ")[1][:3] else 0.06
        ax.plot(x + off, [VAL[k][j] for k in seq], lw=1.0, ms=3.2, mfc="white", mew=0.8, zorder=3, label=name, **LS[name])
    ax.plot([6.65], [FV[j]], marker="D", ms=4.5, c="#111111", zorder=4, clip_on=False); ax.annotate("field", (6.65, FV[j]), xytext=(0, -7 if j != 1 else 6), textcoords="offset points", ha="center", va="top" if j != 1 else "bottom", fontsize=5.6, annotation_clip=False)
    ax.set_xticks(x); ax.set_xticklabels(ORD, fontsize=5.6); ax.set_xlim(-0.35, 6.95); ax.set_ylim(*lim); ax.set_ylabel(lab); ax.set_xlabel("after stimulation (field order)")
    ST.letter(ax, "abc"[j], dx_mm=-12, dy_mm=1.5)
h_, l_ = AX[0].get_legend_handles_labels(); fig.legend(h_, l_, loc="lower left", bbox_to_anchor=(15 / W, 6.5 / H), ncol=2, fontsize=5.6, frameon=False, handlelength=2.4)
fig.text(15 / W, 1.0 / H, "G1 network 27; bridges: best-placed 5 m reactivation per stimulation (upper bound), relative to the state with sealed fractures closed.\nShading: zone of the stimulation (orange S1, green S3).",
         fontsize=5.4, color=ST.INK2, va="bottom")
ST.save(fig, STEM)
