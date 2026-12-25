"""Figure (25 Dec 2026, descriptive; Bernard 07:03): evolution of cross-hole connectivity (median dlog T, dlog S, dlog D over pairs fitted
before and after, Theis fits in the field windows) through the six stimulations in field order, G1 network 27, bridge states from
out/scen_k9abl_v20 (relative to pre', sealed fractures closed). Two assignments of the second bridge: activated by HS3 (model placement)
or by HS5 (where the seismicity at that location occurred). Field values after the whole sequence (TW windows, out/windows/pairs.csv).
v7: bootstrap made reproducible (fixed seed per state and quantity; v4-v6 drew in set order, which varies between runs).
v6: S axis extended to -0.48 (v5: lowest HS1 interval touched the axis).
v5: y-limits widened so no interval is clipped, the two assignments offset further (v4: D and T intervals clipped).
v4: step changes (value held until the next stimulation, as fig_p3_sequence_v3: "before" + HS tick labels in the stimulation colours),
    error bars = 95 % bootstrap interval of the median over pairs (2,000 resamples of pairs; field the same over its 25 pairs).
v3: "field" moved from point labels into the legend (v2: label crossed the frame of a).
v2: legend moved below the panels, "field" labels placed clear of the lines (v1: legend crossed the frame of a, label on the line in c).
CORRECTION (25 Dec): dlog D = median of per-pair dlog D (dlog T - dlog S), model and field; earlier versions plotted median(dlog T) - median(dlog S).
usage (from dfnhm/examples/field_analysis/windows): python3 fig_seq27_tsd_v8.py -> figures_out/paper/fig_seq27_tsd_v8.png/.pdf"""
import os, sys, json, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_seq27_tsd_v8"); assert not os.path.exists(STEM + ".png"); sys.path.insert(0, os.path.join(EX, "field_analysis"))
R = json.load(open(os.path.join(EX, "out", "scen_k9abl_v20", "v16u8", "r27.json"))); pre = R["states"]["pre"]
RNG = np.random.default_rng(20261225)
def boot(v, n=2000, seed=0):
    v = np.asarray(v, float); i = np.random.default_rng([20261225, seed]).integers(0, len(v), (n, len(v))); m = np.median(v[i], axis=1); return np.percentile(m, [2.5, 97.5])
def med(k):
    if k == "pre": return (0.0, 0.0, 0.0), [(0.0, 0.0)] * 3
    st = R["states"][k]; c = [p for p in pre if "logT" in pre[p] and "logT" in st.get(p, {})]
    t = np.array([st[p]["logT"] - pre[p]["logT"] for p in c]); s_ = np.array([st[p]["logS"] - pre[p]["logS"] for p in c]); d = t - s_
    kk = sorted(R["states"]).index(k) * 10; return (np.median(t), np.median(s_), np.median(d)), [tuple(boot(t, seed=kk + 1)), tuple(boot(s_, seed=kk + 2)), tuple(boot(d, seed=kk + 3))]
P = pd.read_csv(os.path.join(EX, "out", "windows", "pairs.csv")); ok = P.theis_pre_ok.astype(bool) & P.theis_post_ok.astype(bool) & P.logT_pre.notna() & P.logT_post.notna()
ft, fs = (P.logT_post - P.logT_pre)[ok].values, (P.logS_post - P.logS_pre)[ok].values; FT, FS = float(np.median(ft)), float(np.median(fs)); FV = (np.median(ft), np.median(fs), np.median(ft - fs)); FCI = [tuple(boot(ft, seed=901)), tuple(boot(fs, seed=902)), tuple(boot(ft - fs, seed=903))]
ORD = ["pre", "HS2", "HS4", "HS5", "HS3", "HS8", "HS1"]; XL = ["before"] + ORD[1:]
SEQ = {"second bridge by HS3 (model placement)": ["pre", "pre", "K9o:HS4", "K9o:HS4", "K9o:HS4+HS3", "K9o:HS4+HS3", "K9o"],
       "second bridge by HS5 (seismicity)": ["pre", "pre", "K9o:HS4", "K9o:HS4+HS3", "K9o:HS4+HS3", "K9o:HS4+HS3", "K9o"]}
VAL = {k: med(k) for k in sorted(set(sum(SEQ.values(), [])))}
for k, v in VAL.items(): print(k, np.round(v[0], 2), np.round(v[1], 2))
print("field", np.round(FV, 2), np.round(FCI, 2))
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import isc_style as ST
ZN = dict(HS2="S1", HS4="S3", HS5="S3", HS3="S1", HS8="S1", HS1="S1"); CZ = dict(S1="#e66101", S3="#2e8b3a")
ST.apply(); W, H = 180, 74; fig = ST.figure(W, H); AX = [ST.axes(fig, 15 + j * 58, 24, 44, 40) for j in range(3)]; x = np.arange(7)
LS = {"second bridge by HS3 (model placement)": dict(c="#555555", ls="-", marker="o"), "second bridge by HS5 (seismicity)": dict(c="#2a6fdb", ls=(0, (3, 1.5)), marker="s")}
for j, (ax, lab, lim) in enumerate(zip(AX, ["cross-hole Δlog T", "cross-hole Δlog S", "cross-hole Δlog D"], [(-0.05, 0.75), (-0.48, 0.25), (-0.05, 0.97)])):
    for i, h in enumerate(ORD[1:]): ax.axvspan(i + 0.5, i + 1.5, color=CZ[ZN[h]], alpha=0.09, lw=0, zorder=0)
    ax.axhline(0, c=ST.SPC, lw=0.5)
    for name, seq in SEQ.items():
        off = -0.12 if "HS3" in name.split("by ")[1][:3] else 0.12; st_ = LS[name]
        y = np.array([VAL[k][0][j] for k in seq]); lo = np.array([VAL[k][1][j][0] for k in seq]); hi = np.array([VAL[k][1][j][1] for k in seq])
        xs = np.r_[x, 6.5] + off; ax.step(xs, np.r_[y, y[-1]], where="post", color=st_["c"], ls=st_["ls"], lw=1.1, zorder=3, label=name)
        ax.errorbar(x + off, y, yerr=[y - lo, hi - y], fmt="none", ecolor=st_["c"], elinewidth=0.55, capsize=1.2, zorder=3)
        ax.plot(x + off, y, ls="", marker=st_["marker"], ms=3.0, mfc="white", mec=st_["c"], mew=0.8, zorder=4)
    ax.errorbar([6.75], [FV[j]], yerr=[[FV[j] - FCI[j][0]], [FCI[j][1] - FV[j]]], fmt="none", ecolor="#111111", elinewidth=0.7, capsize=1.6, zorder=4, clip_on=False)
    ax.plot([6.75], [FV[j]], marker="D", ms=4.0, c="#111111", ls="", zorder=5, clip_on=False, label="field, after all six (95 % interval)")
    ax.set_xticks(x); ax.set_xticklabels(XL, fontsize=5.6); ax.set_xlim(-0.35, 7.05)
    for t_, h_ in zip(ax.get_xticklabels(), ORD):
        if h_ in ST.HSC: t_.set_color(ST.HSC[h_] if h_ != "HS1" else "#c46a9b"); ax.set_ylim(*lim); ax.set_ylabel(lab); ax.set_xlabel("after stimulation (field order)")
    ST.letter(ax, "abc"[j], dx_mm=-12, dy_mm=1.5)
h_, l_ = AX[0].get_legend_handles_labels(); fig.legend(h_, l_, loc="lower left", bbox_to_anchor=(15 / W, 6.5 / H), ncol=3, fontsize=5.6, frameon=False, handlelength=2.4)
fig.text(15 / W, 1.0 / H, "G1 network 27; bridges: best-placed 5 m reactivation per stimulation (upper bound), relative to the state with sealed fractures closed.\nShading: zone of the stimulation (orange S1, green S3).",
         fontsize=5.4, color=ST.INK2, va="bottom")
ST.save(fig, STEM)
