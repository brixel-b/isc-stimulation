"""Figure (25 Dec 2026, descriptive; Bernard 07:10): network-27 sequence of cross-hole connectivity (median dlog T, S, D, 95 % bootstrap
interval over pairs, as fig_seq27_tsd_v7) on a date axis. Stimulation dates from the seismic catalogue (data/seismic_catalogue_viewer.csv:
HS2 8 Feb, HS4 9 Feb, HS5 10 Feb, HS3 13 Feb, HS8 14 Feb, HS1 15 Feb 2017; each state drawn from the end of that day). Pre and post states
placed at the mid dates of the cross-hole campaigns: pre 10-20 Jan 2017 (audit/pre_record_trace/audit_pre_starts.csv logged days; month from
the January pre-test inventory) -> 15 Jan; post 6-16 Mar 2017 (audit_post_starts.csv) -> 11 Mar. Broken time axis (pre | stimulations | post).
CORRECTION (25 Dec): dlog D = median of per-pair dlog D (dlog T - dlog S), model and field; earlier versions plotted median(dlog T) - median(dlog S).
usage (from dfnhm/examples/field_analysis/windows): python3 fig_seq27_dates_v2.py -> figures_out/paper/fig_seq27_dates_v2.png/.pdf"""
import os, sys, json, numpy as np, pandas as pd, datetime as dt
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_seq27_dates_v2"); assert not os.path.exists(STEM + ".png"); sys.path.insert(0, os.path.join(EX, "field_analysis"))
R = json.load(open(os.path.join(EX, "out", "scen_k9abl_v20", "v16u8", "r27.json"))); pre = R["states"]["pre"]
def boot(v, n=2000, seed=0):
    v = np.asarray(v, float); i = np.random.default_rng([20261225, seed]).integers(0, len(v), (n, len(v))); return np.percentile(np.median(v[i], axis=1), [2.5, 97.5])
def med(k):
    if k == "pre": return (0.0, 0.0, 0.0), [(0.0, 0.0)] * 3
    st = R["states"][k]; c = [p for p in pre if "logT" in pre[p] and "logT" in st.get(p, {})]
    t = np.array([st[p]["logT"] - pre[p]["logT"] for p in c]); s_ = np.array([st[p]["logS"] - pre[p]["logS"] for p in c]); d = t - s_; kk = sorted(R["states"]).index(k) * 10
    return (np.median(t), np.median(s_), np.median(d)), [tuple(boot(t, seed=kk + 1)), tuple(boot(s_, seed=kk + 2)), tuple(boot(d, seed=kk + 3))]
P = pd.read_csv(os.path.join(EX, "out", "windows", "pairs.csv")); ok = P.theis_pre_ok.astype(bool) & P.theis_post_ok.astype(bool) & P.logT_pre.notna() & P.logT_post.notna()
ft, fs = (P.logT_post - P.logT_pre)[ok].values, (P.logS_post - P.logS_pre)[ok].values; FV = (np.median(ft), np.median(fs), np.median(ft - fs))
FCI = [tuple(boot(ft, seed=901)), tuple(boot(fs, seed=902)), tuple(boot(ft - fs, seed=903))]
D = lambda m, d, h=0: dt.datetime(2017, m, d, h)
STIM = [("HS2", D(2, 8, 18)), ("HS4", D(2, 9, 18)), ("HS5", D(2, 10, 18)), ("HS3", D(2, 13, 18)), ("HS8", D(2, 14, 18)), ("HS1", D(2, 15, 18))]
TPRE, TPOST = D(1, 15, 12), D(3, 11, 12)
SEQ = {"second bridge by HS3 (model placement)": ["pre", "K9o:HS4", "K9o:HS4", "K9o:HS4+HS3", "K9o:HS4+HS3", "K9o"],
       "second bridge by HS5 (seismicity)": ["pre", "K9o:HS4", "K9o:HS4+HS3", "K9o:HS4+HS3", "K9o:HS4+HS3", "K9o"]}
VAL = {k: med(k) for k in sorted(set(sum(SEQ.values(), [])))}
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, matplotlib.dates as mdates
import isc_style as ST
ZN = dict(HS2="S1", HS4="S3", HS5="S3", HS3="S1", HS8="S1", HS1="S1"); CZ = dict(S1="#e66101", S3="#2e8b3a")
LS = {"second bridge by HS3 (model placement)": dict(c="#555555", ls="-", marker="o", off=-2.5), "second bridge by HS5 (seismicity)": dict(c="#2a6fdb", ls=(0, (3, 1.5)), marker="s", off=2.5)}
SEGS = [(D(1, 13, 12), D(1, 17, 12)), (D(2, 7, 18), D(2, 16, 12)), (D(3, 9, 12), D(3, 13, 12))]; WSEG = [5.5, 31.0, 5.5]; GAP = 1.4
ST.apply(); W, H = 180, 76; fig = ST.figure(W, H); LIMS = [(-0.05, 0.75), (-0.48, 0.25), (-0.05, 0.97)]; LAB = ["cross-hole Δlog T", "cross-hole Δlog S", "cross-hole Δlog D"]
def series(name):
    seq = SEQ[name]; t = [TPRE] + [s[1] for s in STIM] + [TPOST]; ks = ["pre"] + seq + [seq[-1]]; return t, ks
for j in range(3):
    x0 = 15 + j * 58; axs = []; xx = x0
    for si, (a_, b_) in enumerate(SEGS):
        ax = ST.axes(fig, xx, 26, WSEG[si], 40); axs.append(ax); xx += WSEG[si] + GAP
        ax.set_xlim(a_, b_); ax.set_ylim(*LIMS[j]); ax.axhline(0, c=ST.SPC, lw=0.5)
        if si == 1:
            for h, td in STIM: ax.axvspan(td - dt.timedelta(hours=10), td + dt.timedelta(hours=2), color=CZ[ZN[h]], alpha=0.10, lw=0)
            ax.set_xticks([td for _, td in STIM]); ax.set_xticklabels([f"{h}\n{td.day}" for h, td in STIM], fontsize=4.7)
            for tl, (h, _) in zip(ax.get_xticklabels(), STIM): tl.set_color(ST.HSC[h] if h != "HS1" else "#c46a9b")
        else:
            tt = TPRE if si == 0 else TPOST; ax.set_xticks([tt]); ax.set_xticklabels(["before\n15 Jan" if si == 0 else "after\n11 Mar"], fontsize=5.0)
        if si > 0: ax.set_yticklabels([]); ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0)
        if si < 2: ax.spines["right"].set_visible(False)
        for name, st_ in LS.items():
            t, ks = series(name); y = np.array([VAL[k][0][j] for k in ks]); lo = np.array([VAL[k][1][j][0] for k in ks]); hi = np.array([VAL[k][1][j][1] for k in ks])
            tt_ = [ti + dt.timedelta(hours=st_["off"]) for ti in t]
            ax.step(tt_, y, where="post", color=st_["c"], ls=st_["ls"], lw=1.0, zorder=3, label=name)
            ax.errorbar(tt_, y, yerr=[y - lo, hi - y], fmt="none", ecolor=st_["c"], elinewidth=0.55, capsize=1.1, zorder=3)
            ax.plot(tt_, y, ls="", marker=st_["marker"], ms=2.8, mfc="white", mec=st_["c"], mew=0.8, zorder=4)
        if si == 2:
            tf = TPOST + dt.timedelta(hours=14); ax.errorbar([tf], [FV[j]], yerr=[[FV[j] - FCI[j][0]], [FCI[j][1] - FV[j]]], fmt="none", ecolor="#111111", elinewidth=0.7, capsize=1.4, zorder=4)
            ax.plot([tf], [FV[j]], marker="D", ms=3.8, c="#111111", ls="", zorder=5, label="field, after all six (95 % interval)")
    for k_ in range(2):   # break marks
        for ax_, xs_ in ((axs[k_], 1.0), (axs[k_ + 1], 0.0)):
            ax_.plot([xs_ - 0.04 * (WSEG[1] / WSEG[k_ if xs_ == 1.0 else k_ + 1]) * 0.3, xs_ + 0.04 * (WSEG[1] / WSEG[k_ if xs_ == 1.0 else k_ + 1]) * 0.3], [-0.03, 0.03], transform=ax_.transAxes, color=ST.SPC, lw=0.7, clip_on=False)
    axs[0].set_ylabel(LAB[j]); ST.letter(axs[0], "abc"[j], dx_mm=-12, dy_mm=1.5)
    fig.text((x0 + (sum(WSEG) + 2 * GAP) / 2) / W, 15.5 / H, "Jan | Feb | Mar 2017 (broken time axis)", ha="center", fontsize=6.0)
    if j == 0: HND = axs[0].get_legend_handles_labels(), axs[2].get_legend_handles_labels()
h_ = HND[0][0] + HND[1][0][-1:]; l_ = HND[0][1] + HND[1][1][-1:]
fig.legend(h_, l_, loc="lower left", bbox_to_anchor=(15 / W, 6.0 / H), ncol=3, fontsize=5.6, frameon=False, handlelength=2.4)
fig.text(15 / W, 0.8 / H, "G1 network 27; bridges: best-placed 5 m per stimulation (upper bound), relative to sealed fractures closed. Pre and post states at the mid dates of the\ncross-hole campaigns (10-20 Jan, 6-16 Mar 2017). Shading: zone of the stimulation (orange S1, green S3). Error bars: 95 % bootstrap interval of the median over pairs.",
         fontsize=5.2, color=ST.INK2, va="bottom")
ST.save(fig, STEM)
