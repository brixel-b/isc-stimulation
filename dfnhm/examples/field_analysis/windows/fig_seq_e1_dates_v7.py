"""Figure (25 Dec 2026, descriptive; Bernard 09:46): step-wise reconstruction of cross-hole connectivity through the six stimulations,
pooled over the 8 field-like networks of ensemble E1 (seq_e1_prereg.md; out/seq_e1_summary_v1.json): median of per-pair dlog T, dlog S,
dlog D (= dlog T - dlog S, per pair) and onset-based dlog D_app relative to pre', 95 % interval by bootstrap over networks and sources.
Thin grey line: network 27 alone (model placement, as fig_seq27_dates_v3, no interval). Field after all six with its 95 % interval
(cluster bootstrap over sources). Date axis and broken time axis as fig_seq27_dates_v3.
v2: y-axis limits fitted to the plotted values and intervals (v1: limits of fig_seq27_dates_v3, much empty space); same data.
v4: cumulative number of located events overlaid (Bernard 10:38; v3 tried bars per stimulation): grey filled step of the cumulative count
    of all located events (data/seismic_catalogue_viewer.csv, event times), scaled to 0-85 % of each panel's height (total 4 342 events);
    cumulative counts after each stimulation printed in panel a; no second axis.
v5: lighter fill without dark outline, network 27 line darker so the two greys differ; cumulative counts in a moved to a row at the top of
    the panel above each stimulation (v4: labels touched error bars and lines).
v6 (Bernard 10:42): light blue band = range (min-max) of the 8 per-network medians at each step (spread between networks, not an
    interval of the pooled median), from out/scen_seq_e1_v20 (+ v20b for network 231, as seq_e1_summary_v1); zone shading per stimulation removed.
v7: range band continued to the right end of the 'after' segment (v6 stopped at the post date); same data.
usage (from dfnhm/examples/field_analysis/windows): python3 fig_seq_e1_dates_v7.py -> figures_out/paper/fig_seq_e1_dates_v7.png/.pdf"""
import os, sys, json, numpy as np, pandas as pd, datetime as dt
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_seq_e1_dates_v7"); assert not os.path.exists(STEM + ".png"); sys.path.insert(0, os.path.join(EX, "field_analysis"))
R = json.load(open(os.path.join(EX, "out", "scen_k9abl_v20", "v16u8", "r27.json"))); pre = R["states"]["pre"]
def boot(v, n=2000, seed=0, src=None):
    v = np.asarray(v, float); rng = np.random.default_rng([20261225, seed]); src = np.asarray(src); us = np.unique(src); idx = {u: np.where(src == u)[0] for u in us}; m = []
    for _ in range(n):
        pick = rng.choice(us, len(us)); ii = np.concatenate([idx[u] for u in pick]); m.append(np.median(v[ii]))
    return np.percentile(m, [2.5, 97.5])
O = pd.read_csv(os.path.join(EX, "out", "onset", "pairs.csv")); O = O[np.isfinite(O.dlog_ton)]; FO = {f"{a}>{b}": d for a, b, d in zip(O.source, O.obs, O.dlog_ton)}
def onset_change(k):
    if k == "pre": return 0.0, (0.0, 0.0), 0
    st = R["states"][k]; ps, v = [], []
    for p in FO:
        a, b = pre.get(p, {}).get("ton_on"), st.get(p, {}).get("ton_on")
        if a and b and np.isfinite(a) and np.isfinite(b) and a > 0 and b > 0 and not (a <= 20 and b <= 20): ps.append(p); v.append(np.log10(a / b))
    kk = sorted(R["states"]).index(k) * 10; return float(np.median(v)), tuple(boot(v, seed=kk + 4, src=[p.split(">")[0] for p in ps])), len(v)
def med(k):
    if k == "pre": return (0.0, 0.0, 0.0), [(0.0, 0.0)] * 3
    st = R["states"][k]; c = [p for p in pre if "logT" in pre[p] and "logT" in st.get(p, {})]
    sr = [p.split(">")[0] for p in c]; t = np.array([st[p]["logT"] - pre[p]["logT"] for p in c]); s_ = np.array([st[p]["logS"] - pre[p]["logS"] for p in c]); d = t - s_; kk = sorted(R["states"]).index(k) * 10
    return (np.median(t), np.median(s_), np.median(d)), [tuple(boot(t, seed=kk + 1, src=sr)), tuple(boot(s_, seed=kk + 2, src=sr)), tuple(boot(d, seed=kk + 3, src=sr))]
P = pd.read_csv(os.path.join(EX, "out", "windows", "pairs.csv")); ok = P.theis_pre_ok.astype(bool) & P.theis_post_ok.astype(bool) & P.logT_pre.notna() & P.logT_post.notna()
ft, fs = (P.logT_post - P.logT_pre)[ok].values, (P.logS_post - P.logS_pre)[ok].values; FV = (np.median(ft), np.median(fs), np.median(ft - fs))
fsr = P.source[ok].values; FCI = [tuple(boot(ft, seed=901, src=fsr)), tuple(boot(fs, seed=902, src=fsr)), tuple(boot(ft - fs, seed=903, src=fsr))]
FO_v = np.array(list(FO.values())); FV = FV + (float(np.median(FO_v)),); FCI.append(tuple(boot(FO_v, seed=904, src=[p.split(">")[0] for p in FO])))
D = lambda m, d, h=0: dt.datetime(2017, m, d, h)
STIM = [("HS2", D(2, 8, 18)), ("HS4", D(2, 9, 18)), ("HS5", D(2, 10, 18)), ("HS3", D(2, 13, 18)), ("HS8", D(2, 14, 18)), ("HS1", D(2, 15, 18))]
TPRE, TPOST = D(1, 15, 12), D(3, 11, 12)
SEQ = {"network 27": ["pre", "K9o:HS4", "K9o:HS4", "K9o:HS4+HS3", "K9o:HS4+HS3", "K9o"]}
VAL = {}
for k in sorted(set(SEQ["network 27"])):
    v_, ci_ = med(k); o_ = onset_change(k); VAL[k] = (tuple(v_) + (o_[0],), list(ci_) + [o_[1]])
SQ = json.load(open(os.path.join(EX, "out", "seq_e1_summary_v1.json")))
for i, s_ in enumerate(SQ["steps"]): VAL[f"E1_{i}"] = (tuple(s_[c]["median"] for c in ("dT", "dS", "dD", "dDapp")), [tuple(s_[c]["ci"]) for c in ("dT", "dS", "dD", "dDapp")])
VAL["pre"] = ((0.0, 0.0, 0.0, 0.0), [(0.0, 0.0)] * 4); SEQ["E1"] = [f"E1_{i}" for i in range(6)]
# per-network medians per step (same states as seq_e1_summary_v1)
ORD6 = ["HS2", "HS4", "HS5", "HS3", "HS8", "HS1"]; DQ = os.path.join(EX, "out", "scen_seq_e1_v20", "v16u8"); PNM = {i: [] for i in range(6)}
for sd in [int(x) for x in SQ["check"]]:
    r_ = json.load(open(os.path.join(DQ, f"r{sd}.json")))
    if sd == 231: r_["states"]["K9o:HS4+HS3"] = json.load(open(os.path.join(EX, "out", "scen_seq_e1_v20b", "v16u8", "r231.json")))["states"]["K9o:HS4+HS3"]
    full = [h for h in ORD6 if r_["seal"]["k9"].get(h, {}).get("target")]; p0 = r_["states"]["pre"]
    for i in range(6):
        dn_ = [x for x in full if ORD6.index(x) <= i]; k = "pre" if not dn_ else ("K9o" if len(dn_) == len(full) else "K9o:" + "+".join(dn_)); st = p0 if k == "pre" else r_["states"][k]
        c_ = [p for p in p0 if "logT" in p0[p] and "logT" in st.get(p, {})]; t_ = np.array([st[p]["logT"] - p0[p]["logT"] for p in c_]); s_ = np.array([st[p]["logS"] - p0[p]["logS"] for p in c_])
        on_ = []
        for p in FO:
            a1, b1 = p0.get(p, {}).get("ton_on"), st.get(p, {}).get("ton_on")
            if a1 and b1 and np.isfinite(a1) and np.isfinite(b1) and a1 > 0 and b1 > 0 and not (a1 <= 20 and b1 <= 20): on_.append(np.log10(a1 / b1))
        PNM[i].append((np.median(t_), np.median(s_), np.median(t_ - s_), np.median(on_) if on_ else np.nan))
RNG = {i: (np.nanmin(np.array(PNM[i]), 0), np.nanmax(np.array(PNM[i]), 0)) for i in range(6)}
print("field", np.round(FV, 2), [tuple(np.round(c_, 2)) for c_ in FCI])
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, matplotlib.dates as mdates
import isc_style as ST
from matplotlib.transforms import blended_transform_factory as BT
EV = pd.read_csv(os.path.join(ROOT, 'data', 'seismic_catalogue_viewer.csv'), parse_dates=['time_utc']).sort_values('time_utc'); NT = len(EV)
TE = [t.to_pydatetime() for t in EV.time_utc]; CN = np.arange(1, NT + 1); FR = 0.85
ZN = dict(HS2="S1", HS4="S3", HS5="S3", HS3="S1", HS8="S1", HS1="S1"); CZ = dict(S1="#e66101", S3="#2e8b3a")
LS = {"network 27 alone": dict(c="#5a5a5a", ls="-", marker="o", off=-2.5, lw=0.7, err=False), "8 field-like E1 networks, pooled median (95 % int.)": dict(c="#2a6fdb", ls="-", marker="s", off=2.5, lw=1.2, err=True)}
SKEY = {"network 27 alone": "network 27", "8 field-like E1 networks, pooled median (95 % int.)": "E1"}
SEGS = [(D(1, 13, 12), D(1, 17, 12)), (D(2, 7, 18), D(2, 16, 12)), (D(3, 9, 12), D(3, 13, 12))]; WSEG = [9.0, 46.0, 9.0]; GAP = 1.6
ST.apply(); W, H = 180, 140; fig = ST.figure(W, H); LIMS = [(-0.04, 0.40), (-0.30, 0.08), (-0.06, 0.65), (-0.04, 0.35)]; LAB = ["cross-hole Δlog T (Theis)", "cross-hole Δlog S (Theis)", "cross-hole Δlog D (Theis, per pair)", "Δlog D$_{app}$ from onset times"]
def series(name):
    seq = SEQ[name]; t = [TPRE] + [s[1] for s in STIM] + [TPOST]; ks = ["pre"] + seq + [seq[-1]]; return t, ks
for j in range(4):
    x0 = 20 + (j % 2) * 84; y0 = 88 if j < 2 else 30; axs = []; xx = x0
    for si, (a_, b_) in enumerate(SEGS):
        ax = ST.axes(fig, xx, y0, WSEG[si], 40); axs.append(ax); xx += WSEG[si] + GAP
        ax.set_xlim(a_, b_); ax.set_ylim(*LIMS[j]); ax.axhline(0, c=ST.SPC, lw=0.5)
        if si == 1:
            ax.set_xticks([td for _, td in STIM]); ax.set_xticklabels([f"{h}\n{td.day}" for h, td in STIM], fontsize=5.4)
            for tl, (h, _) in zip(ax.get_xticklabels(), STIM): tl.set_color(ST.HSC[h] if h != "HS1" else "#c46a9b")
        else:
            tt = TPRE if si == 0 else TPOST; ax.set_xticks([tt]); ax.set_xticklabels(["before\n15 Jan" if si == 0 else "after\n11 Mar"], fontsize=5.0)
        if si > 0: ax.set_yticklabels([]); ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0)
        if si < 2: ax.spines["right"].set_visible(False)
        trb = BT(ax.transData, ax.transAxes); xa_, xb_ = a_, b_
        if si == 1:
            tt_e = [xa_] + TE + [xb_]; yy_e = np.r_[0, CN, NT] / NT * FR
            ax.fill_between(tt_e, 0, yy_e, step="post", transform=trb, color="#e4e4e4", alpha=0.75, lw=0, zorder=1)
            ax.step(tt_e, yy_e, where="post", transform=trb, color="#c4c4c4", lw=0.5, zorder=1)
            if j == 0:
                for h, td in STIM:
                    n_ = int((EV.hs.values[:np.searchsorted(EV.time_utc.values, np.datetime64(td.replace(hour=23, minute=59)))] != "").sum())
                    ax.text(td - dt.timedelta(hours=4), 0.965, f"{n_:,}".replace(",", " "), transform=trb, ha="center", va="top", fontsize=4.6, color=ST.INK2, zorder=2)
        elif si == 2:
            ax.fill_between([xa_, xb_], 0, FR, transform=trb, color="#e4e4e4", alpha=0.75, lw=0, zorder=1); ax.plot([xa_, xb_], [FR, FR], transform=trb, color="#c4c4c4", lw=0.5, zorder=1)
        t_r = [TPRE] + [s_[1] for s_ in STIM] + [TPOST, SEGS[2][1]]; lo_r = np.r_[0, [RNG[i][0][j] for i in range(6)], RNG[5][0][j], RNG[5][0][j]]; hi_r = np.r_[0, [RNG[i][1][j] for i in range(6)], RNG[5][1][j], RNG[5][1][j]]
        ax.fill_between(t_r, lo_r, hi_r, step="post", color="#2a6fdb", alpha=0.13, lw=0, zorder=2)
        for name, st_ in LS.items():
            t, ks = series(SKEY[name]); y = np.array([VAL[k][0][j] for k in ks]); lo = np.array([VAL[k][1][j][0] for k in ks]); hi = np.array([VAL[k][1][j][1] for k in ks])
            tt_ = [ti + dt.timedelta(hours=st_["off"]) for ti in t]
            ax.step(tt_, y, where="post", color=st_["c"], ls=st_["ls"], lw=st_["lw"], zorder=3, label=name)
            if st_["err"]: ax.errorbar(tt_, y, yerr=[y - lo, hi - y], fmt="none", ecolor=st_["c"], elinewidth=0.55, capsize=1.1, zorder=3)
            ax.plot(tt_, y, ls="", marker=st_["marker"], ms=2.8, mfc="white", mec=st_["c"], mew=0.8, zorder=4)
        if si == 2:
            tf = TPOST + dt.timedelta(hours=14); ax.errorbar([tf], [FV[j]], yerr=[[FV[j] - FCI[j][0]], [FCI[j][1] - FV[j]]], fmt="none", ecolor="#111111", elinewidth=0.7, capsize=1.4, zorder=4)
            ax.plot([tf], [FV[j]], marker="D", ms=3.8, c="#111111", ls="", zorder=5, label="field, after all six (95 % int.)")
    for k_ in range(2):   # break marks
        for ax_, xs_ in ((axs[k_], 1.0), (axs[k_ + 1], 0.0)):
            ax_.plot([xs_ - 0.04 * (WSEG[1] / WSEG[k_ if xs_ == 1.0 else k_ + 1]) * 0.3, xs_ + 0.04 * (WSEG[1] / WSEG[k_ if xs_ == 1.0 else k_ + 1]) * 0.3], [-0.03, 0.03], transform=ax_.transAxes, color=ST.SPC, lw=0.7, clip_on=False)
    axs[0].set_ylabel(LAB[j]); ST.letter(axs[0], "abcd"[j], dx_mm=-14, dy_mm=1.5)
    fig.text((x0 + (sum(WSEG) + 2 * GAP) / 2) / W, (y0 - 12.5) / H, "Jan | Feb | Mar 2017 (broken time axis)", ha="center", fontsize=6.0)
    if j == 0: HND = axs[0].get_legend_handles_labels(), axs[2].get_legend_handles_labels()
from matplotlib.patches import Patch
h_ = HND[0][0] + [Patch(fc='#2a6fdb', alpha=0.13, lw=0)] + HND[1][0][-1:] + [Patch(fc='#e4e4e4', ec='#c4c4c4', lw=0.5)]; l_ = HND[0][1] + ['range of the 8 network medians'] + HND[1][1][-1:] + ['cumulative events (0-4 342, scaled; counts top of a)']
fig.legend(h_, l_, loc="lower left", bbox_to_anchor=(20 / W, 7.5 / H), ncol=3, fontsize=5.4, frameon=False, handlelength=2.4)
fig.text(20 / W, 0.8 / H, "Best-placed 5 m bridges per stimulation (upper bound), relative to sealed fractures closed; blue: the 8 field-like networks of 112 (E1). Before/after at\nthe campaign mid dates (10-20 Jan, 6-16 Mar 2017). Bars: 95 % interval, bootstrap over networks and sources (field: sources).",
         fontsize=5.2, color=ST.INK2, va="bottom")
ST.save(fig, STEM)
