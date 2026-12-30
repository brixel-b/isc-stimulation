"""fig_seq_v16u9_dates_v1 (30 Dec 2026, DESCRIPTIVE; Bernard 21:57 "I was more thinking about this figure" = fig_seq_e1_dates_v7):
fig_seq_e1_dates_v7 redrawn on the v16u9 reference. Same panels (median of per-pair dlog T, dlog S, dlog D = dlog T - dlog S, and
onset-based dlog D_app relative to pre'), same date axis, cumulative events, field diamond with its 95 % interval (cluster bootstrap over
sources), as v7. Changed inputs:
 - model states: out/scen_gk9_v29_seq (state after each stimulation = maximum of the GK9o2m increments of the stimulations done so far;
   the state after HS1 is GK9o2m, the state matched to the March 2017 survey);
 - pooled networks: the 4 field-like networks of v16u9 (27, 199, 218, 247; out/fieldlike_v16u9_v1.json); 95 % interval by a two-stage
   bootstrap (networks with replacement, then sources with replacement within each picked network), 2000 draws;
 - thin grey line: network 27 alone; light blue band: range (min-max) of the 4 per-network medians.
Pair sets as v7: Theis quantities over model pairs with a Theis fit in both pre' and the step state; onsets over the field pairs of
out/onset/pairs.csv with finite dlog_ton, onsets of 20 s or less in both states excluded.
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B fig_seq_v16u9_dates_v1.py -> figures_out/paper/fig_seq_v16u9_dates_v1.png"""
import os, sys, json, numpy as np, pandas as pd, datetime as dt
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_seq_v16u9_dates_v1"); sys.path.insert(0, os.path.join(EX, "field_analysis"))
if not os.environ.get("FIG_DEBUG"): assert not os.path.exists(STEM + ".png")
NETS = [27, 199, 218, 247]; FLK = json.load(open(os.path.join(EX, "out", "fieldlike_v16u9_v1.json"), encoding="utf-8"))["per_variant"]["v16u9"]
assert sorted(int(k) for k, v in FLK.items() if v["field_like"]) == sorted(NETS)
SQD = os.path.join(EX, "out", "scen_gk9_v29_seq", "v16u8"); RS = {sd: json.load(open(os.path.join(SQD, f"r{sd}.json"), encoding="utf-8")) for sd in NETS}
for sd in NETS: assert RS[sd]["qc"]["final_equals_GK9o2m"]
def boot(v, n=2000, seed=0, src=None):
    v = np.asarray(v, float); rng = np.random.default_rng([20261225, seed]); src = np.asarray(src); us = np.unique(src); idx = {u: np.where(src == u)[0] for u in us}; m = []
    for _ in range(n):
        pick = rng.choice(us, len(us)); ii = np.concatenate([idx[u] for u in pick]); m.append(np.median(v[ii]))
    return np.percentile(m, [2.5, 97.5])
def boot2(vals, srcs, nets, n=2000, seed=0):   # two-stage: networks, then sources within each picked network
    vals, srcs, nets = np.asarray(vals, float), np.asarray(srcs), np.asarray(nets); rng = np.random.default_rng([20261230, seed]); un = np.unique(nets)
    idx = {u: {s_: np.where((nets == u) & (srcs == s_))[0] for s_ in np.unique(srcs[nets == u])} for u in un}; m = []
    for _ in range(n):
        ii = []
        for u in rng.choice(un, len(un)):
            ss = list(idx[u]); ii += [idx[u][s_] for s_ in rng.choice(ss, len(ss))]
        m.append(np.median(vals[np.concatenate(ii)]))
    return np.percentile(m, [2.5, 97.5])
O = pd.read_csv(os.path.join(EX, "out", "onset", "pairs.csv")); O = O[np.isfinite(O.dlog_ton)]; FO = {f"{a}>{b}": d for a, b, d in zip(O.source, O.obs, O.dlog_ton)}
def per_net(sd, k):
    pre = RS[sd]["states"]["pre"]; st = RS[sd]["states"][k]; c = [p for p in pre if "logT" in pre[p] and "logT" in st.get(p, {})]
    t = np.array([st[p]["logT"] - pre[p]["logT"] for p in c]); s_ = np.array([st[p]["logS"] - pre[p]["logS"] for p in c]); po, on = [], []
    for p in FO:
        a, b = pre.get(p, {}).get("ton_on"), st.get(p, {}).get("ton_on")
        if a and b and np.isfinite(a) and np.isfinite(b) and a > 0 and b > 0 and not (a <= 20 and b <= 20): po.append(p); on.append(np.log10(a / b))
    return dict(t=t, s=s_, d=t - s_, src=[p.split(">")[0] for p in c], on=np.array(on), osrc=[p.split(">")[0] for p in po])
P = pd.read_csv(os.path.join(EX, "out", "windows", "pairs.csv")); ok = P.theis_pre_ok.astype(bool) & P.theis_post_ok.astype(bool) & P.logT_pre.notna() & P.logT_post.notna()
ft, fs = (P.logT_post - P.logT_pre)[ok].values, (P.logS_post - P.logS_pre)[ok].values; FV = (np.median(ft), np.median(fs), np.median(ft - fs))
fsr = P.source[ok].values; FCI = [tuple(boot(ft, seed=901, src=fsr)), tuple(boot(fs, seed=902, src=fsr)), tuple(boot(ft - fs, seed=903, src=fsr))]
FO_v = np.array(list(FO.values())); FV = FV + (float(np.median(FO_v)),); FCI.append(tuple(boot(FO_v, seed=904, src=[p.split(">")[0] for p in FO])))
D = lambda m, d, h=0: dt.datetime(2017, m, d, h)
STIM = [("HS2", D(2, 8, 18)), ("HS4", D(2, 9, 18)), ("HS5", D(2, 10, 18)), ("HS3", D(2, 13, 18)), ("HS8", D(2, 14, 18)), ("HS1", D(2, 15, 18))]
TPRE, TPOST = D(1, 15, 12), D(3, 11, 12)
ORD6 = [h for h, _ in STIM]; assert all(RS[sd]["seq"]["order"] == ORD6 for sd in NETS)
KS = [f"after_{h}" for h in ORD6]; VAL = {"pre": ((0.0, 0.0, 0.0, 0.0), [(0.0, 0.0)] * 4)}; PNM = {i: [] for i in range(6)}; SUMM = {}
for i, k in enumerate(KS):
    pn = {sd: per_net(sd, k) for sd in NETS}
    v27 = pn[27]; VAL[f"n27_{i}"] = ((np.median(v27["t"]), np.median(v27["s"]), np.median(v27["d"]), float(np.median(v27["on"])) if len(v27["on"]) else 0.0), [(0.0, 0.0)] * 4)
    for sd in NETS: PNM[i].append((np.median(pn[sd]["t"]), np.median(pn[sd]["s"]), np.median(pn[sd]["d"]), np.median(pn[sd]["on"]) if len(pn[sd]["on"]) else np.nan))
    allv = {q: np.concatenate([pn[sd][q] for sd in NETS]) for q in ("t", "s", "d", "on")}
    src = np.concatenate([pn[sd]["src"] for sd in NETS]); net = np.concatenate([[sd] * len(pn[sd]["t"]) for sd in NETS])
    osrc = np.concatenate([pn[sd]["osrc"] for sd in NETS]); onet = np.concatenate([[sd] * len(pn[sd]["on"]) for sd in NETS])
    med = tuple(float(np.median(allv[q])) for q in ("t", "s", "d", "on"))
    ci = [tuple(boot2(allv[q], src, net, seed=10 * i + j)) for j, q in enumerate(("t", "s", "d"))] + [tuple(boot2(allv["on"], osrc, onet, seed=10 * i + 3))]
    VAL[f"V9_{i}"] = (med, ci); SUMM[k] = dict(median=med, ci=ci, n_theis=int(len(allv["t"])), n_onset=int(len(allv["on"])), per_network=[list(map(float, x)) for x in PNM[i]])
SEQ = {"network 27": [f"n27_{i}" for i in range(6)], "V9": [f"V9_{i}" for i in range(6)]}
RNG = {i: (np.nanmin(np.array(PNM[i]), 0), np.nanmax(np.array(PNM[i]), 0)) for i in range(6)}
json.dump(dict(kind="DESCRIPTIVE", networks=NETS, steps=SUMM, field=dict(median=list(map(float, FV)), ci=[list(map(float, c)) for c in FCI])), open(os.path.join(EX, "out", "seq_v16u9_dates_v1.json") if not os.environ.get("FIG_DEBUG") else "/tmp/seq_v16u9_dates_v1.json", "x" if not os.environ.get("FIG_DEBUG") else "w", encoding="utf-8"), indent=1)
for k in KS: print(k, np.round(SUMM[k]["median"], 3), [tuple(np.round(c, 3)) for c in SUMM[k]["ci"]], SUMM[k]["n_theis"], SUMM[k]["n_onset"])
print("field", np.round(FV, 2), [tuple(np.round(c_, 2)) for c_ in FCI])
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, matplotlib.dates as mdates
import isc_style as ST
from matplotlib.transforms import blended_transform_factory as BT
EV = pd.read_csv(os.path.join(ROOT, 'data', 'seismic_catalogue_viewer.csv'), parse_dates=['time_utc']).sort_values('time_utc'); NT = len(EV)
TE = [t.to_pydatetime() for t in EV.time_utc]; CN = np.arange(1, NT + 1); FR = 0.85
ZN = dict(HS2="S1", HS4="S3", HS5="S3", HS3="S1", HS8="S1", HS1="S1"); CZ = dict(S1="#e66101", S3="#2e8b3a")
LS = {"network 27 alone": dict(c="#5a5a5a", ls="-", marker="o", off=-2.5, lw=0.7, err=False), "4 field-like v16u9 networks, pooled median (95 % int.)": dict(c="#2a6fdb", ls="-", marker="s", off=2.5, lw=1.2, err=True)}
SKEY = {"network 27 alone": "network 27", "4 field-like v16u9 networks, pooled median (95 % int.)": "V9"}
SEGS = [(D(1, 13, 12), D(1, 17, 12)), (D(2, 7, 18), D(2, 16, 12)), (D(3, 9, 12), D(3, 13, 12))]; WSEG = [9.0, 46.0, 9.0]; GAP = 1.6
ST.apply(); W, H = 180, 140; fig = ST.figure(W, H); LIMS = [(-0.05, 0.66), (-0.30, 0.08), (-0.06, 0.80), (-0.06, 0.35)]; LAB = ["cross-hole Δlog T (Theis)", "cross-hole Δlog S (Theis)", "cross-hole Δlog D (Theis, per pair)", "Δlog D$_{app}$ from onset times"]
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
h_ = HND[0][0] + [Patch(fc='#2a6fdb', alpha=0.13, lw=0)] + HND[1][0][-1:] + [Patch(fc='#e4e4e4', ec='#c4c4c4', lw=0.5)]; l_ = HND[0][1] + ['range of the 4 network medians'] + HND[1][1][-1:] + ['cumulative events (0-4 342, scaled; counts top of a)']
fig.legend(h_, l_, loc="lower left", bbox_to_anchor=(20 / W, 7.5 / H), ncol=3, fontsize=5.4, frameon=False, handlelength=2.4)
fig.text(20 / W, 0.8 / H, "v16u9 reference: state after each stimulation = GK9o2m increments of the stimulations so far; after HS1 = GK9o2m (matched to the March survey).\nBlue: the 4 field-like v16u9 networks (27, 199, 218, 247). Before/after at the campaign mid dates (10-20 Jan, 6-16 Mar 2017).\nBars: 95 % interval, bootstrap over networks and sources (field: sources).",
         fontsize=5.2, color=ST.INK2, va="bottom")
# Shows: Step-wise cross-hole changes on the v16u9 reference: step plots of median dlog T, dlog S, dlog D and onset dlog Dapp from January to March 2017 for 4 field-like networks pooled and network 27, with the field after all six and cumulative events.
# Methods:
# 1. Model states after each stimulation in field order (maximum of the GK9o2m increments so far; after HS1 = GK9o2m) for networks 27, 199, 218, 247.
# 2. Per pair, Theis log T and log S change against pre' (pairs fitted in both states); dlog D = dlog T - dlog S; onset change log10(t_on pre'/t_on step) on the field pairs.
# 3. Pooled median over the 4 networks; 95 % interval by a two-stage bootstrap (networks, then sources), 2000 draws; band = range of the 4 network medians.
# 4. Field: the same quantities between the pre and March 2017 repeat cross-hole tests, 95 % interval by bootstrap over sources.
# 5. Grey fill: cumulative number of located events (4342), scaled to the panel height.
if os.environ.get("FIG_DEBUG"): print(ST.check(fig)); fig.savefig("/tmp/fig_seq_v16u9_dates_v1.png", dpi=150)
else: ST.save(fig, STEM)
