"""Figure (24 Dec 2026, descriptive; Bernard 13:52): observed vs simulated cross-hole transmissivity change (Theis fits in the field TW windows).
Field: out/windows/pairs.csv (pairs with an accepted Theis fit pre and post, 25). Model: G1 networks 27, 29, 45, step-A state; states K0
(no opening), G (local, interval gains matched), GE (zone-extended, gains matched) from out/scen_discrim_v9; K2 (event-located) from
out/scen_v3; K5 (inter-borehole linking) from out/scen_discrim_v4. Model change = fitted log T (log S) in the state minus pre, same windows.
(a) per pair: field vs model dlog T (median over the 3 networks), pairs fitted in both; (b, c) median over pairs of dlog T and dlog S:
dots = networks, bar = median of networks; field median (all 25 pairs) as a line, its pair range (p25-p75) shaded.
v3: short legend labels, upper left, clear of the 1:1 line and the axes (v2: legend over both); v2: wider gap between b and c (v1: label of c on the frame of b), legend in a moved off the 1:1 line, label hyphen fixed; same data.
usage (from dfnhm/examples/field_analysis/windows): python3 fig_xhole_dT_v3.py -> figures_out/paper/fig_xhole_dT_v3.png/.pdf"""
import os, sys, json, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_xhole_dT_v3"); assert not os.path.exists(STEM + ".png"); sys.path.insert(0, os.path.join(EX, "field_analysis"))
P = pd.read_csv(os.path.join(EX, "out", "windows", "pairs.csv")); ok = P.theis_pre_ok.astype(bool) & P.theis_post_ok.astype(bool) & P.logT_pre.notna() & P.logT_post.notna(); F = P[ok]
FT = {f"{s}>{o}": t for s, o, t in zip(F.source, F.obs, F.logT_post - F.logT_pre)}; FS = {f"{s}>{o}": t for s, o, t in zip(F.source, F.obs, F.logS_post - F.logS_pre)}
SEEDS = (27, 29, 45); SRC = dict(K0="scen_discrim_v9", G="scen_discrim_v9", GE="scen_discrim_v9", K2="scen_v3", K5="scen_discrim_v4")
LAB = dict(K0="K0 no opening", G="G local,\ngains matched", GE="GE zone-extended,\ngains matched", K2="K2 event-\nlocated", K5="K5 inter-\nborehole links")
COL = dict(K0="#9e9e9e", G="#a6761d", GE="#0b2e6b", K2="#c51b7d", K5="#01665e")
D = {k: {} for k in SRC}
for k, d in SRC.items():
    for sd in SEEDS:
        R = json.load(open(os.path.join(EX, "out", d, "v16u8", f"r{sd}.json"))); pre, st = R["states"]["pre"], R["states"][k]
        D[k][sd] = {p: (st[p]["logT"] - pre[p]["logT"], st[p]["logS"] - pre[p]["logS"]) for p in pre if "logT" in pre[p] and "logT" in st.get(p, {})}
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import isc_style as ST
ST.apply(); W, H = 180, 76; fig = ST.figure(W, H)
a = ST.axes(fig, 14, 19, 44, 44); b = ST.axes(fig, 74, 19, 44, 44); c = ST.axes(fig, 134, 19, 44, 44)
for k in ("K2", "GE"):
    pp = sorted(set.intersection(*[set(D[k][sd]) for sd in SEEDS]) & set(FT))
    y = [np.median([D[k][sd][p][0] for sd in SEEDS]) for p in pp]; x = [FT[p] for p in pp]
    a.scatter(x, y, s=14, color=COL[k], edgecolor="white", lw=0.4, zorder=3, label=f"{k}, {len(pp)} pairs")
    print(k, "pairs", len(pp), "rho %.2f" % pd.Series(x).corr(pd.Series(y), method="spearman"))
lim = (-1.2, 1.6); a.plot(lim, lim, ls=(0, (3, 2)), c=ST.INK2, lw=0.7, zorder=1); a.axhline(0, c=ST.SPC, lw=0.5); a.axvline(0, c=ST.SPC, lw=0.5)
a.set_xlim(lim); a.set_ylim(-0.6, 1.6); a.set_xlabel("field Δlog T (pair)"); a.set_ylabel("model Δlog T (median of 3 networks)")
a.legend(loc="upper left", fontsize=5.6, frameon=False, handletextpad=0.2)
for ax, j, fd, lab in ((b, 0, FT, "Δlog T, median over pairs"), (c, 1, FS, "Δlog S, median over pairs")):
    v = np.array(list(fd.values())); q1, md, q3 = np.percentile(v, [25, 50, 75])
    ax.axhspan(q1, q3, color="#e6e6e6", zorder=0); ax.axhline(md, c="#222222", lw=1.0, zorder=1); ax.axhline(0, c=ST.SPC, lw=0.5, zorder=1)
    for i, k in enumerate(SRC):
        m = [np.median([t[j] for t in D[k][sd].values()]) for sd in SEEDS]
        ax.scatter([i] * 3 + np.array([-0.12, 0, 0.12]), m, s=12, color=COL[k], edgecolor="white", lw=0.4, zorder=3)
        ax.plot([i - 0.25, i + 0.25], [np.median(m)] * 2, c=COL[k], lw=1.4, zorder=2)
        print(lab[:7], k, np.round(m, 2))
    ax.set_xticks(range(len(SRC))); ax.set_xticklabels([k for k in SRC], fontsize=6.2); ax.set_xlim(-0.6, len(SRC) - 0.4); ax.set_ylabel(lab)
    ax.text(-0.5, md, f"field {md:+.2f}", ha="left", va="bottom", fontsize=5.8, color="#222222")
b.set_ylim(-0.25, 0.65); c.set_ylim(-0.65, 0.5)
for ax, L in zip((a, b, c), "abc"): ST.letter(ax, L, dx_mm=-11 if L == "a" else -10, dy_mm=1.5)
fig.text(14 / W, 2.0 / H, "K0 no opening · G local, interval gains matched · GE zone-extended, gains matched · K2 event-located · K5 inter-borehole links. "
         "Grey band: field pairs p25–p75.", fontsize=5.6, color=ST.INK2, va="bottom")
ST.save(fig, STEM)
