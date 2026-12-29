"""fig_critbond_v2 (29 Dec 2026; v1 had the legend over data in a and over a count in b: legends moved, b labelled directly; DESCRIPTIVE figure of critbond_v2 and redbond_v1, drawn after their summaries; Bernard 13:38 "make a few figures").
9 field-like networks, GK9o2m vs pre', open network T >= 1e-14 m2/s, pairs = stimulated interval -> K9o2 bridge target.
(a) critical (bottleneck) bond transmissivity of the widest source-target path, before vs after; marker = what happened to the
    before-stimulation critical bond (opened in place / by-passed / unchanged); pairs disconnected before sit in the left strip.
(b) pairs whose bridged segments are red bonds (cut edges on every source-target path) after stimulation, by connection before.
(c) per network: share of segments that are cut edges of the after-stimulation network, bridged segments vs all open segments.
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B fig_critbond_v1.py"""
import os, sys, json, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
sys.path[:0] = [os.path.join(EX, "field_analysis")]; import isc_style as ST
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_critbond_v2"); assert not os.path.exists(STEM + ".png")
C = pd.read_csv(os.path.join(EX, "out", "critbond_v2.csv")); R = pd.read_csv(os.path.join(EX, "out", "redbond_v1.csv"))
RB = json.load(open(os.path.join(EX, "out", "redbond_v1.json"), encoding="utf-8")); N = pd.DataFrame(RB["per_network"])
P = C[C.pre_connected].copy(); P["on"] = P.pre_crit_on_post_path.astype(str).str.lower() == "true"
cls = np.where(P.on, np.where(P.pre_crit_opened > 0.05, "inplace", "same"), np.where(P.pre_crit_opened > 0.05, "byp_open", "byp_same"))
MK = {"byp_same": dict(marker="o", mfc="white", mec=ST.POST), "byp_open": dict(marker="o", mfc=ST.POST, mec=ST.POST), "inplace": dict(marker="D", mfc=ST.INK2, mec=ST.INK2), "same": dict(marker="x", mfc="none", mec=ST.INK2)}
LAB = {"byp_same": "new route; old bond unchanged", "byp_open": "new route; old bond also opened", "inplace": "old bond opened in place", "same": "unchanged"}
P["pcb"] = P.post_crit_is_bridge.astype(str).str.lower() == "true"
for k in MK: print(k, int((cls == k).sum()))
print("median dlogT_crit", float(P.dlogT_crit.median()), "pre-disconnected", int((~C.pre_connected).sum()))
ST.apply(); W, H = 180.0, 66.0; fig = ST.figure(W, H)
# (a)
ax = ST.axes(fig, 20, 12, 50, 46); lo = min(P.crit_logT_pre.min(), C.crit_logT_post.min()) - 0.3; hi = C.crit_logT_post.max() + 0.3
ax.plot([lo, hi], [lo, hi], c=ST.INK2, lw=0.7, zorder=0)
for k in MK:
    if not (cls == k).any(): continue
    m = cls == k; ax.plot(P.crit_logT_pre[m], P.crit_logT_post[m], ls="", ms=3.4, mew=0.8, **MK[k], zorder=3)
Dd = C[~C.pre_connected]; xs = lo - 0.7; ax.plot(np.full(len(Dd), xs), Dd.crit_logT_post, ls="", marker="s", ms=3.4, mfc=ST.POST, mec="white", mew=0.4, clip_on=False, zorder=3)
ax.axvline(lo - 0.35, c=ST.INK2, lw=0.5, ls=":"); ax.set_xlim(lo - 1.05, hi); ax.set_ylim(lo, hi)
ax.set_xlabel("before: log$_{10}$ T$_c$ (m$^2$ s$^{-1}$)"); ax.set_ylabel("after: log$_{10}$ T$_c$ (m$^2$ s$^{-1}$)")
ax.set_title("critical bond of the widest path", loc="left", fontsize=7, pad=3)
ax.legend(handles=[Line2D([], [], ls="", ms=3.4, mew=0.8, label=LAB[k], **MK[k]) for k in MK if (cls == k).any()] +
          [Line2D([], [], ls="", marker="s", ms=3.4, mfc=ST.POST, mec="white", label="not connected before")],
          loc="lower right", fontsize=5.4, handletextpad=0.3, labelspacing=0.3, borderaxespad=0.2)
ST.letter(ax, "a")
# (b)
bx = ST.axes(fig, 92, 12, 34, 46); grp = [("connected\nbefore", R[R.pre_connected]), ("not connected\nbefore", R[~R.pre_connected])]
for i, (g, d) in enumerate(grp):
    nr = int(d.bridge_is_red.sum()); nn = len(d) - nr
    bx.bar(i, nn, 0.62, color="#c9c9c9", edgecolor="white", lw=0.5); bx.bar(i, nr, 0.62, bottom=nn, color=ST.POST, edgecolor="white", lw=0.5)
    bx.text(i, len(d) + 0.8, f"red bond: {nr}/{len(d)}", ha="center", va="bottom", fontsize=6)
    if nn: bx.text(i, nn / 2, "parallel\nroute", ha="center", va="center", fontsize=5.6, color=ST.INK)
    if nr: bx.text(i, len(d) + 4.2, "bridge is\nthe only link", ha="center", va="bottom", fontsize=5.6, color=ST.POST)
bx.set_xticks([0, 1]); bx.set_xticklabels([g for g, _ in grp], fontsize=6); bx.set_xlim(-0.6, 1.6); bx.set_ylim(0, 40); bx.set_ylabel("source–target pairs")
bx.set_title("bridge is a red bond after", loc="left", fontsize=7, pad=3)
for s in ("top", "right"): bx.spines[s].set_visible(False)
ST.letter(bx, "b")
# (c)
cx = ST.axes(fig, 142, 12, 34, 46); y = np.arange(len(N))
for j, r in N.iterrows(): cx.plot([r.frac_bridged_cut, r.frac_open_cut], [j, j], c="#d0d0d0", lw=0.8, zorder=0)
cx.plot(N.frac_open_cut, y, "o", ms=3.4, mfc="white", mec=ST.INK2, mew=0.8, label="all open segments")
cx.plot(N.frac_bridged_cut, y, "o", ms=3.4, mfc=ST.POST, mec=ST.POST, label="bridged segments")
cx.set_yticks(y); cx.set_yticklabels([str(int(s)) for s in N.seed], fontsize=6); cx.set_ylim(-0.7, len(N) - 0.3 + 2.2); cx.set_xlim(-0.03, 0.8)
cx.set_xlabel("share that are cut edges"); cx.set_ylabel("network")
cx.set_title("cut edges after stimulation", loc="left", fontsize=7, pad=3)
cx.legend(loc="upper center", fontsize=5.4, ncol=1, handletextpad=0.3, labelspacing=0.3, borderaxespad=0.1)
for s in ("top", "right"): cx.spines[s].set_visible(False)
ST.letter(cx, "c", dx_mm=-12)
# Shows: Critical and red bonds, 9 networks: (a) bottleneck T before vs after per pair, (b) pairs where a bridge is a red bond, (c) cut-edge share, bridged vs all. All 34 widest paths reroute (median +0.70 log T); red bonds only in the 4 new connections.
# Changed: legends moved off the data; panel b labelled directly.
# Methods:
# 1. Model states pre' and GK9o2m of the 9 field-like networks (scen_gk9_v28); graph of segments with T >= 1e-14 m2/s, boreholes as conduits.
# 2. Pairs: each stimulated interval and its K9o2 bridge target; bridged segments = K9o2 log aperture rise > 0.3, not borehole.
# 3. (a) critical bond = weakest segment of the maximum-bottleneck path (maximum spanning tree), ties by rounded log T then segment id.
# 4. (b) red bond = cut edge (networkx.bridges) on the source-target path after stimulation.
# 5. (c) share of cut edges among bridged segments and among all open non-borehole segments, per network.
ST.save(fig, STEM); plt.close(fig)
