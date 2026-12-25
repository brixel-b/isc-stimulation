"""v2: n/a label below the zero line, panel-b text on a white box and y range extended (overlaps in v1).
Figure of the pre-registered H-B field test (25 Dec 2026). Data out/hb_field_v1.json.
usage (from dfnhm/examples/field_analysis/windows): python3 fig_hb_field_v2.py -> figures_out/paper/fig_hb_field_v2.png/.pdf"""
import os, sys, json, numpy as np
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_hb_field_v2"); assert not os.path.exists(STEM + ".png")
sys.path.insert(0, os.path.dirname(WD)); import isc_style as ST
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
J = json.load(open(os.path.join(EX, "out", "hb_field_v1.json"))); P = J["primary"]; SE = ["27", "59", "87", "194", "199", "202", "218", "231", "247"]
ST.apply(); fig = ST.figure(160, 70)
ax = ST.axes(fig, 22, 18, 62, 40); d = [P["D_per_network"][s] for s in SE]; x = np.arange(len(SE))
for i, v in enumerate(d):
    if v is None: ax.text(i, -0.02, "n/a", ha="center", va="top", fontsize=5.2, color=ST.INK2); continue
    ax.bar(i, v, 0.65, color=ST.POST if v > 0 else ST.PRE, alpha=0.85, edgecolor="none")
ax.axhline(0, c=ST.SPC, lw=0.6); ax.axhline(P["D_mean"], c=ST.INK, lw=0.9, ls=(0, (3, 2)))
ax.set_xticks(x); ax.set_xticklabels(SE, fontsize=6); ax.set_xlabel("network"); ax.set_ylabel("field onset Δlog D$_{app}$:\nmedian(unlocked) − median(other)")
ax.set_ylim(-0.35, 0.45); ax.text(0.03, 0.97, f"mean {P['D_mean']:+.03f}, one-sided p = {P['p']:.2f}\n{P['n_positive']} of {P['n_eligible']} networks > 0", transform=ax.transAxes, va="top", fontsize=5.6)
ST.letter(ax, "a", dy_mm=3)
bx = ST.axes(fig, 106, 18, 46, 40); rng = np.random.default_rng(1)
on = [(p["field_on"], p["U"]["27"]) for p in J["pairs"] if p["field_on"] is not None and p["U"]["27"] is not None]
for k, (lab, c) in enumerate(((0, ST.SPC), (1, ST.FAULT["S3"]))):
    v = np.array([a for a, u in on if u == lab]); bx.scatter(k + rng.uniform(-0.12, 0.12, len(v)), v, s=7, c=c, alpha=0.8, lw=0)
    bx.plot([k - 0.25, k + 0.25], [np.median(v)] * 2, c=ST.INK, lw=1.2)
bx.axhline(0, c=ST.SPC, lw=0.6); bx.set_xticks([0, 1]); bx.set_xticklabels(["other", "unlocked"]); bx.set_xlim(-0.6, 1.6)
bx.set_ylabel("field onset Δlog D$_{app}$ of the pair"); s3 = J["sec3_net27"]
bx.text(0.03, 0.97, f"network 27: D = {s3['D']:+.2f}, p = {s3['p']:.2f}", transform=bx.transAxes, va="top", fontsize=5.6, bbox=dict(fc="white", ec="none", alpha=0.85, pad=0.6), zorder=6); bx.set_ylim(-0.6, 1.55); ST.letter(bx, "b", dy_mm=3)
fig.text(0.02, 0.01, "Unlocked: the pair's widest path after stimulation (GK9o) crosses a reactivated link and its bottleneck rises ≥ 0.5 log.\nPre-registered (hb_field_prereg.md); 10,000 permutations.", fontsize=5.0, color=ST.INK2)
ST.save(fig, STEM)
