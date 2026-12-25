"""v3: neutral legend keys in b and e (v2 showed network 27's orange), letter a aligned with b and c; same data.
v2: verdict text on shorter lines (v1 ran past the right edge); same data.
Baseline check of the current model before stimulation (25 Dec 2026; display of the registered step D, baseline_prereg.md,
tags baseline-prereg/results-20261224; nothing recomputed). Replaces fig_p2n_80m_v2 (failed 80 m M-B step) as the baseline figure.
G1 (v16 upper bound, 8 m), 160 m closed edge, global scaling out/p2n/v16u8_L160_noflow/2a_choice.json, 13 screened networks (27-50).
a: field vs model pre-stimulation log onset per responding pair (model = field + stored residual; median over networks, bar = range;
   pairs silent in a network (residual = 1.0 penalty) left out of that network's value); b-e: D1-D4 per network with the registered bars.
M-B (G0) comparison values in the text box. Only network 27 of the 9 field-like networks is in this ensemble (the others come from E1).
usage (from dfnhm/examples/field_analysis/windows): python3 fig_baseline_v3.py -> figures_out/paper/fig_baseline_v3.png"""
import os, sys, json, glob, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_baseline_v3"); assert not os.path.exists(STEM + ".png")
sys.path.insert(0, os.path.dirname(WD)); import isc_style as ST
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, matplotlib.patches
from matplotlib.lines import Line2D
B = os.path.join(EX, "out", "baseline_v1"); SG = json.load(open(os.path.join(B, "v16u8", "summary.json"))); SM = json.load(open(os.path.join(B, "mb", "summary.json")))
R = {int(os.path.basename(f)[1:-5]): json.load(open(f)) for f in glob.glob(os.path.join(B, "v16u8", "r*.json"))}; NETS = sorted(R)
T = pd.read_csv(os.path.join(EX, "out", "windows", "targets.csv")); T = T[T.pre_class == "RESPONDS"]; FT = {f"{s}>{o}": (np.log10(t), bool(h)) for s, o, t, h in zip(T.source, T.obs, T.ton, T.heldout)}
rows = []
for k, (fl, ho) in FT.items():
    v = [R[n]["residuals"][k] for n in NETS if k in R[n]["residuals"] and R[n]["residuals"][k] != 1.0]
    nsil = sum(1 for n in NETS if R[n]["residuals"].get(k) == 1.0)
    if v: m = fl + np.array(v); rows.append(dict(f=fl, med=np.median(m), lo=m.min(), hi=m.max(), ho=ho, nsil=nsil))
ST.apply(); W, H = 180, 124; fig = ST.figure(W, H); C27 = ST.QUAL[5]; CG = ST.QUAL[0]
def netbars(ax, vals, bar, ylab, fmt_pct=False, vals2=None, lab2=None):
    x = np.arange(len(NETS)); c = [C27 if n == 27 else CG for n in NETS]
    ax.bar(x - (0.2 if vals2 is not None else 0), vals, 0.38 if vals2 is not None else 0.65, color=c, alpha=0.85, edgecolor="none", label="all pairs" if vals2 is not None else None)
    if vals2 is not None: ax.bar(x + 0.2, vals2, 0.38, color="none", edgecolor=c, lw=0.8, label=lab2)
    ax.axhline(bar, c=ST.POST, lw=0.9, ls=(0, (4, 2))); ax.set_xticks(x); ax.set_xticklabels(NETS, fontsize=5.4, rotation=90); ax.set_xlabel("network"); ax.set_ylabel(ylab)
# a
ax = ST.axes(fig, 14, 70, 44, 44); lim = (0.8, 4.9); xx = np.array(lim)
ax.fill_between(xx, xx - 0.5, xx + 0.5, color="#ececec", lw=0, zorder=0); ax.plot(lim, lim, c=ST.SPC, lw=0.7, zorder=1)
for r in rows:
    ax.plot([r["f"]] * 2, [r["lo"], r["hi"]], c=CG, lw=0.5, alpha=0.6, zorder=2)
    ax.plot(r["f"], r["med"], "o", ms=3.0, mfc="white" if r["ho"] else CG, mec=CG if not r["ho"] else ST.INK, mew=0.6, zorder=3)
ax.set_xlim(*lim); ax.set_ylim(*lim); ax.set_aspect("equal"); ax.set_xlabel("field log onset (s)"); ax.set_ylabel("model log onset (s)"); fig.text(3 / W, (70 + 40 + 2) / H, "a.", fontsize=9, fontweight="bold")
ax.text(0.04, 0.96, f"{len(rows)} responding pairs\nband: ±0.5 log (D1 bar)", transform=ax.transAxes, va="top", fontsize=5.4, bbox=dict(fc="white", ec="none", alpha=0.85, pad=0.4), zorder=5)
# b D1
bx = ST.axes(fig, 76, 70, 44, 40); netbars(bx, [R[n]["D1"]["all"] for n in NETS], 0.5, "D1: onset RMS (log)", vals2=[R[n]["D1"]["heldout"] for n in NETS], lab2="held-out pairs")
bx.legend(handles=[matplotlib.patches.Patch(fc="#8c8c8c", ec="none", label="all pairs"), matplotlib.patches.Patch(fc="none", ec="#8c8c8c", lw=0.8, label="held-out pairs")], loc="upper left", fontsize=5.2, frameon=False, ncol=2); bx.set_ylim(0, 1.25); ST.letter(bx, "b", dx_mm=-11, dy_mm=2)
# c D2
cx = ST.axes(fig, 132, 70, 44, 40); netbars(cx, [R[n]["D2"]["all"] for n in NETS], 0.6, "D2: silent pairs also silent", vals2=[R[n]["D2"]["heldout"] for n in NETS], lab2="held-out pairs")
cx.set_ylim(0, 1.15); ST.letter(cx, "c", dx_mm=-11, dy_mm=2)
# d D3
dx = ST.axes(fig, 14, 16, 44, 36); SRC = ["inj1p1", "inj1p4", "inj2p4"]; rng = np.random.default_rng(1)
for j, s in enumerate(SRC):
    v = [R[n]["D3"][s]["median_n"] for n in NETS if R[n]["D3"].get(s) and R[n]["D3"][s].get("median_n") is not None]
    dx.scatter(j + rng.uniform(-0.15, 0.15, len(v)), v, s=8, c=CG, alpha=0.7, lw=0); dx.plot([j - 0.25, j + 0.25], [np.median(v)] * 2, c=ST.INK, lw=1.1)
dx.axhline(2.0, c=ST.POST, lw=0.9, ls=(0, (4, 2))); dx.set_xticks(range(3)); dx.set_xticklabels(["INJ1-1", "INJ1-4", "INJ2-4"]); dx.set_xlim(-0.6, 2.6); dx.set_ylim(0.8, 3.1)
dx.set_ylabel("D3: flow dimension n\n(per-source median)"); ST.letter(dx, "d", dx_mm=-11, dy_mm=2)
# e D4
ex = ST.axes(fig, 76, 16, 44, 36); netbars(ex, [100 * R[n]["D4"]["edge_share"] for n in NETS], 10, "D4: edge flags (%)", vals2=[100 * R[n]["D4"]["up_excess"] for n in NETS], lab2="upward excess")
ex.set_ylim(0, 30); ex.legend(handles=[Line2D([], [], c=ST.POST, lw=0.9, ls=(0, (4, 2)), label="bar 10 %"), matplotlib.patches.Patch(fc="#8c8c8c", ec="none", label="downward flag"), matplotlib.patches.Patch(fc="none", ec="#8c8c8c", lw=0.8, label="upward excess")], loc="upper left", fontsize=5.2, frameon=False); ST.letter(ex, "e", dx_mm=-11, dy_mm=2)
ok = lambda b: "met" if b else "NOT met"
txt = (f"Registered step D (24 Dec), G1, 13 networks\n\nD1 onset RMS: {SG['D1_all']:.2f} (held-out {SG['D1_heldout']:.2f})\n   bar ≤ 0.5 — {ok(SG['pass']['D1'])}\n"
       f"D2 silent agreement: {SG['D2_all']:.2f} (held-out {SG['D2_heldout']:.2f})\n   bar ≥ 0.6 — {ok(SG['pass']['D2'])}\nD3 n: 1.0 / 1.0 / 1.0 — bar < 2 — {ok(SG['pass']['D3'])}\n"
       f"D4 edge: {100*SG['D4_edge']:.0f} % / {100*SG['D4_up']:.1f} % — {ok(SG['pass']['D4'])}\n\nVerdict: {SG['verdict']}\n"
       f"M-B comparison: D1 {SM['D1_all']:.2f}, D2 {SM['D2_all']:.2f}\n   ({SM['verdict'].replace('BASELINE ', '')})\n\nOrange: network 27 (the only field-like network\nin this ensemble).")
fig.text(129 / W, 52 / H, txt, va="top", fontsize=5.3, color=ST.INK)
fig.text(14 / W, 3 / H, "Model records processed as the field data (same noise threshold, rate and duration per pair). Fitted pairs entered the global scaling; held-out pairs did not.", fontsize=5.0, color=ST.INK2)
ST.save(fig, STEM)
