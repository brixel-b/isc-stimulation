"""Kinematic reconstruction of the six stimulations (Phase 3, pre-registered 13 Dec 2026, tag p3-prereg-20261213; M-B results tag
p3-mb-results-20261215, v15 tag p3-v15-results-20261215). Plots only frozen outputs (out/p3_mb, out/p3_v15, figures_out/p3_*_summary.json).
a, b: primary connectivity metric C (median over the 10 injection intervals of the invasion-percolation bottleneck to 25 m, log10 m2/s)
after each step, chronological order, cumulative; thin lines = the best-fit networks of each model (M-B 10, v15 9), thick = median; M-B (main) and v15 (sensitivity).
a = variant A (local, 1.5 m), b = variant B (Villiger activated patch). c: how often each stimulation ranks first by leave-one-out
attribution over the 50 states (10 best fits + 40 RML), A and B; the pre-registered rule (>= 80 % under A and B) is marked.
usage (repository root): python3 dfnhm/examples/field_analysis/p3_plots/fig_p3_sequence_v1.py <out stem>"""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..")); import isc_style as S
import matplotlib.pyplot as plt
EX = os.path.abspath(os.path.join(HERE, "..", "..")); OUT = sys.argv[1]
SEQ = ["base", "HS2", "HS4", "HS5", "HS3", "HS8", "HS1"]
import glob, re
NETS = {m: sorted({int(re.search(r"steps_r(\d+)_", f).group(1)) for f in glob.glob(f"{EX}/out/p3_{m}/steps_r*_A_base.json")}) for m in ("mb", "v15")}
def C(model, var):
    return np.array([[json.load(open(f"{EX}/out/p3_{model}/steps_r{n}_{var}_{s}.json"))["C"] for s in SEQ] for n in NETS[model]])
SUM = {m: json.load(open(f"{EX}/figures_out/p3_{m}_summary.json")) for m in ("mb", "v15")}
S.apply(); W, H = 180, 70; fig = S.figure(W, H)
axA = S.axes(fig, 15, 13, 46, 48); axB = S.axes(fig, 70, 13, 46, 48); axC = S.axes(fig, 132, 13, 44, 48)
x = np.arange(len(SEQ)); xl = ["before"] + SEQ[1:]
for ax, var, ttl in ((axA, "A", "A: local (1.5 m)"), (axB, "B", "B: activated patch")):
    for m, key, off in (("v15", "v15", 0.08), ("mb", "M-B", -0.08)):
        c = C(m, var); col = S.MODEL[key]
        for row in c: ax.plot(x + off, row, color=col, lw=0.45, alpha=0.35, zorder=2)
        ax.plot(x + off, np.median(c, axis=0), color=col, lw=1.6, marker="o", ms=3, zorder=4, label=f"{key}")
    ax.set_xticks(x); ax.set_xticklabels(xl, fontsize=6, rotation=0)
    for t, s in zip(ax.get_xticklabels(), SEQ):
        if s in S.HSC: t.set_color(S.HSC[s] if s not in ("HS1",) else "#c46a9b")
    ax.set_title(ttl, fontsize=7, loc="left", pad=3, color=S.INK, x=0.07); ax.set_xlim(-0.4, 6.4); ax.set_ylim(-10.0, -5.6)
    if ax is axA: ax.set_ylabel("connectivity C, log₁₀ T* (m² s⁻¹)")
    else: ax.set_yticklabels([])
    ax.set_xlabel("after stimulation (chronological)")
axA.legend(loc="upper left", fontsize=6, handlelength=1.6, title=f"median of {len(NETS['mb'])} (M-B), {len(NETS['v15'])} (v15) networks", title_fontsize=5.6)
# c: first-rank frequency
st = SEQ[1:]; w = 0.38; xc = np.arange(len(st))
for j, (var, hatch) in enumerate((("A", None), ("B", "////"))):
    f = [SUM["mb"]["attribution"]["per_variant"][var]["first_freq"][s] for s in st]
    axC.bar(xc + (j - 0.5) * w, f, width=w, color=[S.HSC[s] for s in st], edgecolor="white" if hatch is None else [S.HSC[s] for s in st],
            hatch=hatch, fill=hatch is None, lw=0.8, label=f"variant {var}")
axC.axhline(0.8, color=S.INK2, lw=0.7, ls=(0, (3, 2))); axC.text(5.4, 0.82, "rule: ≥ 80 % under A and B", ha="right", va="bottom", fontsize=5.6, color=S.INK2)
axC.set_xticks(xc); axC.set_xticklabels(st, fontsize=6); axC.set_ylim(0, 1.0); axC.set_xlim(-0.6, 5.6)
axC.set_ylabel("share of 50 states ranked first"); axC.set_title("most important stimulation (M-B)", fontsize=7, loc="left", pad=3, color=S.INK, x=0.07)
axC.legend(loc="upper right", fontsize=6, bbox_to_anchor=(1.0, 0.78)); axC.text(0.02, 0.985, "not resolved", transform=axC.transAxes, fontsize=6, fontweight="bold", va="top", color=S.INK)
S.letter(axA, "a", dx_mm=-1); S.letter(axB, "b", dx_mm=-1); S.letter(axC, "c", dx_mm=-1)
S.save(fig, OUT)
