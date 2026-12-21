"""CS summary (v1, 21 Dec 2026; isc_style): change in log10 T, S, D per usable pair (dots, bootstrap 95 % bars), grouped and coloured by
source, with the mixed-model estimate and its Kenward-Roger 95 % interval (black bar) and the reading.
usage (repository root): python3 dfnhm/examples/field_analysis/xhole_shift/fig_cs_changes_v1.py <out stem>"""
import os, sys, json, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..")); sys.path.insert(0, os.path.join(HERE, "..", "xhole_refit")); import isc_style as S, xr
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D as L
OUT = sys.argv[1]; S.apply(); R = xr.ROOT
P = pd.read_csv(f"{R}/out/cs/pairs_main.csv"); P = P[P.usable].copy(); J = json.load(open(f"{R}/out/cs/result.json"))["main"]
SRC = P.source.value_counts().index.tolist(); col = {s: S.QUAL[i] for i, s in enumerate(SRC)}; nm = lambda k: k[:-2].upper() + "-" + k[-1]
P["o"] = P.source.map({s: i for i, s in enumerate(SRC)}); P = P.sort_values(["o", "dlogD"]).reset_index(drop=True)
x = np.arange(len(P)) + P.o.values * 0.8; m_ = lambda s: s.replace("-", "−")
fig = S.figure(180, 82)
for j, (p, lab) in enumerate((("T", "Δlog T"), ("S", "Δlog S"), ("D", "Δlog D"))):
    ax = S.axes(fig, 17 + j * 58, 24, 41, 44); ax.axhline(0, c=S.SPC, lw=0.6)
    for k, r in P.iterrows():
        ax.plot([x[k]] * 2, [r[f"dlog{p}_lo"], r[f"dlog{p}_hi"]], c=col[r.source], lw=0.7, alpha=0.7)
        ax.plot(x[k], r[f"dlog{p}"], "o", ms=3.2, mfc=col[r.source], mec="white", mew=0.4)
    lm = J[p]["lmm"]; xe = x.max() + 2.2
    ax.plot([xe] * 2, lm["ci"], c=S.INK, lw=1.4); ax.plot(xe, lm["est"], "s", ms=4.2, c=S.INK)
    ax.set_xlim(-1, xe + 1.2); ax.set_xticks([]); ax.set_ylim(-1.0, 1.5); ax.set_ylabel(lab)
    for s_ in ax.spines.values(): s_.set_visible(True)
    txt = m_(f"{lm['est']:+.2f} (×{10 ** lm['est']:.2g}), p = {S.fmt_p(lm['p'])}") + ("\n" + J[p].get("reading", "supporting").lower() if p in "TS" else "\nsupporting")
    bb = ax.get_position(); fig.text(bb.x0, bb.y1 + 1.2 / 82, txt, fontsize=5.8, color=S.INK, ha="left", va="bottom", linespacing=1.3)
    S.letter(ax, "abc"[j], dx_mm=-12, dy_mm=7)
h = [L([], [], ls="", marker="o", ms=3.2, mfc=col[s], mec="white", label=f"{nm(s)} ({int((P.source == s).sum())})") for s in SRC] + \
    [L([], [], ls="", marker="s", ms=4.2, c=S.INK, label="mixed model, 95 %")]
fig.legend(handles=h, loc="lower left", ncol=5, fontsize=6, bbox_to_anchor=(14 / 180, 0.07), columnspacing=1.4)
fig.text(178 / 180, 0.01, f"{len(P)} pairs, {len(SRC)} sources; bars: bootstrap 95 % (percentile; may not centre on the estimate)", fontsize=5.6, color=S.INK2, ha="right", va="bottom")
S.save(fig, OUT)
