"""PRP1-2 pulse tests, pre vs post stimulation: normalised pressure decay (DESCRIPTIVE check, 16 Dec 2026, Bernard's archives
2_preHS_pt.zip / postHS_pt.zip, extracted to /tmp/pt_pre_x and /tmp/pt_post2_x after a path check). Curves are the normalised decay
series used for the original Neuzil fits (column 3 of preHs_prp1p2_{1,2}_raw.txt and '_dp input/prp1p2/pt_prp1p2_{a,b,c}.txt');
preHs_prp1p2_3_raw.txt is byte-identical to _2 and is not plotted. Style of fig_spacetime_dk.
usage: python3 field_analysis/pulse_check/fig_prp1p2_pulses_v1.py <pre dir> <post dir> <out stem>"""
import os, sys, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
PRE, POST, OUT = sys.argv[1:4]
for e in (".png", ".pdf"): assert not os.path.exists(OUT + e), OUT + e
INK, INK2, SPC = "#222222", "#6b6b6b", "#8a8a8a"
plt.rcParams.update({"font.size": 7, "font.family": "DejaVu Sans", "axes.linewidth": 0.9, "axes.edgecolor": SPC, "xtick.major.width": 0.7, "ytick.major.width": 0.7,
                     "xtick.major.size": 2.5, "ytick.major.size": 2.5, "xtick.color": INK, "ytick.color": INK, "axes.labelcolor": INK})
R = [("pre 1 (10 Jan)", f"{PRE}/preHs_prp1p2_1_raw.txt", "#2166ac", "-"), ("pre 2 (10 Jan)", f"{PRE}/preHs_prp1p2_2_raw.txt", "#2166ac", "--"),
     ("post a (6 Mar)", f"{POST}/_dp input/prp1p2/pt_prp1p2_a.txt", "#b2182b", "-"), ("post b (9 Mar)", f"{POST}/_dp input/prp1p2/pt_prp1p2_b.txt", "#b2182b", "--"),
     ("post c (9 Mar)", f"{POST}/_dp input/prp1p2/pt_prp1p2_c.txt", "#b2182b", ":")]
fig, ax = plt.subplots(figsize=(90/25.4, 65/25.4)); fig.subplots_adjust(left=0.14, right=0.97, top=0.88, bottom=0.17)
for lab, f, c, ls in R:
    d = np.loadtxt(f); t, p, y = d[:, 0], d[:, 1], d[:, 2]; m = t > 0
    t50 = t[np.argmax(y <= 0.5)]; ax.plot(t[m], y[m], c=c, ls=ls, lw=1.1, label=f"{lab}: Δp₀ {p[0]:.0f} kPa, t½ {t50:.0f} s")
ax.set_xscale("log"); ax.set_xlim(0.8, 1000); ax.set_ylim(-0.05, 1.05); ax.axhline(0.5, c=SPC, lw=0.5, ls=(0, (2, 2)))
for s in ("top", "right"): ax.spines[s].set_visible(False)
ax.set_xlabel("time since shut-in (s)"); ax.set_ylabel("normalised pressure Δp/Δp₀")
ax.set_title("PRP1-2 pulse tests: post decays faster", loc="left", fontsize=7, fontweight="bold", color=INK, pad=6)
ax.legend(fontsize=5.6, frameon=False, loc="upper right")
fig.savefig(OUT + ".png", dpi=300); fig.savefig(OUT + ".pdf"); print("saved", OUT)
