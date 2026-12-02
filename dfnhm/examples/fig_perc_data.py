"""Data counterpart of concept_percolation_v2 panels a-b: 5 statistical DFNs x 16 seeds x 6 stimulated fault patches.
p = local conductive fraction (T >= 1e-8 m2/s, length-weighted) within 5 m of the patch interval.
Classes (before stimulation, invasion percolation): backbone T_join = T_span; margin within 2 decades; isolated > 2 decades below."""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]  # project root
import numpy as np, pandas as pd, matplotlib.pyplot as plt
from scipy.optimize import curve_fit
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7, "axes.linewidth": 0.6, "axes.edgecolor": "#5a5a5a",
                     "xtick.color": "#5a5a5a", "ytick.color": "#5a5a5a", "xtick.major.width": 0.6, "ytick.major.width": 0.6})
INK, INK2 = "#222222", "#777777"; BLUE, ORNG, GREYC = "#1f5fc9", "#d98c1f", "#8a8a8a"
d = pd.read_csv("out/concept_campaign/patch_tests.csv"); d = d[d.logr.notna()].copy()
d["c"] = np.where(d.logr > -1e-6, "backbone", np.where(d.logr > -2, "margin", "isolated"))
d["lC0"], d["lC1"] = [np.log10(np.clip(d[k], 1e-12, None)) for k in ("C0", "C1")]; d["dC"] = d.lC1 - d.lC0
R = "5"; x0, x1 = f"ploc0_{R}", f"ploc1_{R}"
ev = d[d["mode"] == "events"]; rot = d[d["mode"] == "events_rot"]
VARS = ["sparse", "short", "baseline", "long", "dense"]; LS = dict(zip(VARS, [(0, (1, 1)), (0, (3, 1)), "-", (0, (5, 1, 1, 1)), (0, (6, 2))]))
CL = {"backbone": (ORNG, "on the backbone"), "margin": (BLUE, "at a cluster margin")}
# all states (before + after, real and rotated) give the p -> connectivity / conductance relation
st = pd.concat([pd.DataFrame(dict(var=d["var"], p=d[x0], conn=d.conn0, lC=d.lC0)), pd.DataFrame(dict(var=d["var"], p=d[x1], conn=d.conn1, lC=d.lC1))])
bins = np.linspace(0.1, 0.95, 13); bc = 0.5*(bins[1:] + bins[:-1])
def binned(g, col, f=np.mean):
    i = np.digitize(g.p, bins) - 1; out = np.full(len(bc), np.nan)
    for k in range(len(bc)):
        if (i == k).sum() >= 8: out[k] = f(g[col].values[i == k])
    return out
lg = lambda p, p0, w: 1/(1 + np.exp(-(p - p0)/w))
(p0, w), cov = curve_fit(lg, st.p, st.conn.astype(float), p0=(0.6, 0.05))
print(f"logistic fit: p0 = {p0:.3f} +- {np.sqrt(cov[0,0]):.3f}, width = {w:.3f}")
fig, (a, b, c) = plt.subplots(1, 3, figsize=(7.2, 2.35), gridspec_kw=dict(width_ratios=[1, 1, 0.8], wspace=0.55))
pp = np.linspace(0.1, 0.95, 200)
for v in VARS:
    g = st[st["var"] == v]
    a.plot(bc, binned(g, "conn"), c=INK2, lw=0.6, ls=LS[v], alpha=0.8)
    b.plot(bc, binned(g, "lC", np.median), c=INK2, lw=0.6, ls=LS[v], alpha=0.8)
a.plot(pp, lg(pp, p0, w), c=INK, lw=1.8, zorder=3); b.plot(bc, binned(st, "lC", np.median), c=INK, lw=1.8, zorder=3)
for ax_ in (a, b):
    ax_.axvline(p0, c=INK2, lw=0.6, ls=(0, (3, 2))); ax_.axvspan(0.1, p0, color="#f3f3f3", lw=0, zorder=0)
a.text(p0 - 0.01, 1.03, f"fitted p$_c$ ≈ {p0:.2f}", ha="right", va="bottom", fontsize=6.2, color=INK2)
# class medians: before (open) -> after (filled), real event clouds
for k, (col, lab) in CL.items():
    g = ev[ev.c == k]; px0, px1 = g[x0].median(), g[x1].median()
    for ax_, y0, y1 in ((a, g.conn0.mean(), g.conn1.mean()), (b, g.lC0.median(), g.lC1.median())):
        ax_.annotate("", xy=(px1, y1), xytext=(px0, y0), arrowprops=dict(arrowstyle="-|>", color=col, lw=1.3, mutation_scale=8, shrinkA=4, shrinkB=4), zorder=5)
        ax_.plot(px0, y0, "o", mfc="white", mec=col, mew=1.3, ms=5.5, zorder=6); ax_.plot(px1, y1, "o", c=col, ms=5.5, zorder=6)
a.set(xlim=(0.1, 0.95), ylim=(-0.04, 1.12), ylabel="fraction of patches connected\nto the backbone", xlabel="local conductive fraction, p")
b.set(xlim=(0.1, 0.95), ylabel="log conductance,\npatch to edge (m²/s)", xlabel="local conductive fraction, p")
# c: change in conductance by class, per network, real vs rotated clouds
for j, v in enumerate(VARS):
    for k, (col, _) in CL.items():
        off = {"backbone": -0.14, "margin": 0.14}[k]
        for mo, g, mk in (("real", ev, "o"), ("rot", rot, "o")):
            s = g[(g["var"] == v) & (g.c == k)].dC
            if len(s) < 5: continue
            c.plot(s.median(), j + off, mk, ms=4.2, c=col if mo == "real" else "white", mec=col, mew=1.0, zorder=4 if mo == "real" else 3)
c.set_yticks(range(len(VARS))); c.set_yticklabels(VARS); c.invert_yaxis(); c.axvline(0, c=INK2, lw=0.6)
c.set_xlabel("Δ log conductance\n(median per class)"); c.set_ylim(len(VARS) - 0.5, -0.5)
for ax_ in (a, b, c): ax_.spines[["top", "right"]].set_visible(False)
h = [plt.Line2D([], [], c=col, lw=1.3, marker="o", ms=4, label=lab) for col, lab in CL.values()]
h += [plt.Line2D([], [], ls="none", marker="o", mfc="white", mec=INK, ms=4, label="before"), plt.Line2D([], [], ls="none", marker="o", c=INK, ms=4, label="after (real clouds)")]
fig.legend(handles=h, loc="upper center", bbox_to_anchor=(0.36, -0.08), ncol=4, fontsize=6, frameon=False, handlelength=1.6)
hv = [plt.Line2D([], [], c=INK2, lw=0.7, ls=LS[v], label=v) for v in VARS] + [plt.Line2D([], [], c=INK, lw=1.8, label="all networks")]
fig.legend(handles=hv, loc="upper center", bbox_to_anchor=(0.36, -0.15), ncol=6, fontsize=6, frameon=False, handlelength=2.4, title="thin lines: binned per network", title_fontsize=6)
hc = [plt.Line2D([], [], ls="none", marker="o", c=INK, ms=4, label="real clouds"), plt.Line2D([], [], ls="none", marker="o", mfc="white", mec=INK, ms=4, label="rotated clouds")]
c.legend(handles=hc, loc="upper center", bbox_to_anchor=(0.5, -0.38), ncol=1, fontsize=6, frameon=False)
for ax_, t in zip((a, b, c), "abc"): ax_.text(-0.3 if t != "c" else -0.42, 1.06, t + ".", transform=ax_.transAxes, fontsize=9, fontweight="bold")
out = str(_ROOT / "figures_out") + "/perc_data_v6"; fig.savefig(out + ".png", dpi=300, bbox_inches="tight"); fig.savefig(out + ".pdf", bbox_inches="tight")
print(ev.groupby("c").agg(n=("dC", "size"), p_before=(x0, "median"), p_after=(x1, "median"), conn_before=("conn0", "mean"), conn_after=("conn1", "mean"), dC=("dC", "median")).round(2))
print(rot.groupby("c").dC.median().round(2))
