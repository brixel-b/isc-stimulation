"""Paper Fig. 3 (draft v2, 15 Dec 2026; v2: legend above the titles, panel-b axes limited to the usable signal, labels moved off the data): repeat (pre/post) cross-hole tests, FIELD DATA only.
a: INJ2-4 -> INJ1-4 pressure and Bourdet derivative, pre vs post, identical fitting window shaded, boundary arrival t_b dashed.
b: INJ1-1 -> INJ1-4, rate-normalised (pre 50, post 200 mL/min): boundary visible only after stimulation.
c: change in diffusivity per pair from Theis fits on identical windows (refit.csv, 23 usable pairs).
d: shift of the boundary arrival for the INJ2-4 pairs (pre-registered rule, field_boundary/pairs.csv).
Sources: data/rawcri_v12/v12_diag.pkl, dfnhm/examples/out/field_window_check/refit.csv, dfnhm/examples/out/field_boundary/pairs.csv."""
import os, sys, pickle, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
H = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(H, "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
OUT = sys.argv[1]
for e in (".png", ".pdf"): assert not os.path.exists(OUT + e), OUT + e
plt.rcParams.update({"font.size": 7, "axes.edgecolor": "#8a8a8a", "axes.linewidth": 0.7, "axes.titleweight": "bold", "axes.titlesize": 7.5,
                     "xtick.color": "#444444", "ytick.color": "#444444", "axes.titlelocation": "left"})
CP = {"pre": "#555555", "post": "#d95f02"}; INK = "#222222"
NM = lambda s: s[:-2].upper() + "-" + s[-1]          # inj2p4 -> INJ2-4
diag = pickle.load(open(os.path.join(ROOT, "data", "rawcri_v12", "v12_diag.pkl"), "rb"))
RF = pd.read_csv(os.path.join(EX, "out", "field_window_check", "refit.csv")); RF = RF[RF.usable]
BT = pd.read_csv(os.path.join(EX, "out", "field_boundary", "pairs.csv"))
Q = {("inj1p1", "pre"): 50.0, ("inj1p1", "post"): 200.0}  # mL/min (pairs.csv Qpre/Qpost); INJ2-4 667 mL/min both campaigns
fig = plt.figure(figsize=(180/25.4, 120/25.4))
ax_a = fig.add_axes([0.07, 0.55, 0.40, 0.35]); ax_b = fig.add_axes([0.57, 0.55, 0.40, 0.35])
ax_c = fig.add_axes([0.07, 0.10, 0.52, 0.33]); ax_d = fig.add_axes([0.69, 0.10, 0.28, 0.33])
def spines(ax):
    for s in ("top", "right"): ax.spines[s].set_visible(False)
# a
s, o = "inj2p4", "inj1p4"; r = RF[RF.pair == f"{s}>{o}"].iloc[0]; b = BT[BT.pair == f"{s}>{o}"].iloc[0]
ax_a.axvspan(r.ts_c/3600, r.te_c/3600, color="#e9eef7", zorder=0)
for c in ("pre", "post"):
    g = diag[(f"{s}-{o}", c)]; t, p = np.asarray(g["tb"])/3600, np.asarray(g["pb"]); td, d = np.asarray(g["td"])/3600, np.asarray(g["d"])
    k = (t > 0) & (p > 0); ax_a.loglog(t[k], p[k], "-", c=CP[c], lw=1.2)
    k = d > 0; ax_a.loglog(td[k], d[k], "--", c=CP[c], lw=0.9)
    ax_a.axvline(getattr(b, f"tb1_{c}")/3600, c=CP[c], lw=0.8, ls=":")
ax_a.set_title(f"a. {NM(s)} → {NM(o)} (667 mL/min both campaigns)"); ax_a.set_xlabel("time since injection start (h)"); ax_a.set_ylabel("Δp, derivative (kPa)")
ax_a.text(0.02, 0.97, f"Δlog D = {r.dlogD_common:+.2f}\nΔlog t_b = {b.dlogtb1:+.2f}", transform=ax_a.transAxes, va="top", fontsize=6.5, color=INK)
ax_a.set_xlim(5e-3, 80); ax_a.set_ylim(0.3, 150); spines(ax_a)
# b
s, o = "inj1p1", "inj1p4"; b = BT[BT.pair == f"{s}>{o}"].iloc[0]
for c in ("pre", "post"):
    g = diag[(f"{s}-{o}", c)]; q = Q[(s, c)]; t, p = np.asarray(g["tb"])/3600, np.asarray(g["pb"])/q; td, d = np.asarray(g["td"])/3600, np.asarray(g["d"])/q
    k = (t > 0) & (p > 0); ax_b.loglog(t[k], p[k], "-", c=CP[c], lw=1.2)
    k = d > 0; ax_b.loglog(td[k], d[k], "--", c=CP[c], lw=0.9)
    if bool(getattr(b, f"ok1_{c}")): ax_b.axvline(getattr(b, f"tb1_{c}")/3600, c=CP[c], lw=0.8, ls=":")
ax_b.set_title(f"b. {NM(s)} → {NM(o)} (rate 50 → 200 mL/min, normalised)"); ax_b.set_xlabel("time since injection start (h)"); ax_b.set_ylabel("Δp / Q, derivative / Q (kPa per mL/min)")
ax_b.text(0.02, 0.97, "boundary: none within 28 h before,\nat 1.7–2.9 h after (all 7 pairs)", transform=ax_b.transAxes, va="top", fontsize=6.5, color=INK)
ax_b.set_xlim(0.3, 35); ax_b.set_ylim(1e-3, 0.3); spines(ax_b)
# c
ORD = ["inj2p4", "inj1p4", "inj1p1", "prp1p3", "prp1p2"]; SC = {"inj2p4": "#1f4e9c", "inj1p4": "#4a90c2", "inj1p1": "#8e44ad", "prp1p3": "#e8202a", "prp1p2": "#f08080"}
x0 = 0; ticks = []
for sname in ORD:
    G = RF[RF.source == sname].sort_values("dlogD_common")
    if G.empty: continue
    xs = x0 + np.arange(len(G)); ax_c.scatter(xs, G.dlogD_common, s=16, c=SC[sname], edgecolor="white", lw=0.4, zorder=3)
    ax_c.scatter(xs, G.dlogD_orig, s=10, facecolor="none", edgecolor=SC[sname], lw=0.6, zorder=2)
    ticks.append((x0 + (len(G) - 1)/2, f"{NM(sname)}\n({len(G)})")); x0 += len(G) + (2.2 if len(G) == 1 else 1.2)
med = RF.dlogD_common.median(); npos = int((RF.dlogD_common > 0).sum())
ax_c.axhline(0, c="#8a8a8a", lw=0.6); ax_c.axhline(med, c=INK, lw=0.8, ls="--")
ax_c.text(-0.6, 1.18, f"median {med:+.2f} (×{10**med:.1f}); {npos}/{len(RF)} pairs > 0", ha="left", va="top", fontsize=6.5)
ax_c.set_xticks([t for t, _ in ticks]); ax_c.set_xticklabels([l for _, l in ticks]); ax_c.set_xlim(-1, x0 - 0.2)
ax_c.set_ylabel("Δlog D (post − pre)"); ax_c.set_title("c. Diffusivity change per pair, identical fitting windows"); spines(ax_c)
ax_c.legend(handles=[Line2D([], [], ls="", marker="o", ms=4, mfc="#555555", mec="white", label="identical windows"),
                     Line2D([], [], ls="", marker="o", ms=3.5, mfc="none", mec="#555555", label="each campaign's own window")],
            loc="lower right", fontsize=6, frameon=False, bbox_to_anchor=(1.0, -0.02))
# d
P = BT[(BT.source == "inj2p4")].copy(); P["usable"] = P.usable.astype(bool)
Pu = P[P.usable & P.dlogtb1.notna()].sort_values("dlogtb1")
y = np.arange(len(Pu)); ax_d.barh(y, Pu.dlogtb1, color="#1f4e9c", height=0.6)
ax_d.set_yticks(y); ax_d.set_yticklabels([NM(p.split(">")[1]) for p in Pu.pair], fontsize=6)
m2 = Pu.dlogtb1.median(); ax_d.axvline(m2, c=INK, lw=0.8, ls="--"); ax_d.axvline(0, c="#8a8a8a", lw=0.6)
ax_d.text(0.93, 0.6, f"median {m2:+.2f}\n(×{10**m2:.1f} earlier)\n{int((Pu.dlogtb1 > 0).sum())}/{len(Pu)} earlier", fontsize=6.3, va="bottom", ha="right")
ax_d.set_xlabel("Δlog t_b (pre − post)"); ax_d.set_title("d. Boundary arrival, INJ2-4 pairs"); spines(ax_d); ax_d.set_xlim(0, 0.95); ax_d.set_ylim(-0.6, len(Pu) + 1.6)
fig.legend(handles=[Line2D([], [], c=CP["pre"], lw=1.3, label="pre-stimulation"), Line2D([], [], c=CP["post"], lw=1.3, label="post-stimulation"),
                    Line2D([], [], c="#555555", lw=1.2, label="pressure"), Line2D([], [], c="#555555", lw=0.9, ls="--", label="Bourdet derivative"),
                    Line2D([], [], c="#555555", lw=0.8, ls=":", label="boundary arrival t_b"), plt.Rectangle((0, 0), 1, 1, fc="#e9eef7", label="identical fitting window (a)")],
           loc="upper center", ncol=6, fontsize=6.3, frameon=False, bbox_to_anchor=(0.5, 1.0))
fig.savefig(OUT + ".png", dpi=300); fig.savefig(OUT + ".pdf"); print("saved", OUT)
