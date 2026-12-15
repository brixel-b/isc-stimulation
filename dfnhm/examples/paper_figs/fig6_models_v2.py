"""Paper Fig. 6 (draft v2, 15 Dec 2026; v2: bottom row taller and closer to the maps, panel-h labels clear of the title): network models as supporting evidence. MODEL panels a-d, h; FIELD vs MODEL panels e-g. Post hoc, descriptive.
Models are uncoupled: stress-dependent initial apertures, frozen network during tests, stimulation as a prescribed aperture increase (variants A, B), geometry fixed.
a-d: critical path joining the 10 injection intervals, best network 36, pre and after the sequence (variant A), M-B and v15 (out/perc_best_v2/*.npz).
e-f: INJ2-4 test, field vs M-B simulation, two pairs (v12_diag.pkl; out/sim_boundary/mb.npz).
g: boundary-arrival shift per INJ2-4 pair, field vs simulations (field_boundary/pairs.csv; sim_boundary/*.npz).
h: bottleneck transmissivity T* of the injection-interval backbone, pre and after the sequence, and share of the pre backbone kept."""
import os, sys, pickle, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
H = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(H, "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
OUT = sys.argv[1]
for e in (".png", ".pdf"): assert not os.path.exists(OUT + e), OUT + e
plt.rcParams.update({"font.size": 7, "axes.edgecolor": "#8a8a8a", "axes.linewidth": 0.7, "axes.titleweight": "bold", "axes.titlesize": 7.2, "axes.titlelocation": "left"})
LAB = {"mb": "M-B", "v15": "v15"}; COL = {"mb": "#8e44ad", "v15": "#2a6fdb"}; PRE, POST = "#333333", "#d95f02"
NM = lambda s: s[:-2].upper() + "-" + s[-1]
D = {m: np.load(os.path.join(EX, "out", "perc_best_v2", f"{m}.npz"), allow_pickle=True) for m in LAB}
S = {m: np.load(os.path.join(EX, "out", "sim_boundary", f"{m}.npz")) for m in LAB}
diag = pickle.load(open(os.path.join(ROOT, "data", "rawcri_v12", "v12_diag.pkl"), "rb"))
BT = pd.read_csv(os.path.join(EX, "out", "field_boundary", "pairs.csv")); BT = BT[(BT.source == "inj2p4") & BT.usable.astype(bool) & BT.dlogtb1.notna()]
norm = matplotlib.colors.Normalize(-11, -5)
fig = plt.figure(figsize=(180/25.4, 165/25.4))
W_ = 0.235; mx = [0.005, 0.255, 0.51, 0.76]
def mapax(i, m, st, letter):
    ax = fig.add_axes([mx[i], 0.50, W_, 0.44]); d = D[m]; seg = d["seg"]; lt = d[f"{st}|logT"]
    iv = np.array([p for n, p in zip(d["wells_names"], d["wells_xy"]) if n.startswith("inj")]); c = 0.5*(iv.min(0) + iv.max(0)); Wm = 14
    mid = seg.mean(1); win = (np.abs(mid[:, 0] - c[0]) <= Wm + 2) & (np.abs(mid[:, 1] - c[1] - 2) <= Wm + 6) & ~d["bh"]
    ax.add_collection(LineCollection(seg[win & ~d["tun"]], colors=plt.cm.Greys(0.15 + 0.45*norm(np.clip(lt[win & ~d["tun"]], -11, -5))), lw=0.35))
    ax.add_collection(LineCollection(seg[win & d["tun"]], colors="#777777", lw=1.8))
    B0 = set(d["pre|backbone"].tolist()); bk = d[f"{st}|backbone"]; same = np.array([k in B0 for k in bk], bool)
    if st != "pre": ax.add_collection(LineCollection(seg[win & d[f"{st}|opened"]], colors="#f4a3a3", lw=2.4, zorder=2))
    ax.add_collection(LineCollection(seg[bk[same]], colors=COL[m], lw=1.3, zorder=3))
    if st != "pre": ax.add_collection(LineCollection(seg[bk[~same]], colors=POST, lw=1.5, zorder=4))
    p = seg[int(d[f"{st}|bottleneck"])].mean(0); ax.scatter(*p, marker="*", s=60, color="#ffd700", edgecolor="black", lw=0.5, zorder=8)
    for n, q in zip(d["wells_names"], d["wells_xy"]):
        inj = n.startswith("inj"); ax.scatter(*q, s=10 if inj else 5, facecolor="white" if inj else "#bbbbbb", edgecolor="black", lw=0.5, zorder=6)
    ax.set_xlim(c[0] - Wm, c[0] + Wm); ax.set_ylim(c[1] - Wm - 4, c[1] + Wm + 8); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
    kept = len(set(bk.tolist()) & B0)/len(B0)
    ax.set_title(f"{letter}. {LAB[m]}, " + ("pre-stimulation" if st == "pre" else f"after sequence ({st})") + f"\nT* = 10^{float(d[f'{st}|Tstar_inj']):.2f} m²/s" + ("" if st == "pre" else f", {100*kept:.0f} % kept"), color=COL[m], fontsize=6.8)
    if letter == "a": ax.plot([c[0] - Wm + 1.5, c[0] - Wm + 6.5], [c[1] - Wm - 2.5]*2, c="k", lw=1); ax.text(c[0] - Wm + 4, c[1] - Wm - 2, "5 m", ha="center", fontsize=5.5)
for i, (m, st, L) in enumerate([("mb", "pre", "a"), ("mb", "A", "b"), ("v15", "pre", "c"), ("v15", "A", "d")]): mapax(i, m, st, L)
fig.legend(handles=[Line2D([], [], c=COL["mb"], lw=1.3, label="backbone, kept from pre (M-B purple, v15 blue)"), Line2D([], [], c=POST, lw=1.5, label="backbone segment new after stimulation"),
                    Line2D([], [], c="#f4a3a3", lw=2.4, label="segments opened (prescribed Δb)"), Line2D([], [], ls="", marker="*", ms=7, mfc="#ffd700", mec="black", label="bottleneck T*"),
                    Line2D([], [], c="#777777", lw=1.8, label="tunnel (drained)"), Line2D([], [], ls="", marker="o", ms=4, mfc="white", mec="black", label="injection interval")],
           loc="upper center", ncol=3, fontsize=5.8, frameon=False, bbox_to_anchor=(0.5, 0.505))
# e-f curves
def curves(ax, o, letter):
    k = f"inj2p4>{o}"
    for c, col in (("pre", PRE), ("post", POST)):
        g = diag[(f"inj2p4-{o}", c)]; td, d = np.asarray(g["td"])/3600, np.asarray(g["d"]); ok = d > 0; ax.loglog(td[ok], d[ok], "-", c=col, lw=1.3)
    for st, col, ls in (("pre", PRE, "--"), ("A", POST, "--"), ("B", POST, ":")):
        td, d = S["mb"][f"{st}|{k}|td"]/3600, S["mb"][f"{st}|{k}|d"]; ok = d > 0; ax.loglog(td[ok], d[ok], ls, c=col, lw=1.0)
    ax.set_xlim(1e-2, 80); ax.set_ylim(2e-1, 5e1); ax.set_title(f"{letter}. INJ2-4 → {NM(o)}: field vs M-B"); ax.set_xlabel("time (h)")
    for s in ("top", "right"): ax.spines[s].set_visible(False)
ax_e = fig.add_axes([0.07, 0.07, 0.19, 0.31]); ax_f = fig.add_axes([0.31, 0.07, 0.19, 0.31])
curves(ax_e, "inj1p4", "e"); curves(ax_f, "inj1p1", "f"); ax_e.set_ylabel("Bourdet derivative (kPa)")
ax_e.legend(handles=[Line2D([], [], c=PRE, lw=1.3, label="field, pre"), Line2D([], [], c=POST, lw=1.3, label="field, post"), Line2D([], [], c=PRE, lw=1, ls="--", label="model, pre"),
                     Line2D([], [], c=POST, lw=1, ls="--", label="model, post A"), Line2D([], [], c=POST, lw=1, ls=":", label="model, post B")], fontsize=5.3, frameon=False, loc="lower center")
# g boundary shift field vs sim
ax_g = fig.add_axes([0.57, 0.07, 0.19, 0.31]); rows = []
for x in BT.itertuples():
    k = x.pair; r = dict(pair=k, field=x.dlogtb1)
    for m in LAB:
        for v in ("A", "B"):
            Sm = S[m]; ok = f"pre|{k}|ok" in Sm and bool(Sm[f"pre|{k}|ok"]) and bool(Sm[f"{v}|{k}|ok"])
            r[f"{m}_{v}"] = np.log10(float(Sm[f"pre|{k}|tb"])/float(Sm[f"{v}|{k}|tb"])) if ok else np.nan
    rows.append(r)
G = pd.DataFrame(rows); cols = [("field", "field", "#555555"), ("mb_A", "M-B A", COL["mb"]), ("mb_B", "M-B B", COL["mb"]), ("v15_A", "v15 A", COL["v15"]), ("v15_B", "v15 B", COL["v15"])]
for i, (c, l, col) in enumerate(cols):
    v = G[c].dropna().values; ax_g.scatter(np.full(len(v), i) + np.linspace(-0.15, 0.15, len(v)), v, s=9, color=col, alpha=0.8, zorder=3,
                                           marker="o" if (c == "field" or c.endswith("A")) else "s")
    ax_g.plot([i - 0.28, i + 0.28], [np.median(v)]*2, c="k", lw=1.0, zorder=4)
ax_g.axhline(0, c="#8a8a8a", lw=0.6); ax_g.set_xticks(range(len(cols))); ax_g.set_xticklabels([l for _, l, _ in cols], fontsize=5.8, rotation=30)
ax_g.set_ylabel("Δlog t_b (pre − post)"); ax_g.set_title(f"g. Boundary shift, INJ2-4 ({len(G)} pairs)")
for s in ("top", "right"): ax_g.spines[s].set_visible(False)
# h T* and kept
ax_h = fig.add_axes([0.82, 0.07, 0.16, 0.31])
for j, m in enumerate(LAB):
    d = D[m]; y = [float(d[f"{st}|Tstar_inj"]) for st in ("pre", "A", "B")]; B0 = set(d["pre|backbone"].tolist())
    ax_h.plot([0, 1, 2], y, "-o", c=COL[m], ms=3.5, lw=1.1, label=LAB[m])
    for st, xx in (("A", 1), ("B", 2)):
        kept = len(set(d[f"{st}|backbone"].tolist()) & B0)/len(B0); ax_h.text(xx + 0.08, y[xx] + (0.12 if m == "mb" else -0.22), f"{100*kept:.0f}%", fontsize=5.3, color=COL[m])
ax_h.set_ylim(-10.4, -8.0); ax_h.set_xticks([0, 1, 2]); ax_h.set_xticklabels(["pre", "A", "B"]); ax_h.set_xlim(-0.3, 2.6); ax_h.set_ylabel("log T* (m²/s)"); ax_h.set_title("h. Bottleneck T*\n(% of pre backbone kept)")
ax_h.legend(fontsize=5.5, frameon=False, loc="lower right")
for s in ("top", "right"): ax_h.spines[s].set_visible(False)
fig.savefig(OUT + ".png", dpi=300); fig.savefig(OUT + ".pdf"); print("saved", OUT); print(G.round(2).to_string()); print(G.median(numeric_only=True).round(2).to_dict())
