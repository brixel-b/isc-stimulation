import sys, os, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection, LineCollection
from matplotlib.lines import Line2D
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from gts_geom import load; from fault_traces import traces
MODEL = sys.argv[1]                                      # theis | barker
SCHEME = sys.argv[2] if len(sys.argv) > 2 else "bluered"  # bluered | bluebrown
INK, INK2 = "#222222", "#6b6b6b"
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans"})
bh, tun, pk = load(); M = pd.read_csv("data/interval_midpoints.csv", index_col=0)
P = np.vstack([v for k, v in bh.items() if k in ("INJ1","INJ2","PRP1","PRP2","PRP3")]); c0 = P.mean(0)
_, _, Vt = np.linalg.svd(P - c0, full_matrices=False)
pr = lambda X: np.c_[(np.atleast_2d(X) - c0) @ Vt[1], -(np.atleast_2d(X) - c0) @ Vt[0]]     # orthographic view, collars at top
FT = traces(c0, Vt)
o = pd.read_csv("data/connectivity_indicators.csv")
AP = pd.read_csv("data/aperture_all_intervals.csv", index_col=0)
AP["sig"] = AP.dlogk.abs() > 2*AP.se_d
C_OPEN, C_CLOSE, C_NS = "#1b9e77", "#d95f02", "#9a9a9a"
RS = lambda db: 22 + 2.0*abs(db)                      # ring area (pt^2) grows with |Δb|
if MODEL == "theis": o["C"] = -np.log10(o.S_theis); lab = r"Theis: $-\log S_{app}$"
else: o["C"] = np.log10(o.D_barker); lab = r"Barker: $\log D$"
o = o[o.source.str[:4] != o.obs.str[:4]].copy()            # drop pairs along the same borehole
def seg_dist(p, A, B):
    t = np.clip(np.dot(p - A, B - A)/np.dot(B - A, B - A), 0, 1); return np.linalg.norm(p - (A + t*(B - A)))
def along_borehole(s_, r_):
    a, b = pr(M.loc[s_].values)[0], pr(M.loc[r_].values)[0]
    for k, v in bh.items():
        if k not in ("INJ1","INJ2","PRP1","PRP2","PRP3"): continue
        pv = pr(v); A, B = pv[0], pv[-1]
        if all(seg_dist(a + f*(b - a), A, B) < 0.8 for f in np.linspace(0, 1, 9)): return True
    return False
o = o[[not along_borehole(a, b) for a, b in zip(o.source, o.obs)]].copy()
lo, hi = np.nanmin(o.C), np.nanmax(o.C); o["Cn"] = (o.C - lo)/(hi - lo)
# interval (node) strength = sum of connectivity of all its links in that period
from matplotlib.colors import LinearSegmentedColormap
STR = {}
for ph in ("pre", "post"):
    g_ = o[(o.phase == ph) & o.Cn.notna()]
    for nd in set(g_.source) | set(g_.obs): STR[(ph, nd)] = g_[(g_.source == nd) | (g_.obs == nd)].Cn.sum()
smax = max(STR.values())
CMAP = LinearSegmentedColormap.from_list("conn", plt.cm.Blues(np.linspace(0.25, 1.0, 256)))
SRC = ["inj1p1","inj1p4","inj2p4","inj2p5","prp1p1","prp1p2","prp1p3","prp2p2"]
col = {s: plt.cm.tab10.colors[i] for i, s in enumerate(SRC)}
EXTRA = {"inj1p2": "#bcbd22", "inj1p3": "#17becf", "inj1p5": "#393b79"}; col.update(EXTRA)
name = lambda k: f"{k[:4].upper()}.{k[4:].upper()}"
WMIN, WMAX = 0.25, 7.0
EDGE = "#6cb4ee"
W = lambda cn: WMIN*(WMAX/WMIN)**cn            # width grows geometrically (log-scaled) with connectivity
# change per link (post - pre); new links counted from 0, lost links to 0
pv = o.pivot_table(index=["source","obs"], columns="phase", values="Cn", aggfunc="first")
stat = o.drop_duplicates(["source","obs"]).set_index(["source","obs"]).status
present = o.assign(one=1).pivot_table(index=["source","obs"], columns="phase", values="one", aggfunc="first").fillna(0)
DL = []
for key in pv.index.union(present.index):
    pre_ok, post_ok = present.loc[key].get("pre", 0) == 1, present.loc[key].get("post", 0) == 1
    cpre = pv.loc[key].get("pre", np.nan) if key in pv.index else np.nan; cpost = pv.loc[key].get("post", np.nan) if key in pv.index else np.nan
    if (pre_ok and not np.isfinite(cpre)) or (post_ok and not np.isfinite(cpost)): DL.append((key, np.nan, stat[key])); continue
    DL.append((key, (cpost if post_ok else 0.0) - (cpre if pre_ok else 0.0), stat[key]))
DL = pd.DataFrame([(k[0], k[1], d, st) for k, d, st in DL], columns=["source","obs","dC","status"])
DMAX = np.nanmax(np.abs(DL.dC)); LOSS = {"bluered": ["#8c2d1c", "#e0623a", "#f2c4ae"], "bluebrown": ["#6b3d0f", "#b5782e", "#e6cfa8"]}[SCHEME]
DCMAP = LinearSegmentedColormap.from_list("div", LOSS + ["#e9e9e9", "#a9cdf0", "#3a86d6", "#0b3b7a"])   # loss - neutral grey - gain (blue)
STC = {"gain": ("#08245e", "#6f9be6"), "loss": ("#2a0845", "#a888d2")}   # (new/lost, changed)
CMG = LinearSegmentedColormap.from_list("g", ["#b9c9ef", "#5f8fe0", "#1f5fc9", "#08245e"])
CML = LinearSegmentedColormap.from_list("l", ["#cdb8e6", "#9b6fc6", "#5b2a86", "#2a0845"])
fig, axs = plt.subplots(2, 2, figsize=(8.4, 9.6), layout="constrained"); axs = axs.ravel()
for ax, ph, ttl in zip(axs, ["pre", "post", "gain", "loss"], ["pre-stimulation", "post-stimulation", "", ""]):
    polys = []
    coll = np.array([v[0] for k, v in bh.items() if k in ("INJ1","INJ2","PRP1","PRP2","PRP3")]).mean(0)
    for t in tun:
        if np.min(np.linalg.norm(t["v"] - coll, axis=1)) > 12 or np.ptp(t["v"][:, 2]) > 10 and t["v"][:, 2].mean() > 40: continue
        p = pr(t["v"]); polys += [p[[a, b, cc]] for a, b, cc in zip(t["i"], t["j"], t["k"])]
    ax.add_collection(PolyCollection(polys, facecolor="#e4e4e4", edgecolor="none", zorder=0))
    for k, v in bh.items():
        if k not in ("INJ1","INJ2","PRP1","PRP2","PRP3","SBH4","FBS1","FBS2"): continue
        p = pr(v); main = k[:3] in ("INJ", "PRP")
        ax.plot(p[:, 0], p[:, 1], c="#bdbdbd", lw=1.0 if main else 0.6, zorder=1, solid_capstyle="butt")
        if not main: continue
        ax.text(p[-1, 0], p[-1, 1] - 1.2, k, ha="center", va="top", fontsize=7 if main else 6, color="#7a7a7a" if main else "#a8a8a8")
    XL, YL = (-24, 20), (-30, 27)
    for fname, lines in (FT.items() if ph in ("pre", "post") else []):
        fc = "#f08a24" if fname.startswith("S1") else "#3a9e5c"
        for L in lines:
            k = (L[:, 0] > XL[0]) & (L[:, 0] < XL[1]) & (L[:, 1] > YL[0]) & (L[:, 1] < YL[1])
            if k.sum() < 2: continue
            ax.plot(L[k, 0], L[k, 1], c=fc, lw=1.1, ls=(0, (5, 2)), alpha=.45, zorder=1.5)
            left = fname in ("S1.1", "S1.2", "S1.3")
            e = L[k][np.argmin(L[k, 0])] if left else L[k][np.argmax(L[k, 0])]
            ax.text(e[0] + (0.3 if left else 0.4), e[1] + (0.9 if left else 0), fname, fontsize=6.2, color=fc, va="bottom" if left else "center",
                    ha="left", fontweight="bold", zorder=5, bbox=dict(fc="white", ec="none", pad=0.2, alpha=.7))
    if ph in ("gain", "loss"):
        sub = DL[DL.dC > 0] if ph == "gain" else DL[DL.dC < 0]
        for _, r in sub.reindex(sub.dC.abs().sort_values().index).iterrows():
            a, b = pr(M.loc[r.source].values)[0], pr(M.loc[r.obs].values)[0]
            ax.plot([a[0], b[0]], [a[1], b[1]], c=STC[ph][r.status == "both"], lw=W(abs(r.dC)/DMAX), alpha=.9, zorder=2, solid_capstyle="round")
            if r.status == "both":   # midpoint marker for strengthened (c) / weakened (d) links
                m_ = (a + b)/2; ax.scatter(*m_, s=16, c=STC[ph][1], edgecolor="white", lw=0.7, zorder=3.5)
        g = sub
        lh = [Line2D([], [], c=STC[ph][0], lw=2.2), Line2D([], [], c=STC[ph][1], lw=2.2, marker="o", ms=5, mfc=STC[ph][1], mec="white", mew=0.7)]
        ll = ["new link (no response before)", "strengthened link"] if ph == "gain" else ["lost link (no response after)", "weakened link"]
        if ph == "gain":
            lh += [Line2D([], [], c="#4a4a4a", lw=W(v/DMAX), solid_capstyle="round") for v in (0.2, 0.5, 0.8)]
            ll += [f"|ΔC| = {v:.1f}" for v in (0.2, 0.5, 0.8)]
        _lg = ax.legend(lh, ll, loc="upper right", numpoints=1, fontsize=6.3, frameon=True, fancybox=False, edgecolor="0.8", handlelength=2.4,
                  title="c.–d.: width ∝ exp|ΔC|" if ph == "gain" else None, title_fontsize=6.3); ax.add_artist(_lg)
    else:
        g = o[o.phase == ph].sort_values("Cn")
    for _, r in (g.iterrows() if ph in ("pre", "post") else iter(())):
        a, b = pr(M.loc[r.source].values)[0], pr(M.loc[r.obs].values)[0]
        if np.isfinite(r.Cn):
            sa, sb = STR.get((ph, r.source), 0)/smax, STR.get((ph, r.obs), 0)/smax
            f = np.linspace(0, 1, 31); pts = a + f[:, None]*(b - a)
            segs = np.stack([pts[:-1], pts[1:]], axis=1); fm = (f[:-1] + f[1:])/2
            ax.add_collection(LineCollection(segs, colors=CMAP(sa + (sb - sa)*fm), linewidths=W(r.Cn), alpha=.85, capstyle="round", zorder=2))
        else: ax.plot([a[0], b[0]], [a[1], b[1]], c=EDGE, lw=.6, ls=(0, (1.5, 1.5)), alpha=.9, zorder=2)
    if ph in ("gain", "loss"):
        for nd, r in AP.reindex(AP.db_um.abs().sort_values(ascending=False).index).iterrows():
            if nd not in M.index: continue
            p_ = pr(M.loc[nd].values)[0]
            cc = (C_OPEN if r.db_um > 0 else C_CLOSE) if r.sig else C_NS
            ax.scatter(*p_, s=RS(r.db_um), facecolor=cc, alpha=.22 if r.sig else .12, edgecolor="none", zorder=2.6)
            ax.scatter(*p_, s=RS(r.db_um), facecolor="none", edgecolor=cc, lw=1.3 if r.sig else 0.8,
                       ls="-" if (r.db_um > 0 or not r.sig) else (0, (2, 1.2)), zorder=2.7)
    mp = pr(M.values); ax.scatter(mp[:, 0], mp[:, 1], s=9, c="white", edgecolor="#555555", lw=.6, zorder=3)
    for i, s in enumerate(SRC + list(EXTRA)):
        p = pr(M.loc[s].values)[0]
        if ph in ("pre", "post"): ax.scatter(*p, marker="*", s=95, c="#ffd23f", edgecolor="#222222", lw=.5, zorder=4)
        lbl = f"XH{i+1} ({name(s)})" if s in SRC else name(s)
        OFF = {"prp2p2": (-0.3, 2.4, "right"), "prp1p3": (1.0, -1.5, "left"), "inj2p4": (-1.2, 0, "right"), "prp1p2": (-1.0, -0.6, "right"),
               "inj1p5": (1.0, 0.6, "left"), "inj1p1": (1.0, 0.9, "left"), "prp1p1": (1.0, 1.3, "left")}
        dx, dy, ha = OFF.get(s, (1.0, 0, "left"))
        if ax is axs[0]: ax.text(p[0] + dx, p[1] + dy, lbl, fontsize=5.6, color=INK, va="center", ha=ha, zorder=5, fontweight="bold",
                                 bbox=dict(fc="white", ec="none", pad=0.3, alpha=.75))
    if ph == "gain":
        ax.set_title(f"increased connectivity: {len(sub)} links ({(sub.status == 'new').sum()} new)", fontsize=8.5)
    elif ph == "loss":
        ax.set_title(f"decreased connectivity: {len(sub)} links ({(sub.status == 'lost').sum()} lost)", fontsize=8.5)
    else:
        ax.set_title(f"{ttl} ({len(g)} responses)", fontsize=8.5)
    ax.set_aspect("equal"); ax.set_xlim(-24, 20); ax.set_ylim(-30, 27); ax.axis("off")
    ax.plot([-22, -17], [-28.5, -28.5], c="k", lw=1.2); ax.text(-19.5, -28.0, "5 m", ha="center", va="bottom", fontsize=6.5)
for ax, l in zip(axs, "abcd"): ax.text(0.0, 1.0, l + ".", transform=ax.transAxes, fontweight="bold", fontsize=9, va="bottom")
vals = [0.0, 0.25, 0.5, 0.75, 1.0]
h = [Line2D([], [], c=CMAP(0.6), lw=W(v)) for v in vals] + ([Line2D([], [], c=CMAP(0.6), lw=.6, ls=(0, (1.5, 1.5)))] if o.Cn.isna().any() else [])
labels = [f"{v:.2f}" for v in vals] + (["not quantified (rate unknown)"] if o.Cn.isna().any() else [])
h += [Line2D([], [], c="#f08a24", lw=1.1, ls=(0, (5, 2)), alpha=.45), Line2D([], [], c="#3a9e5c", lw=1.1, ls=(0, (5, 2)), alpha=.45)]; labels += ["S1 faults", "S3 faults"]
fig.legend(h, labels, title=f"a.–b.: link connectivity C (0–1, scaled from {lab}); line width ∝ exp(C); colour grades towards the better-connected interval", title_fontsize=6.8, fontsize=6.5, loc="outside lower center", ncol=4,
           frameon=True, fancybox=False, edgecolor="0.8", handlelength=2.5, columnspacing=1.6)
ah = [Line2D([], [], ls="none", marker="o", ms=np.sqrt(RS(v)), mfc=(C_OPEN if v > 0 else C_CLOSE), mec=(C_OPEN if v > 0 else C_CLOSE), alpha=.9,
              mew=1.2, fillstyle="none") for v in (40, 130, -30)]
ah += [Line2D([], [], ls="none", marker="o", ms=np.sqrt(RS(5)), mfc="none", mec=C_NS, mew=0.8)]
al = ["opening, +40 µm", "opening, +130 µm", "closing, −30 µm\n(dashed)", "not significant\n(|Δlog k| < 2σ)"]
ah += [Line2D([], [], ls="none", marker="o", ms=3, mfc="white", mec="#555555", mew=.6)]; al += ["interval without pre/post\npulse tests"]
axs[3].legend(ah, al, loc="center left", bbox_to_anchor=(0.98, 0.42), fontsize=6.0, frameon=True, fancybox=False, edgecolor="0.8", labelspacing=1.3, borderpad=0.9,
              title="c.–d.: local aperture\nchange Δb (pulse tests,\ncubic law; area ∝ |Δb|)", title_fontsize=6.2, handletextpad=1.2)
axs[2].add_artist(axs[2].get_legend()) if axs[2].get_legend() else None
sm = plt.cm.ScalarMappable(cmap=CMAP, norm=plt.Normalize(0, smax)); sm.set_array([])
cb = fig.colorbar(sm, ax=axs[:2], shrink=0.45, pad=0.01, aspect=25); cb.set_label("interval connectivity (sum of C over its links)", fontsize=6.8); cb.ax.tick_params(labelsize=6.5)
print("delta: gains %d, losses %d, new %d, lost %d" % ((DL.dC > 0).sum(), (DL.dC < 0).sum(), (DL.status == "new").sum(), (DL.status == "lost").sum()))
SUF = "" if SCHEME == "bluered" else f"_{SCHEME}"
fig.savefig(f"figS_connectivity_map4_aperture_{MODEL}.png", dpi=300, bbox_inches="tight", pad_inches=0.03); fig.savefig(f"figS_connectivity_map4_aperture_{MODEL}.pdf", bbox_inches="tight", pad_inches=0.03)
d = o.pivot_table(index=["source","obs"], columns="phase", values="Cn")
print(MODEL, "mean C pre %.2f post %.2f; pairs both: mean dC %+.2f" % (o[o.phase=="pre"].Cn.mean(), o[o.phase=="post"].Cn.mean(), (d["post"] - d["pre"]).mean()))
