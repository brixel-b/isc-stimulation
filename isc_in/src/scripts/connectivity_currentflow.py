"""Prototype: topological (force-directed) view of the cross-hole connectivity graph,
highlighting the best-connected path between a source and a target interval, pre vs post.
Usage: python connectivity_graph_proto.py [barker|theis]"""
import sys, os, numpy as np, pandas as pd, networkx as nx, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from gts_geom import load
MODEL = sys.argv[1] if len(sys.argv) > 1 else "barker"
LAYOUT = sys.argv[2] if len(sys.argv) > 2 else "geo"
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans"})

# ---- data: same filtering and scaling as the connectivity maps ----
bh, tun, _ = load(); M = pd.read_csv("data/interval_midpoints.csv", index_col=0)
P = np.vstack([v for k, v in bh.items() if k in ("INJ1","INJ2","PRP1","PRP2","PRP3")]); c0 = P.mean(0)
_, _, Vt = np.linalg.svd(P - c0, full_matrices=False)
pr = lambda X: np.c_[(np.atleast_2d(X) - c0) @ Vt[1], -(np.atleast_2d(X) - c0) @ Vt[0]]
def seg_dist(p, A, B):
    t = np.clip(np.dot(p - A, B - A)/np.dot(B - A, B - A), 0, 1); return np.linalg.norm(p - (A + t*(B - A)))
def along_borehole(s_, r_):
    a, b = pr(M.loc[s_].values)[0], pr(M.loc[r_].values)[0]
    for k, v in bh.items():
        if k not in ("INJ1","INJ2","PRP1","PRP2","PRP3"): continue
        pv = pr(v)
        if all(seg_dist(a + f*(b - a), pv[0], pv[-1]) < 0.8 for f in np.linspace(0, 1, 9)): return True
    return False
o = pd.read_csv("data/connectivity_indicators.csv")
o["C"] = -np.log10(o.S_theis) if MODEL == "theis" else np.log10(o.D_barker)
o = o[o.source.str[:4] != o.obs.str[:4]]
o = o[[not along_borehole(a, b) for a, b in zip(o.source, o.obs)]].copy()
lo, hi = np.nanmin(o.C), np.nanmax(o.C); o["Cn"] = (o.C - lo)/(hi - lo)
name = lambda k: f"{k[:4].upper()}.{k[4:].upper()}"

def graph(ph):
    G = nx.Graph()
    for _, r in o[(o.phase == ph) & o.Cn.notna()].iterrows():
        c = max(r.Cn, 0.02)
        if G.has_edge(r.source, r.obs): c = max(c, G[r.source][r.obs]["C"])   # both directions measured: keep the stronger
        g_ = 10**r.C                                                               # conductance: D (Barker) or 1/S (Theis), un-normalised
        if G.has_edge(r.source, r.obs): g_ = max(g_, G[r.source][r.obs]["g"])
        G.add_edge(r.source, r.obs, C=c, cost=-np.log(c), g=g_)                     # path cost: low for well-connected links
    return G
G = {ph: graph(ph) for ph in ("pre", "post")}

# one fixed layout from the union graph so pre and post are drawn in the same node positions
U = nx.compose(G["pre"], G["post"])
for u, v in U.edges: U[u][v]["w"] = max(G[ph][u][v]["C"] for ph in G if G[ph].has_edge(u, v))
pos = nx.kamada_kawai_layout(U, weight=None)
pos = nx.spring_layout(U, pos=pos, weight="w", k=0.55, iterations=200, seed=4)
if LAYOUT == "geo": pos = {n: pr(M.loc[n].values)[0] for n in U}
from matplotlib.collections import PolyCollection
coll = np.array([v[0] for k, v in bh.items() if k in ("INJ1","INJ2","PRP1","PRP2","PRP3")]).mean(0)
TPOLY = []
for t_ in tun:
    if np.min(np.linalg.norm(t_["v"] - coll, axis=1)) > 12 or np.ptp(t_["v"][:, 2]) > 10 and t_["v"][:, 2].mean() > 40: continue
    p_ = pr(t_["v"]); TPOLY += [p_[[a_, b_, c_]] for a_, b_, c_ in zip(t_["i"], t_["j"], t_["k"])]
def base(ax):
    if LAYOUT != "geo": return
    ax.add_collection(PolyCollection(TPOLY, facecolor="#ececec", edgecolor="none", zorder=0))
    for k, v in bh.items():
        if k not in ("INJ1","INJ2","PRP1","PRP2","PRP3"): continue
        p_ = pr(v); ax.plot(p_[:, 0], p_[:, 1], c="#c9c9c9", lw=0.8, zorder=0.5)
        ax.text(p_[-1, 0], p_[-1, 1] - 1.0, k, ha="center", va="top", fontsize=5.5, color="#8a8a8a")


import scipy.sparse as sp, scipy.sparse.linalg as spl
def current_flow(g, s, t):
    """Unit injection at s, withdrawal at t; edge conductance g. Returns edge flux dict, nodal head, effective conductance."""
    comp = nx.node_connected_component(g, s); H = g.subgraph(comp); nodes = list(H); ix = {n: i for i, n in enumerate(nodes)}
    L = nx.laplacian_matrix(H, nodelist=nodes, weight="g").astype(float).tolil()
    b = np.zeros(len(nodes)); b[ix[s]] = 1.0
    keep = [i for i in range(len(nodes)) if i != ix[t]]                    # ground the target (head 0)
    h = np.zeros(len(nodes)); h[keep] = spl.spsolve(L[keep][:, keep].tocsc(), b[keep])
    q = {(u, v): H[u][v]["g"]*(h[ix[u]] - h[ix[v]]) for u, v in H.edges}
    head = {n: h[ix[n]] for n in nodes}
    return q, head, 1.0/(head[s] - head[t])
def n_eff(q, s):
    f = np.array([abs(v) for (u, w), v in q.items() if s in (u, w)]); return f.sum()**2/(f**2).sum()

PAIRS = [("inj2p5", "prp1p1"), ("inj2p4", "inj1p1"), ("prp3p2", "inj1p4"), ("prp1p2", "inj1p5")]
short = lambda k: k[:3].upper() + k[3] + "." + k[4:].upper()
COL = {"pre": "#e8902e", "post": "#1d4f9c"}            # pre: amber, post: dark blue
fig, axs = plt.subplots(1, 4, figsize=(11.0, 4.05), layout="constrained") if LAYOUT == "geo" else plt.subplots(2, 2, figsize=(7.4, 7.2), layout="constrained")
axs = np.ravel(axs); xs = np.array(list(pos.values())); rows = []
for i, (s, t) in enumerate(PAIRS):
    ax = axs[i]; base(ax); res = {}
    for u, v in U.edges: ax.plot(*zip(pos[u], pos[v]), c="#e3e3e3", lw=0.45, zorder=1)
    for ph in ("pre", "post"):
        g = G[ph]
        if not (s in g and t in g and nx.has_path(g, s, t)): continue
        q, hd, geff = current_flow(g, s, t); res[ph] = (geff, n_eff(q, s))
        for (u, v), f in sorted(q.items(), key=lambda kv: abs(kv[1])):
            if abs(f) < 0.01: continue
            ax.plot(*zip(pos[u], pos[v]), c=COL[ph], lw=(0.4 + 6.0*abs(f))*(1.35 if ph == "pre" else 1.0), alpha=0.55 if ph == "pre" else 0.85,
                    zorder=2 if ph == "pre" else 3, solid_capstyle="round")
    ax.scatter(*np.array([pos[n] for n in U]).T, s=6, c="#555555", zorder=4, linewidths=0)
    if LAYOUT != "geo":
        for n in U:
            if n not in (s, t): ax.text(pos[n][0], pos[n][1] + 0.045, short(n), fontsize=4.6, ha="center", va="bottom", color="#666666", zorder=5)
    ax.scatter(*pos[s], marker="^", s=80, c="#1e8a3a", zorder=6, edgecolor="white", lw=0.6)
    ax.scatter(*pos[t], marker="o", s=70, c="#e0201b", zorder=6, edgecolor="white", lw=0.6)
    sub = ""
    if len(res) == 2:
        r_ = res["post"][0]/res["pre"][0]; rows.append((s, t, res["pre"][0], res["post"][0], r_, res["pre"][1], res["post"][1]))
        sub = f"\n$G_{{eff}}$ ×{r_:.1f};  $N_{{eff}}$ {res['pre'][1]:.1f} → {res['post'][1]:.1f}"
    ax.set_title(f"{short(s)} → {short(t)}" + sub, fontsize=7.5)
    ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values(): sp.set_color("#9a9a9a"); sp.set_linewidth(0.7)
    if LAYOUT == "geo": ax.set_xlim(-16, 13); ax.set_ylim(-30, 9)
    else: ax.set_xlim(xs[:, 0].min() - .12, xs[:, 0].max() + .12); ax.set_ylim(xs[:, 1].min() - .12, xs[:, 1].max() + .14)
    ax.text(0.0, 1.0, "abcd"[i] + ".", transform=ax.transAxes, fontweight="bold", fontsize=9, va="bottom", ha="right")
h = [plt.Line2D([], [], c=COL["pre"], lw=4, alpha=.55), plt.Line2D([], [], c=COL["post"], lw=4, alpha=.85),
     plt.Line2D([], [], c="#555555", lw=0.4 + 6*0.6), plt.Line2D([], [], c="#555555", lw=0.4 + 6*0.15),
     plt.Line2D([], [], ls="", marker="^", ms=7, mfc="#1e8a3a", mec="white"), plt.Line2D([], [], ls="", marker="o", ms=7, mfc="#e0201b", mec="white"),
     plt.Line2D([], [], c="#d6d6d6", lw=0.8)]
fig.legend(h, ["pre-stimulation flow", "post-stimulation flow", "60% of the flow", "15% of the flow", "source (unit injection)", "target (withdrawal)", "measured link (<1% of flow)"],
           fontsize=6.3, loc="outside lower center", ncol=4, frameon=True, fancybox=False, edgecolor="0.8")
fig.savefig(f"figS_connectivity_currentflow_{MODEL}" + ("_geo" if LAYOUT == "geo" else "") + ".png", dpi=300, bbox_inches="tight", pad_inches=0.03)
for r in rows: print("%s->%s  geff pre %.3g post %.3g  x%.2f   Neff %.1f -> %.1f" % r)
