"""Prototype: topological (force-directed) view of the cross-hole connectivity graph,
highlighting the best-connected path between a source and a target interval, pre vs post.
Usage: python connectivity_graph_proto.py [barker|theis]"""
import sys, os, numpy as np, pandas as pd, networkx as nx, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from gts_geom import load
MODEL = sys.argv[1] if len(sys.argv) > 1 else "barker"
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans"})

# ---- data: same filtering and scaling as the connectivity maps ----
bh, _, _ = load(); M = pd.read_csv("data/interval_midpoints.csv", index_col=0)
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
        G.add_edge(r.source, r.obs, C=c, cost=-np.log(c))                     # path cost: low for well-connected links
    return G
G = {ph: graph(ph) for ph in ("pre", "post")}

# one fixed layout from the union graph so pre and post are drawn in the same node positions
U = nx.compose(G["pre"], G["post"])
for u, v in U.edges: U[u][v]["w"] = max(G[ph][u][v]["C"] for ph in G if G[ph].has_edge(u, v))
pos = nx.kamada_kawai_layout(U, weight=None)
pos = nx.spring_layout(U, pos=pos, weight="w", k=0.55, iterations=200, seed=4)

PAIRS = [("inj2p5", "prp1p1"), ("inj2p4", "inj1p1"), ("prp3p2", "inj1p4")]
fig, axs = plt.subplots(len(PAIRS), 2, figsize=(5.6, 2.55*len(PAIRS)), layout="constrained")
for i, (s, t) in enumerate(PAIRS):
    for j, ph in enumerate(("pre", "post")):
        ax = axs[i, j]; g = G[ph]
        nx.draw_networkx_nodes(U, pos, nodelist=[n for n in U if n not in g], node_size=6, node_color="#d0d0d0", ax=ax)
        for u, v, d in g.edges(data=True):
            ax.plot(*zip(pos[u], pos[v]), c="#b8b8b8", lw=0.25 + 1.6*d["C"]**2, zorder=1, solid_capstyle="round")
        txt = "no path"
        if s in g and t in g and nx.has_path(g, s, t):
            path = nx.shortest_path(g, s, t, weight="cost")
            cpath = np.exp(-sum(g[a][b]["cost"] for a, b in zip(path[:-1], path[1:])))
            bott = min(g[a][b]["C"] for a, b in zip(path[:-1], path[1:]))
            for a, b in zip(path[:-1], path[1:]):
                ax.plot(*zip(pos[a], pos[b]), c="k", lw=0.8 + 3.2*g[a][b]["C"], zorder=3, solid_capstyle="round")
            direct = "direct" if len(path) == 2 else f"{len(path) - 2} relay{'s' if len(path) > 3 else ''}"
            txt = f"{direct}, weakest link C = {bott:.2f}"
        strength = dict(g.degree(weight="C"))
        nodes = [n for n in g]
        ax.scatter([pos[n][0] for n in nodes], [pos[n][1] for n in nodes], s=[6 + 9*strength[n] for n in nodes],
                   c="k", zorder=4, linewidths=0)
        ax.scatter(*pos[s], marker="^", s=70, c="#1e8a3a", zorder=6, edgecolor="white", lw=0.6)
        ax.scatter(*pos[t], marker="o", s=60, c="#e0201b", zorder=6, edgecolor="white", lw=0.6)
        ax.set_title(f"{'pre' if ph == 'pre' else 'post'}: {name(s)} → {name(t)}\n{txt}", fontsize=7)
        ax.set_aspect("equal"); ax.axis("off")
        xs = np.array(list(pos.values())); ax.set_xlim(xs[:, 0].min() - .12, xs[:, 0].max() + .12); ax.set_ylim(xs[:, 1].min() - .12, xs[:, 1].max() + .12)
    axs[i, 0].text(-0.02, 1.02, "abc"[i] + ".", transform=axs[i, 0].transAxes, fontweight="bold", fontsize=9, va="bottom")
h = [plt.Line2D([], [], ls="", marker="^", ms=7, mfc="#1e8a3a", mec="white"), plt.Line2D([], [], ls="", marker="o", ms=7, mfc="#e0201b", mec="white"),
     plt.Line2D([], [], c="k", lw=2.5), plt.Line2D([], [], c="#b8b8b8", lw=1.2), plt.Line2D([], [], ls="", marker="o", ms=4, mfc="k", mec="k")]
fig.legend(h, ["source interval", "target interval", "best-connected path", "other measured links", "interval (size ∝ strength)"],
           fontsize=6.3, loc="outside lower center", ncol=3, frameon=True, fancybox=False, edgecolor="0.8")
fig.savefig(f"figS_connectivity_graph_proto_{MODEL}.png", dpi=300, bbox_inches="tight", pad_inches=0.03)
for ph in G: print(ph, G[ph].number_of_nodes(), "nodes", G[ph].number_of_edges(), "edges")
