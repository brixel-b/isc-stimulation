"""Minimal graph-DFN feasibility test.
Deterministic S1/S3 fault surfaces (as chains of patches) + stochastic background discs -> graph.
A pair of intervals is predicted to respond if the shortest path through the graph is shorter than L*.
Simulated annealing over the background set (birth/death/move) to reproduce the observed
response / no-response pattern, separately for pre and post. Small and cheap by design."""
import sys, os, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import scipy.sparse as sp; from scipy.sparse.csgraph import dijkstra
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from gts_geom import load; from fault_traces import fault_surfaces
rng = np.random.default_rng(1); plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans"})
bh, tun, _ = load(); M = pd.read_csv("data/interval_midpoints.csv", index_col=0)
BH = {k: bh[k] for k in ("INJ1", "INJ2", "PRP1", "PRP2", "PRP3")}
# ---- observations: unordered cross-borehole pairs, responded in any test? ----
def obs(ph):
    d = pd.read_csv(f"data/cri_{ph}_responses.csv"); d = d[~d.is_source & d.obs.isin(M.index) & d.source.isin(M.index)]
    d = d[(d.source.str[:4] != d.obs.str[:4]) & d.source.str[:3].isin(["inj", "prp"]) & d.obs.str[:3].isin(["inj", "prp"])]
    d["key"] = [tuple(sorted(p)) for p in zip(d.source, d.obs)]
    return d.groupby("key").response.any()
O = {ph: obs(ph) for ph in ("pre", "post")}
IV = sorted(set(k for ph in O for p in O[ph].index for k in p)); NI = len(IV); ix = {k: i for i, k in enumerate(IV)}
def seg(k):                                          # interval as a 2-m segment along its borehole
    m = M.loc[k].values; tr = BH[k[:4].upper()]; j = np.argmin(np.linalg.norm(tr - m, axis=1))
    d = tr[min(j + 1, len(tr) - 1)] - tr[max(j - 1, 0)]; d /= np.linalg.norm(d); return m - d, m + d
SEG = np.array([seg(k) for k in IV]); MID = SEG.mean(1)
lo, hi = MID.min(0) - 6, MID.max(0) + 6              # model box
# ---- deterministic faults: surface grid points as patch nodes, chained along the grid ----
FP, FE, FN = [], [], {}
for name, Gs in fault_surfaces().items():
    g = Gs[::2, ::3]; ok = np.all((g > lo - 3) & (g < hi + 3), axis=-1); base = len(FP)
    idmap = -np.ones(ok.shape, int)
    for (a, b) in zip(*np.nonzero(ok)): idmap[a, b] = len(FP); FP.append(g[a, b])
    for a in range(g.shape[0]):
        for b in range(g.shape[1]):
            if idmap[a, b] < 0: continue
            for da, db in ((1, 0), (0, 1)):
                if a + da < g.shape[0] and b + db < g.shape[1] and idmap[a + da, b + db] >= 0: FE.append((idmap[a, b], idmap[a + da, b + db]))
    FN[name] = (base, len(FP))
FP = np.array(FP); NF = len(FP)
fname = np.empty(NF, object)
for n, (a, b) in FN.items(): fname[a:b] = n
# fault patches of different faults that meet (<1 m) are joined
D = np.linalg.norm(FP[:, None] - FP[None], axis=-1)
for a, b in zip(*np.nonzero((D < 2.0) & (fname[:, None] != fname[None]))):
    if a < b: FE.append((a, b))
# interval <-> fault patch where the interval segment lies in the fault zone (<0.8 m)
def seg_pt_dist(P, A, B):
    t = np.clip(((P - A) @ (B - A))/np.dot(B - A, B - A), 0, 1); return np.linalg.norm(P - (A + t[:, None]*(B - A)), axis=1)
# attach intervals to faults: stimulation mapping from Krietsch et al. (2020) plus any fault within 1.5 m
# (the viewer fault surfaces are offset by up to ~3 m from the intervals they are mapped in)
KNOWN = {"inj1p1": "S1.2", "inj1p2": "S1.1", "inj1p5": "S1.0", "inj2p1": "S1.3", "inj1p4": "S3.1", "inj1p3": "S3.2"}
IF = []
for i, (A, B) in enumerate(SEG):
    d = seg_pt_dist(FP, A, B)
    for n, (a0, b0) in FN.items():
        if b0 <= a0: continue
        j = a0 + int(np.argmin(d[a0:b0]))
        if d[j] < 1.5 or KNOWN.get(IV[i]) == n: IF.append((i, j))
# fault normals for background orientation sets
def normal(Gs): P = Gs.reshape(-1, 3); P = P[np.isfinite(P).all(1)]; return np.linalg.svd(P - P.mean(0))[2][2]
FS = fault_surfaces(); NS1 = normal(FS["S1.2"]); NS3 = normal(FS["S3.1"])
# ---- background discs ----
def rand_disc():
    n0 = NS1 if rng.random() < 0.5 else NS3
    n = n0 + 0.25*rng.normal(size=3); n /= np.linalg.norm(n)
    r = min(1.0*(1 - rng.random())**(-1/1.6), 6.0)          # power-law radii 1-6 m
    return np.r_[lo + rng.random(3)*(hi - lo), n, r]
def build(Dk):
    """Edges for the graph: nodes = intervals [0,NI), fault patches [NI,NI+NF), discs after."""
    rows, cols, w = [], [], []
    def add(a, b, l): rows.append(a); cols.append(b); w.append(max(l, 0.05))
    for a, b in FE: add(NI + a, NI + b, np.linalg.norm(FP[a] - FP[b]))
    for i, f in IF: add(i, NI + f, np.linalg.norm(MID[i] - FP[f]))
    if len(Dk):
        C, N, R = Dk[:, :3], Dk[:, 3:6], Dk[:, 6]; off = NI + NF
        # disc-disc (approximate intersection test)
        dc = C[None] - C[:, None]; dist = np.linalg.norm(dc, axis=-1)
        h1 = np.abs(np.einsum("ik,ijk->ij", N, dc)); ok = (dist < R[:, None] + R[None]) & (h1 < R[None]) & (h1.T < R[:, None])
        for a, b in zip(*np.nonzero(np.triu(ok, 1))): add(off + a, off + b, dist[a, b])
        # disc-interval: segment crosses the disc plane inside the radius
        for k in range(len(Dk)):
            sA = (SEG[:, 0] - C[k]) @ N[k]; sB = (SEG[:, 1] - C[k]) @ N[k]; cr = sA*sB < 0
            if cr.any():
                t = sA[cr]/(sA[cr] - sB[cr]); X = SEG[cr, 0] + t[:, None]*(SEG[cr, 1] - SEG[cr, 0])
                for i, x in zip(np.nonzero(cr)[0], X):
                    if np.linalg.norm(x - C[k]) < R[k]: add(i, off + k, np.linalg.norm(MID[i] - C[k]))
            # disc-fault: fault patch close to the disc plane and inside its radius
            v = FP - C[k]; hh = np.abs(v @ N[k]); rr = np.linalg.norm(v - np.outer(v @ N[k], N[k]), axis=1)
            for f in np.nonzero((hh < 0.5) & (rr < R[k]))[0]: add(NI + f, off + k, np.linalg.norm(FP[f] - C[k]))
    n = NI + NF + len(Dk)
    return sp.coo_matrix((w, (rows, cols)), shape=(n, n)).tocsr()
def path_len(Dk):
    G = build(Dk); L = dijkstra(G, directed=False, indices=np.arange(NI)); return L[:, :NI]
def misfit(Dk, ph, Lstar, lam=0.03):
    L = path_len(Dk); o = O[ph]
    pred = np.array([L[ix[a], ix[b]] < Lstar for a, b in o.index]); obs_ = o.values
    return (pred != obs_).sum() + lam*len(Dk), pred
# ---- L*: path length threshold, fitted on pre with faults only, then fixed ----
L0 = path_len(np.zeros((0, 7)))
cands = np.linspace(2, 80, 157)
mis0 = [sum((L0[ix[a], ix[b]] < c) != r for (a, b), r in O["pre"].items()) for c in cands]
LSTAR = cands[int(np.argmin(mis0))]
print(f"{NI} intervals, {NF} fault patches; L* = {LSTAR:.1f} m; faults-only misfit pre {min(mis0)}/{len(O['pre'])}, "
      f"post {sum((L0[ix[a], ix[b]] < LSTAR) != r for (a, b), r in O['post'].items())}/{len(O['post'])}")
# ---- simulated annealing over the background set ----
def anneal(ph, Dk0, iters=1500, T0=1.0):
    Dk = Dk0.copy(); f, _ = misfit(Dk, ph, LSTAR); best = (f, Dk.copy())
    for it in range(iters):
        T = T0*(1 - it/iters) + 0.02; u = rng.random(); D2 = Dk.copy()
        if u < 0.35 or len(D2) == 0: D2 = np.vstack([D2, rand_disc()]) if len(D2) else rand_disc()[None]
        elif u < 0.6: D2 = np.delete(D2, rng.integers(len(D2)), 0)
        else:
            k = rng.integers(len(D2)); D2[k, :3] += rng.normal(scale=1.0, size=3); D2[k, 6] = np.clip(D2[k, 6]*np.exp(0.2*rng.normal()), 1, 6)
        f2, _ = misfit(D2, ph, LSTAR)
        if f2 <= f or rng.random() < np.exp(-(f2 - f)/T): Dk, f = D2, f2
        if f < best[0]: best = (f, Dk.copy())
    return best
RES = {}
for ph in ("pre", "post"):
    runs = [anneal(ph, np.zeros((0, 7))) for _ in range(3)]
    RES[ph] = runs
    for f, Dk in runs:
        _, pred = misfit(Dk, ph, LSTAR); print(ph, "misfit", int((pred != O[ph].values).sum()), "/", len(O[ph]), "discs", len(Dk))
np.save("data/dfn_graph_proto.npy", {ph: [Dk for _, Dk in RES[ph]] for ph in RES}, allow_pickle=True)
# ---- figure: best run per campaign, projected like the maps ----
P = np.vstack(list(BH.values())); c0 = P.mean(0); Vt = np.linalg.svd(P - c0, full_matrices=False)[2]
pr = lambda X: np.c_[(np.atleast_2d(X) - c0) @ Vt[1], -(np.atleast_2d(X) - c0) @ Vt[0]]
fig, axs = plt.subplots(1, 2, figsize=(7.2, 4.4), layout="constrained")
for ax, ph, lab in zip(axs, ("pre", "post"), "ab"):
    f, Dk = min(RES[ph], key=lambda x: x[0]); _, pred = misfit(Dk, ph, LSTAR)
    for k, v in BH.items(): p = pr(v); ax.plot(p[:, 0], p[:, 1], c="#c9c9c9", lw=0.8, zorder=0)
    for n, (a, b) in FN.items():
        p = pr(FP[a:b]); ax.scatter(p[:, 0], p[:, 1], s=1.5, c="#f08a24" if n.startswith("S1") else "#3a9e5c", alpha=.35, lw=0, zorder=1)
    th = np.linspace(0, 2*np.pi, 60)
    for d in Dk:
        n = d[3:6]; e1 = np.cross(n, [0, 0, 1.]); e1 /= np.linalg.norm(e1); e2 = np.cross(n, e1)
        ring = d[:3] + d[6]*(np.outer(np.cos(th), e1) + np.outer(np.sin(th), e2)); p = pr(ring)
        ax.fill(p[:, 0], p[:, 1], fc="#1d4f9c", ec="#1d4f9c", alpha=.18, lw=0.6, zorder=2)
    for (a, b), r, q in zip(O[ph].index, O[ph].values, pred):
        if not r: continue
        pa, pb = pr(M.loc[a].values)[0], pr(M.loc[b].values)[0]
        ax.plot(*zip(pa, pb), c="k" if q else "#d62728", lw=0.6 if q else 1.0, ls="-" if q else (0, (2, 1.5)), zorder=3)
    m = pr(MID); ax.scatter(m[:, 0], m[:, 1], s=10, c="white", edgecolor="#444444", lw=0.6, zorder=4)
    nmis = int((pred != O[ph].values).sum())
    ax.set_title(f"{ph}-stimulation: {len(Dk)} background fractures\nmisfit {nmis} of {len(O[ph])} tested pairs ({O[ph].sum()} responding)", fontsize=7.5)
    ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([]); ax.set_xlim(-18, 16); ax.set_ylim(-31, 8)
    for s_ in ax.spines.values(): s_.set_color("#9a9a9a"); s_.set_linewidth(0.7)
    ax.text(0, 1.0, lab + ".", transform=ax.transAxes, fontweight="bold", fontsize=9, va="bottom", ha="right")
h = [plt.Line2D([], [], c="#f08a24", lw=2, alpha=.5), plt.Line2D([], [], c="#3a9e5c", lw=2, alpha=.5), plt.Rectangle((0, 0), 1, 1, fc="#1d4f9c", alpha=.25),
     plt.Line2D([], [], c="k", lw=0.8), plt.Line2D([], [], c="#d62728", lw=1, ls=(0, (2, 1.5)))]
fig.legend(h, ["S1 fault patches", "S3 fault patches", "background fracture (inferred)", "observed response, reproduced", "observed response, missed"],
           fontsize=6.3, loc="outside lower center", ncol=3, frameon=True, fancybox=False, edgecolor="0.8")
fig.savefig("figS_dfn_graph_proto.png", dpi=300, bbox_inches="tight", pad_inches=0.03)
