"""Bottleneck test (BN), SIMULATION step (bottleneck_prereg.md, tag bottleneck-prereg-20261222, approved by Bernard 22 Dec 20:48).
For one model and one admissible network: states PRE, A, B, E1 (46 um), E2, G, GE built as in flowpath_sim.py (G, GE read from
out/flowpath/sim/<model>_r<seed>_inc.npz). Per state: log10 T = log10(rho g b^3 / (12 mu)) per segment; borehole segments removed; parallel
segments between the same two nodes reduced to the most transmissive; maximum spanning tree; for every pair (the H2 pairs of the rescoring
and the FLD3 gained / both pairs), the pair bottleneck B (smallest log T on the tree path = widest-path value) and its segment.
Also per pair: distance, and for the bottleneck segment the distance to the nearest located event (all stimulations) and to the nearest
S1 stimulation interval (HS2 INJ1-1, HS3 INJ1-2, HS8 INJ1-5, HS1 INJ2-1).
usage (from dfnhm/examples): python3 field_analysis/rescore/bottleneck_sim.py mb|v15 <seed> -> out/bottleneck/sim/<model>_r<seed>.csv"""
import os, sys, numpy as np, pandas as pd
MODEL, SEED = sys.argv[1], int(sys.argv[2]); EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
sys.path.insert(0, EX); os.chdir(EX)
OUT = os.path.join(EX, "out", "bottleneck", "sim"); os.makedirs(OUT, exist_ok=True); FN = os.path.join(OUT, f"{MODEL}_r{SEED}.csv")
assert not os.path.exists(FN), FN
PP = pd.read_csv(os.path.join(EX, "out", "rescore", "per_pair.csv")); H2 = PP[PP.target == "T2"][["source", "obs"]].drop_duplicates()
FL = pd.read_csv(os.path.join(EX, "out", "fld3_a1", "pairs.csv")); FL = FL[FL.class_3.isin(["gained", "both"])][["source", "obs", "class_3"]]
PAIRS = pd.concat([H2.assign(set="H2"), FL.rename(columns={"class_3": "fld3"}).assign(set="FLD3")], ignore_index=True)
S1_IV = ["inj1p1", "inj1p2", "inj1p5", "inj2p1"]
sys.argv = ["p3_model.py", MODEL, "steps"]
import p3_model as PMOD
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import minimum_spanning_tree, breadth_first_order
P3, PM = PMOD.P3, PMOD.PM; FAC = PMOD.FAC
sd, nm, x = [m for m in P3.members(False) if int(m[0]) == SEED][0]; fw = PM.forward(sd); Z = fw.Z; u = fw.u; net = fw.m.net
nb = ~np.asarray(u["bh"], bool); mid = np.asarray(u["mid"]); tree = cKDTree(mid); NS = len(mid)
def ev_inc(db):
    inc = np.zeros(NS)
    for h in P3.ORDER:
        P = PM.projected_events(fw, [h])[0]; m = np.zeros(NS, bool)
        if len(P):
            for idx in tree.query_ball_point(P, 1.0): m[idx] = True
        inc = np.maximum(inc, np.where(m & nb, db, 0.0))
    return inc
def zone_shape(h):
    r0, l0 = Z.R_NEAR, Z.LAM
    try:
        Z.R_NEAR, Z.LAM = 1.5, 5.0; return np.where(nb, Z._v8_inc(fw.S, h, 1.0, "real"), 0.0)
    finally: Z.R_NEAR, Z.LAM = r0, l0
MK = {v: P3.masks(fw, v) for v in ("A", "B")}; INC = np.load(os.path.join(EX, "out", "flowpath", "sim", f"{MODEL}_r{SEED}_inc.npz"))
STATES = [("PRE", np.zeros(NS)), ("A", P3.increment(fw, MK["A"], "HS1")), ("B", P3.increment(fw, MK["B"], "HS1")), ("E1", ev_inc(46e-6 * FAC)),
          ("E2", np.max([P3.DB * zone_shape(h) for h in P3.ORDER], 0)), ("G", INC["G"]), ("GE", INC["GE"])]
X = np.asarray(net.nodes); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j); n = len(X); bh = np.asarray(fw.S["bh"], bool); W = net.wells
smid = 0.5 * (X[si] + X[sj]); EV = np.concatenate([PM.projected_events(fw, [h])[0] for h in P3.ORDER if len(PM.projected_events(fw, [h])[0])])
evtree = cKDTree(EV); S1P = np.array([X[W[k]] for k in S1_IV if k in W])
keep = np.flatnonzero(~bh); a, b = np.minimum(si[keep], sj[keep]), np.maximum(si[keep], sj[keep])
rows = []; mu, rg = fw.m.fluid.mu, fw.m.fluid.rho_g
for st, inc in STATES:
    bseg = P3.props(fw, x, inc)[0]; T = np.log10(rg * bseg ** 3 / (12 * mu))[keep]
    o = np.lexsort((-T, b, a)); first = np.r_[True, (a[o][1:] != a[o][:-1]) | (b[o][1:] != b[o][:-1])]; e = o[first]   # most transmissive per node pair
    top = T[e].max() + 1.0; M = minimum_spanning_tree(coo_matrix((top - T[e], (a[e], b[e])), shape=(n, n)).tocsr()); M = (M + M.T).tocsr()
    eid = {(int(p), int(q)): int(keep[k]) for p, q, k in zip(a[e], b[e], e)}
    for src, G in PAIRS.groupby("source"):
        if src not in W: continue
        _, pred = breadth_first_order(M, int(W[src]), directed=False, return_predecessors=True)
        for _, r in G.iterrows():
            if r.obs not in W: continue
            t = int(W[r.obs]); s0 = int(W[src]); B = np.nan; bs = -1
            if pred[t] >= 0 or t == s0:
                y, B = t, np.inf
                while y != s0:
                    p = int(pred[y]); v = top - M[p, y]
                    if v < B: B, bs = v, eid[(min(p, y), max(p, y))]
                    y = p
            rows.append(dict(model=MODEL, seed=int(sd), state=st, set=r["set"], fld3=r.get("fld3", None) if r["set"] == "FLD3" else None,
                             source=src, obs=r.obs, B=float(B), bseg=bs, d_m=float(np.hypot(*(X[t] - X[s0]))),
                             bseg_ev_m=float(evtree.query(smid[bs])[0]) if bs >= 0 else np.nan,
                             bseg_s1_m=float(np.min(np.hypot(*(S1P - smid[bs]).T))) if bs >= 0 else np.nan))
D = pd.DataFrame(rows); D.to_csv(open(FN, "x"), index=False)
print("saved", FN, len(D), "rows; pairs without a path:", int(D.B.isna().sum()))
