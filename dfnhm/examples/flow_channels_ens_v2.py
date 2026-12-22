"""v2 (22 Dec 2026): as v1 but saves the segments themselves (no rasterising; v1 grids drew straight fractures as staircases):
for every segment carrying >= 1e-3 of the injected flow in any state of a source, its end points and its flow share in each state.
Original v1 docstring:
Ensemble flow channels (22 Dec 2026; DESCRIPTIVE, post hoc), COMPUTE step for one network.
Steady injection at INJ2-4, INJ1-4, INJ1-1 with the AU tunnel drained (as fig_flow_channels_v3), on the states of the flow-path test
(PRE, A, B, E1, E2 rebuilt with the Phase 3 code paths as in flowpath_sim.py; G and GE read from out/flowpath/sim/<model>_r<seed>_inc.npz).
Per state and source: share of the injected flow per segment (borehole segments excluded), rasterised on a 0.5 m grid over the figure
frame (x 21-63 m, y 22-83 m): cell value = largest share among the segments whose midpoint falls in the cell. Also Q and segment J90.
usage (from dfnhm/examples): python3 flow_channels_ens_v1.py mb|v15 <seed> -> out/flow_channels_ens_v1/<model>_r<seed>.npz"""
import os, sys, json, numpy as np
MODEL, SEED = sys.argv[1], int(sys.argv[2]); HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE); sys.path.insert(0, HERE)
OUT = os.path.join(HERE, "out", "flow_channels_ens_v2"); os.makedirs(OUT, exist_ok=True); FN = os.path.join(OUT, f"{MODEL}_r{SEED}.npz")
assert not os.path.exists(FN), FN
SOURCES = ["inj2p4", "inj1p4", "inj1p1"]; XL, YL, DX = (21.0, 63.0), (22.0, 83.0), 0.5
NX, NY = int(round((XL[1] - XL[0]) / DX)), int(round((YL[1] - YL[0]) / DX))
sys.argv = ["p3_model.py", MODEL, "steps"]
import p3_model as PMOD
from scipy.spatial import cKDTree
from dfnhm.backbone import steady_field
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
MK = {v: P3.masks(fw, v) for v in ("A", "B")}; INC = np.load(os.path.join(HERE, "out", "flowpath", "sim", f"{MODEL}_r{SEED}_inc.npz"))
STATES = [("PRE", np.zeros(NS)), ("A", P3.increment(fw, MK["A"], "HS1")), ("B", P3.increment(fw, MK["B"], "HS1")), ("E1", ev_inc(46e-6 * FAC)),
          ("E2", np.max([P3.DB * zone_shape(h) for h in P3.ORDER], 0)), ("G", INC["G"]), ("GE", INC["GE"])]
X = np.asarray(net.nodes); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j); ln = np.asarray(net.seg_len, float)
bh = np.asarray(fw.S["bh"], bool); sm = 0.5 * (X[si] + X[sj])
ix = np.floor((sm[:, 0] - XL[0]) / DX).astype(int); iy = np.floor((sm[:, 1] - YL[0]) / DX).astype(int)
inside = (ix >= 0) & (ix < NX) & (iy >= 0) & (iy < NY) & ~bh; cell = iy[inside] * NX + ix[inside]
def top90(v):
    w = ln * v; o = np.argsort(-w); c = np.cumsum(w[o]) / max(w.sum(), 1e-300); return set(o[:np.searchsorted(c, 0.9) + 1].tolist())
out = {}; stats = {}
for src in SOURCES:
    B0 = None; Q0 = None
    for k, inc in STATES:
        b = P3.props(fw, x, inc)[0]; F = steady_field(fw.m, b, mode="radial", well=src); Q = float(F["Q"])
        sh = np.where(F["live"] & ~bh, np.abs(F["q"]), 0.0) / max(Q, 1e-300)
        out[f"{src}|{k}"] = sh.astype(np.float32)
        B = top90(sh) if Q > 0 else set()
        if k == "PRE": B0, Q0 = B, Q
        stats[f"{src}|{k}"] = dict(Q_ratio=Q / Q0 if Q0 > 0 else np.nan, J90=len(B & B0) / len(B | B0) if (B and B0) else np.nan)
for src in SOURCES:
    keep = np.max([out[f"{src}|{k}"] for k, _ in STATES], 0) >= 1e-3
    for k, _ in STATES: out[f"{src}|{k}"] = out[f"{src}|{k}"][keep]
    out[f"{src}|xy"] = np.stack([X[si[keep]], X[sj[keep]]], 1).astype(np.float32)
wells = {k: X[v].tolist() for k, v in net.wells.items()}
np.savez_compressed(FN, **out, _meta=json.dumps(dict(model=MODEL, seed=int(sd), stats=stats, wells=wells, grid=dict(xl=XL, yl=YL, dx=DX),
                    bh_segments=np.stack([X[si[bh]], X[sj[bh]]], 1).round(3).tolist(), sitesec=os.environ.get("SITESEC")), default=float))
print("saved", FN, {k: round(v["Q_ratio"], 2) for k, v in stats.items()})
