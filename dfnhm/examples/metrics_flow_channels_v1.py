"""Flow-channelling and invasion-percolation metrics before and after, per injection source (22 Dec 2026; DESCRIPTIVE, post hoc).
Same network (M-B 36), states (pre, rule A, rule B, E1, E2) and steady field (injection at the source, AU tunnel drained) as
fig_flow_channels_v3 / fig_flow_channels_src_v1. Borehole segments are excluded from every metric (as in the figures).
Metrics, per source and state:
  Q_ratio     injected flow, state / pre
  d_Q         Maillot et al. (2016) channelling indicator (dfnhm.backbone.channeling): fraction of the live fracture length that
              effectively carries flow (lower = more channelled)
  L90_m, J90  length of the segments carrying 90 % of the length-weighted flow, and their overlap with the pre set (Jaccard)
  L_flow_m, n_frac_flow   flowing backbone: segments on the topological backbone (dead ends removed) carrying >= 1 % of Q
  IP (invasion percolation from the source node, Prim order on log10 T, borehole segments excluded), stopped when the invaded
     cluster first reaches a drained tunnel node:
     T_star      bottleneck = minimum log10 T invaded up to that point (critical-path transmissivity to the tunnel)
     bind_seg, r_bind_m    the segment that sets T_star and its distance from the source
     L_ip_m      length invaded up to that point
     ip_cover90  share of the L90 flow set (length) that lies inside the invaded cluster
usage (from dfnhm/examples): python3 metrics_flow_channels_v1.py -> out/flow_metrics_v1.json and .csv"""
import os, sys, json, numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE); sys.path[:0] = [HERE, os.path.join(HERE, "field_analysis")]
OUTJ = os.path.join(HERE, "out", "flow_metrics_v1.json"); OUTC = os.path.join(HERE, "out", "flow_metrics_v1.csv")
assert not os.path.exists(OUTJ) and not os.path.exists(OUTC)
SEED, SRC = 36, None
sys.argv = ["p3_model.py", "mb", "steps"]
import p3_model as PMOD
P3, PM = PMOD.P3, PMOD.PM
from dfnhm.backbone import steady_field
import heapq, pandas as pd
from dfnhm.backbone import channeling, topological_backbone

sd, nm, x = [m for m in P3.members(False) if int(m[0]) == SEED][0]; fw = PM.forward(sd); FAC = PMOD.FAC
u = fw.u; nb = ~np.asarray(u["bh"], bool); mid = np.asarray(u["mid"]); tree = cKDTree(mid)
def ev_inc(db):
    inc = np.zeros(len(mid))
    for h in P3.ORDER:
        P = PM.projected_events(fw, [h])[0]; msk = np.zeros(len(mid), bool)
        if len(P):
            for idx in tree.query_ball_point(P, 1.0): msk[idx] = True
        inc = np.maximum(inc, np.where(msk & nb, db, 0.0))
    return inc
def zone_inc():
    Z = fw.Z; r0, l0 = Z.R_NEAR, Z.LAM; inc = np.zeros(len(mid))
    try:
        Z.R_NEAR, Z.LAM = 1.5, 5.0
        for h in P3.ORDER: inc = np.maximum(inc, P3.DB * Z._v8_inc(fw.S, h, 1.0, "real"))
    finally: Z.R_NEAR, Z.LAM = r0, l0
    return np.where(nb, inc, 0.0)
MK = {v: P3.masks(fw, v) for v in ("A", "B")}
STATES = [("pre", np.zeros(len(mid))), ("A", P3.increment(fw, MK["A"], "HS1")), ("B", P3.increment(fw, MK["B"], "HS1")),
          ("E1", ev_inc(46e-6 * FAC)), ("E2", zone_inc())]

net = fw.m.net; X = np.asarray(net.nodes); ln = np.asarray(net.seg_len, float); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j)
bh = np.asarray(fw.S["bh"], bool); n = len(X); outer = np.zeros(n, bool); outer[np.asarray(net.outer_nodes)] = True
SRCS = ["inj2p4", "inj1p4", "inj1p1"]
okseg = np.flatnonzero(~bh); o = np.argsort(np.r_[si[okseg], sj[okseg]], kind="stable")
a_from = np.r_[si[okseg], sj[okseg]][o]; a_to = np.r_[sj[okseg], si[okseg]][o]; a_seg = np.r_[okseg, okseg][o]
ptr = np.r_[0, np.cumsum(np.bincount(a_from, minlength=n))]
def ip_to_tunnel(Tlog, s):
    inv = np.zeros(n, bool); inv[s] = True; h = []; seq = []
    for k in range(ptr[s], ptr[s + 1]): heapq.heappush(h, (-Tlog[a_seg[k]], a_seg[k], a_to[k]))
    while h:
        w, sg, u = heapq.heappop(h)
        if inv[u]: continue
        inv[u] = True; seq.append(sg)
        if outer[u]: break
        for k in range(ptr[u], ptr[u + 1]):
            if not inv[a_to[k]]: heapq.heappush(h, (-Tlog[a_seg[k]], a_seg[k], a_to[k]))
    seq = np.array(seq, int); reached = bool(len(seq)) and outer[u]
    j = int(np.argmin(Tlog[seq])); return dict(reached=reached, seq=seq, T_star=float(Tlog[seq[j]]), bind=int(seq[j]))
def top90(v):
    w = ln * v; oo = np.argsort(-w); c = np.cumsum(w[oo]) / w.sum(); return set(oo[:np.searchsorted(c, 0.9) + 1].tolist())
rows = []; mid = 0.5 * (X[si] + X[sj]); rg = fw.m.fluid.rho_g; mu = fw.m.fluid.mu
for SRC in SRCS:
    s = int(net.wells[SRC]); base = None
    for k, inc in STATES:
        b = P3.props(fw, x, inc)[0]; F = steady_field(fw.m, b, mode="radial", well=SRC); Qk = float(F["Q"])
        live = F["live"] & ~bh; qq = np.where(live, np.abs(F["q"]), 0.0); sh = qq / max(Qk, 1e-300)
        B90 = top90(sh); topo = topological_backbone(net, live, F["terminals"], [s]); fl = topo & (sh >= 0.01)
        Tlog = np.log10(rg * b ** 3 / (12 * mu)); ip = ip_to_tunnel(Tlog, s); ipset = set(ip["seq"].tolist())
        r = dict(source=SRC, state=k, Q=Qk, d_Q=float(channeling(net, np.where(live, F["q"], 0.0), live)),
                 L90_m=float(ln[list(B90)].sum()), L_flow_m=float(ln[fl].sum()), n_frac_flow=int(len(np.unique(np.asarray(net.seg_fid)[fl]))),
                 ip_reached=ip["reached"], T_star=ip["T_star"], bind_seg=ip["bind"], r_bind_m=float(np.hypot(*(mid[ip["bind"]] - X[s]))),
                 L_ip_m=float(ln[ip["seq"]].sum()), ip_cover90=float(ln[list(B90 & ipset)].sum() / ln[list(B90)].sum()))
        if base is None: base = dict(Q=Qk, B90=B90, ip=ipset, bind=ip["bind"], T=ip["T_star"])
        r.update(Q_ratio=Qk / base["Q"], J90=len(B90 & base["B90"]) / len(B90 | base["B90"]),
                 J_ip=len(ipset & base["ip"]) / len(ipset | base["ip"]), same_bind=ip["bind"] == base["bind"], dT_star=ip["T_star"] - base["T"])
        rows.append(r)
D = pd.DataFrame(rows); os.makedirs(os.path.dirname(OUTC), exist_ok=True)
D.to_csv(open(OUTC, "x"), index=False); json.dump(dict(seed=int(sd), rows=rows), open(OUTJ, "x"), indent=1, default=lambda v: v.item() if hasattr(v, "item") else str(v))
pd.set_option("display.width", 250); print(D.drop(columns=["Q", "bind_seg"]).round(3).to_string(index=False))
