"""Flow-path test (FP), SIMULATION step (flowpath_prereg.md, tag flowpath-prereg-20261222, approved by Bernard 22 Dec 19:42).
For one model (mb|v15) and one admissible network (best calibrated set), builds the full-sequence states PRE, A, B, E1, E2, G, GE with the
Phase 3 code paths (p3_model.py), and the positive controls PC1, PC2 per source (from CH1e, applied to PRE), then for each of the 7 sources:
  - transient test at the field rate (pre rate for PRE and the controls, post rate for the stimulated states) and duration (fw.src),
    region = segments whose two end nodes reached >= 1 % of the source pressure change in the PRE test (end of test);
    V_f = time integral of sum over the fracture's region segments of T |dp| (= |q| x length), fracture level;
    metrics: d_Q, L90 share, O (sum of min of flow shares), J90 (fractures carrying 90 % of the flow), injectivity ratio;
  - secondary, steady injection to the drained tunnel: Q ratio, segment d_Q, segment J90, invasion-percolation bottleneck to the tunnel.
Also: model interval gains of every state (dlogT = 3 log10(iv_b / iv_b_pre)) against the PR gains.
Saves the G and GE increments for the cross-hole rescoring (flowpath_rescore_sim.py). New script only; nothing else modified.
usage (from dfnhm/examples): python3 field_analysis/rescore/flowpath_sim.py mb|v15 <seed>  -> out/flowpath/sim/<model>_r<seed>.json, _inc.npz"""
import os, sys, json, heapq, time, numpy as np, pandas as pd
from scipy.spatial import cKDTree
MODEL, SEED = sys.argv[1], int(sys.argv[2]); EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
sys.path.insert(0, EX); os.chdir(EX)
OUT = os.path.join(EX, "out", "flowpath", "sim"); os.makedirs(OUT, exist_ok=True)
FN, FNI = os.path.join(OUT, f"{MODEL}_r{SEED}.json"), os.path.join(OUT, f"{MODEL}_r{SEED}_inc.npz")
assert not os.path.exists(FN) and not os.path.exists(FNI), FN
SOURCES = ["inj1p1", "inj1p4", "inj2p4", "inj2p5", "prp1p1", "prp1p2", "prp1p3"]
FREG, PC_DLOG, PC1_LEN, PC1_SHARE = 0.01, 2.0, 0.10, 0.01
PRG = pd.read_csv(os.path.join(EX, "out", "pr", "intervals.csv"), index_col=0)["dlogT_refit"]
sys.argv = ["p3_model.py", MODEL, "steps"]
import p3_model as PMOD
from dfnhm.backbone import steady_field
P3, PM = PMOD.P3, PMOD.PM; FAC = PMOD.FAC
mem = [m for m in P3.members(False) if int(m[0]) == SEED]; assert len(mem) == 1, f"network {SEED} not an admissible member"
t0 = time.time(); sd, nm, x = mem[0]; fw = PM.forward(sd); Z = fw.Z; u = fw.u; net = fw.m.net; mu = fw.m.fluid.mu
nb = ~np.asarray(u["bh"], bool); mid = np.asarray(u["mid"]); tree = cKDTree(mid); NS = len(mid)
ln = np.asarray(net.seg_len, float); fid = np.asarray(net.seg_fid); nf = int(fid.max()) + 1; si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j)
bhseg = np.asarray(fw.S["bh"], bool); bh_f = np.unique(fid[bhseg]); W = net.wells
TGT = {h: float(PRG[Z.INJ[h]]) for h in P3.ORDER}

# ---------- increments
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
MK = {v: P3.masks(fw, v) for v in ("A", "B")}
def ivb(inc):
    bsub = P3.props(fw, x, inc)[2]; out = {}
    for h in P3.ORDER:
        cf = fw.S["ivcell"].get(Z.INJ[h], {}); c = np.concatenate([np.asarray(v, int) for v in cf.values()]) if cf else np.zeros(0, int)
        out[h] = float(np.sum(u["l"][c]) / np.sum(u["l"][c] / bsub[c] ** 3)) ** (1 / 3) if len(c) else np.nan
    return out
IV0 = ivb(np.zeros(NS))
def gains(inc): iv = ivb(inc); return {h: 3 * np.log10(iv[h] / IV0[h]) for h in P3.ORDER}
def matched(shapes):
    """per-stimulation amplitudes a_h so that each interval's model gain equals the PR gain; inc = max_h a_h shape_h."""
    a = {h: 0.0 for h in P3.ORDER}; build = lambda a: np.max([a[h] * shapes[h] for h in P3.ORDER], 0)
    for sweep in range(6):
        for h in P3.ORDER:
            lo, hi = 0.0, 2e-3; b = dict(a); b[h] = hi
            if gains(build(b))[h] < TGT[h]: a[h] = hi; continue
            for _ in range(40):
                b[h] = 0.5 * (lo + hi)
                if gains(build(b))[h] < TGT[h]: lo = b[h]
                else: hi = b[h]
            a[h] = hi
        g = gains(build(a))
        if max(abs(g[h] - TGT[h]) for h in P3.ORDER) <= 0.01: break
    return build(a), a, sweep + 1
incG, aG, swG = matched({h: np.where(MK["A"][h], 1.0, 0.0) for h in P3.ORDER})
incGE, aGE, swGE = matched({h: zone_shape(h) for h in P3.ORDER})
STATES = [("PRE", np.zeros(NS)), ("A", P3.increment(fw, MK["A"], "HS1")), ("B", P3.increment(fw, MK["B"], "HS1")),
          ("E1", ev_inc(46e-6 * FAC)), ("E2", np.max([P3.DB * zone_shape(h) for h in P3.ORDER], 0)), ("G", incG), ("GE", incGE)]
GAINS = {k: gains(v) for k, v in STATES}
OPEN = {k: float(np.sum(np.asarray(u["l"])[v > 0])) for k, v in STATES}
np.savez_compressed(FNI, G=incG, GE=incGE)
print(MODEL, SEED, "states built", round(time.time() - t0), "s; G gains", {h: round(GAINS["G"][h], 3) for h in P3.ORDER},
      "GE gains", {h: round(GAINS["GE"][h], 3) for h in P3.ORDER}, flush=True)

# ---------- transient tests
def props(inc): b, s, _ = P3.props(fw, x, inc); return b, s
def test(b, s, src, post, sol=None):
    T = b ** 3 / (12 * mu); sol = sol or fw.LT(fw.m, b=b, s=s)
    q0, q1, dur = fw.src[src]; Q = fw.PD.FAC * (q1 if post else q0) * fw.PD.MLMIN / fw.cc.H
    t = np.asarray(fw.grid(1.0, dur, 12)); _, rec = sol.run(t, q={W[src]: Q}, record=list(sol.free))
    P = np.zeros((len(t), len(net.nodes))); P[:, sol.free] = rec
    V = np.trapezoid(T[None, :] * np.abs(P[:, si] - P[:, sj]), t, axis=0); pe = P[-1]
    return dict(V=V, pe=pe, ps=float(pe[W[src]]), II=float(Q / max(pe[W[src]], 1e-300)))
def met(V, mask):
    Sf = np.bincount(fid[mask], ln[mask], nf); Vf = np.bincount(fid[mask], V[mask], nf); k = Sf > 0; Sk, Vk = Sf[k], Vf[k]; ids = np.flatnonzero(k)
    if Vk.sum() <= 0: return dict(dQ=np.nan, L90=np.nan), None
    dQ = Vk.sum() ** 2 / np.sum(Vk ** 2 / Sk) / Sk.sum(); o = np.argsort(-(Vk / Sk)); c = np.cumsum(Vk[o]) / Vk.sum(); n90 = np.searchsorted(c, 0.9) + 1
    w = np.zeros(nf); w[ids] = Vk / Vk.sum(); bb = np.zeros(nf, bool); bb[ids[o[:n90]]] = True
    return dict(dQ=float(dQ), L90=float(Sk[o][:n90].sum() / Sk.sum())), (w, bb)

# ---------- steady secondary (as metrics_flow_channels_v1.py)
from dfnhm.backbone import channeling
outer = np.zeros(len(net.nodes), bool); outer[np.asarray(net.outer_nodes)] = True
okseg = np.flatnonzero(~bhseg); o_ = np.argsort(np.r_[si[okseg], sj[okseg]], kind="stable")
a_to = np.r_[sj[okseg], si[okseg]][o_]; a_seg = np.r_[okseg, okseg][o_]; ptr = np.r_[0, np.cumsum(np.bincount(np.r_[si[okseg], sj[okseg]][o_], minlength=len(net.nodes)))]
def ip(Tlog, s):
    inv = np.zeros(len(net.nodes), bool); inv[s] = True; h = []; seq = []; reached = False
    for k in range(ptr[s], ptr[s + 1]): heapq.heappush(h, (-Tlog[a_seg[k]], a_seg[k], a_to[k]))
    while h:
        w, sg, v = heapq.heappop(h)
        if inv[v]: continue
        inv[v] = True; seq.append(sg)
        if outer[v]: reached = True; break
        for k in range(ptr[v], ptr[v + 1]):
            if not inv[a_to[k]]: heapq.heappush(h, (-Tlog[a_seg[k]], a_seg[k], a_to[k]))
    seq = np.array(seq, int); j = int(np.argmin(Tlog[seq])) if len(seq) else 0
    return reached, (float(Tlog[seq[j]]) if len(seq) else np.nan), (int(seq[j]) if len(seq) else -1)
def top90(v):
    wv = ln * v; oo = np.argsort(-wv); c = np.cumsum(wv[oo]) / max(wv.sum(), 1e-300); return set(oo[:np.searchsorted(c, 0.9) + 1].tolist())
def steady(b, src):
    F = steady_field(fw.m, b, mode="radial", well=src); live = F["live"] & ~bhseg; Q = float(F["Q"]); sh = np.where(live, np.abs(F["q"]), 0.0) / max(Q, 1e-300)
    r, Ts, bs = ip(np.log10(fw.m.fluid.rho_g * b ** 3 / (12 * mu)), int(W[src]))
    return dict(Q=Q, dQ=float(channeling(net, np.where(live, F["q"], 0.0), live)), B90=top90(sh), ip_reached=r, T_star=Ts, bind_seg=bs,
                r_bind_m=float(np.hypot(*(0.5 * (np.asarray(net.nodes)[si[bs]] + np.asarray(net.nodes)[sj[bs]]) - np.asarray(net.nodes)[W[src]]))) if bs >= 0 else np.nan)

# ---------- run
SOL = {}; BS = {}
for k, inc in STATES: b, s = props(inc); BS[k] = (b, s); SOL[k] = fw.LT(fw.m, b=b, s=s)
res = {"transient": {}, "steady": {}, "controls": {}}; missing = [s for s in SOURCES if s not in W or s not in fw.src]
for src in [s for s in SOURCES if s not in missing]:
    pre = test(*BS["PRE"], src, False, SOL["PRE"])
    reg = (pre["pe"][si] >= FREG * pre["ps"]) & (pre["pe"][sj] >= FREG * pre["ps"]) & ~bhseg
    mp, wp = met(pre["V"], reg); R = {"PRE": dict(mp, O=1.0, J90=1.0, II_ratio=1.0, region_m=float(ln[reg].sum()))}
    def score(r_):
        m, w = met(r_["V"], reg); O = J = np.nan
        if wp is not None and w is not None: O = float(np.minimum(wp[0], w[0]).sum()); J = float((wp[1] & w[1]).sum() / max((wp[1] | w[1]).sum(), 1))
        return dict(m, O=O, J90=J, II_ratio=r_["II"] / pre["II"])
    for k, _ in STATES[1:]: R[k] = score(test(*BS[k], src, True, SOL[k]))
    # positive controls (CH1e rules), on PRE at the pre rate
    src_f = np.unique(fid[(si == W[src]) | (sj == W[src])]); excl = np.isin(np.arange(nf), np.r_[src_f, bh_f])
    Sf = np.bincount(fid[reg], ln[reg], nf); Vf = np.bincount(fid[reg], pre["V"][reg], nf); inreg = Sf > 0
    pn = 0.5 * (pre["pe"][si] + pre["pe"][sj]); Pf = np.bincount(fid[reg], (pn * ln)[reg], nf) / np.where(inreg, Sf, 1)
    share = Vf / max(Vf.sum(), 1e-300); medP = np.median(Pf[inreg]); C = {}
    cand = np.flatnonzero(inreg & ~excl & (Pf > medP) & (share < PC1_SHARE)); cand = cand[np.argsort(-Pf[cand], kind="stable")]
    if len(cand):
        n1 = int(np.searchsorted(np.cumsum(Sf[cand]), PC1_LEN * Sf[inreg].sum())) + 1; sel = cand[:n1]
        b = np.where(np.isin(fid, sel), BS["PRE"][0] * 10 ** (PC_DLOG / 3), BS["PRE"][0]); C["PC1"] = dict(score(test(b, BS["PRE"][1], src, False)), n_fractures=int(len(sel)))
    else: C["PC1"] = dict(O=np.nan, J90=np.nan, n_fractures=0)
    c2 = np.flatnonzero(inreg & ~excl)
    if len(c2):
        f2 = c2[np.argmax(share[c2])]; b = np.where(fid == f2, BS["PRE"][0] * 10 ** (-PC_DLOG / 3), BS["PRE"][0])
        C["PC2"] = dict(score(test(b, BS["PRE"][1], src, False)), fracture=int(f2), pre_share=float(share[f2]))
    else: C["PC2"] = dict(O=np.nan, J90=np.nan)
    res["transient"][src] = R; res["controls"][src] = C
    S0 = steady(BS["PRE"][0], src); SR = {}
    for k, _ in STATES:
        Sk = S0 if k == "PRE" else steady(BS[k][0], src)
        SR[k] = dict(Q_ratio=Sk["Q"] / S0["Q"] if S0["Q"] > 0 else np.nan, dQ=Sk["dQ"],    # guard (22 Dec, after v15 31/37/43 stopped: steady Q = 0 for a source not connected to the tunnel)
                     J90_seg=len(Sk["B90"] & S0["B90"]) / len(Sk["B90"] | S0["B90"]) if S0["Q"] > 0 and Sk["Q"] > 0 else np.nan,
                     ip_reached=Sk["ip_reached"], T_star=Sk["T_star"], dT_star=Sk["T_star"] - S0["T_star"], same_bind=Sk["bind_seg"] == S0["bind_seg"], r_bind_m=Sk["r_bind_m"])
    res["steady"][src] = SR
    print(MODEL, SEED, src, {k: round(v["O"], 3) for k, v in R.items()}, {k: round(v["O"], 3) for k, v in C.items()}, round(time.time() - t0), "s", flush=True)
meta = dict(model=MODEL, seed=int(sd), prereg_tag="flowpath-prereg-20261222", missing_sources=missing, targets_PR=TGT, iv_b_pre=IV0,
            gains=GAINS, opened_length_m=OPEN, G_amp=aG, GE_amp=aGE, sweeps=dict(G=swG, GE=swGE), runtime_s=round(time.time() - t0))
json.dump(dict(meta=meta, **res), open(FN, "x"), indent=1, default=lambda v: v.item() if hasattr(v, "item") else (None if v != v else str(v)))
print("saved", FN, flush=True)
