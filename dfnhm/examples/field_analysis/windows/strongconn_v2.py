"""strongconn_v2 (29 Dec 2026; strongconn_prereg.md as amended by strongconn_amend1.md, logged before running): strongconn_v1 with
(1) channel levels in FIELD-EQUIVALENT micrometres (model aperture = level x 1e-6 x 10^(shift/3); v1 applied them in model units, audit
pass 2 CR1), (2) base states pre' and GK9o2m from out/scen_gk9_v28 (states rebuilt after audits C1, M1, MA2-MA4), (3) storage of a
raised segment + (b_new - b) / 10^(shift/3) x c_w (field-equivalent fluid volume, MA4). Everything else as v1. Original docstring:
strongconn_v1 (28 Dec 2026; PRE-REGISTERED: strongconn_prereg.md, tag strongconn-prereg-20261228 on 2c6612cc, pushed by Bernard 13:49).
Per field-like network: pre' and GK9o (out/scen_v27_store) and GK9o + channel at b_c in {60, 100, 150, 250, 400} um. Channel = union of the
widest paths (maximum spanning forest on log T, boreholes as conduits) in the GK9o network from the INJ2-4 interval node to INJ1-2 and to
INJ1-1; non-borehole path segments with b < b_c raised to b_c, storage + (b_new - b) c_w. Tests and metrics as xh_drain_closure_v2 (closed
edge, field rates, TR-BDF2 on fw.grid(1, t*, 12) plus 1200 s; onset = first t with dp/q > theta of out/onset/pairs.csv, interpolated in
log t; dp/q at 1200 s; A = mean dp/q over t >= 0.9 t*). Channel flow share = max over channel segments of |q| / Q at 1200 s (INJ2-4).
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B strongconn_v2.py <seed> -> out/strongconn_v2/s<seed>.json"""
import os, sys, json, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); OUT = os.path.join(EX, "out", "strongconn_v2")
os.makedirs(OUT, exist_ok=True); SD = int(sys.argv[1]); FN = os.path.join(OUT, f"s{SD}.json"); assert not os.path.exists(FN)
os.environ["P2N_BC"] = "noflow"; os.environ["OVR_SITESEC"] = "sitesec_v16"; os.environ["IV_T0"] = "refit_v2"; sys.path[:0] = [WD, EX, os.path.dirname(EX), os.path.join(EX, "field_analysis")]
import p2n_core as C
from dfnhm.model import LinearTransient
from dfnhm.flow import conductance
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"), encoding="utf-8")); I = C.setup_env("v16u8", CAL, 160)
M = C.Model(I, SD); fw = M.fw; net = fw.m.net; X = np.asarray(net.nodes); n = len(X); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j)
Z = np.load(os.path.join(EX, "out", "scen_gk9_v28", "v16u8", f"seg_{SD}.npz")); FAC = 10.0 ** (float(CAL["M14_SHIFT"]) / 3); assert np.array_equal(si, Z["seg_i"])
bh = np.asarray(fw.S["bh"], bool); L = np.asarray(net.seg_len); mu, rg, cw = fw.m.fluid.mu, fw.m.fluid.rho_g, fw.m.fluid.c_w
ON = pd.read_csv(os.path.join(EX, "out", "onset", "pairs.csv")); bG, sG = Z["b_GK9o2m"], Z["s_GK9o2m"]
# widest paths (as xh_flowpaths_v1 / xh_mean_v1)
lT = np.log10(rg * bG ** 3 / (12 * mu)); lTc = np.where(bh, lT.max() + 5, lT); par = np.arange(n); adj = [[] for _ in range(n)]
def f(x):
    while par[x] != x: par[x] = par[par[x]]; x = par[x]
    return x
for e in np.argsort(-lTc, kind="stable"):
    u, v = f(si[e]), f(sj[e])
    if u == v: continue
    par[u] = v; adj[si[e]].append((sj[e], e)); adj[sj[e]].append((si[e], e))
def path(a, b):
    st, prev = [a], {a: (-1, -1)}
    while st:
        x = st.pop()
        if x == b: break
        for y, e in adj[x]:
            if y not in prev: prev[y] = (x, e); st.append(y)
    assert b in prev; es = []; x = b
    while x != a: x, e = prev[x]; es.append(e)
    return es
w24 = int(net.wells["inj2p4"]); P12, P11 = path(w24, int(net.wells["inj1p2"])), path(w24, int(net.wells["inj1p1"]))
chan = np.zeros(len(si), bool); chan[P12] = True; chan[P11] = True; chan &= ~bh
LEVELS = [60, 100, 150, 250, 400]; SOURCES = ["inj2p4", "prp1p2", "inj1p4", "inj1p1"]; OBS = [w for w in net.wells if w.startswith(("inj", "prp"))]
STATES = {"pre": (Z["b_pre"], Z["s_pre"], 0), "post": (bG, sG, 1)}
for bc in LEVELS:
    bm = bc * 1e-6 * FAC; bn = np.where(chan & (bG < bm), bm, bG); STATES[f"c{bc}"] = (bn, sG + (bn - bG) / FAC * cw, 1)
def xon(g, r, th, ab):
    if not np.isfinite(th): return np.nan
    if not len(ab): return np.inf
    k = ab[0]
    if k == 0 or r[k - 1] <= 0: return float(g[k])
    fr = (np.log10(th) - np.log10(r[k - 1])) / (np.log10(r[k]) - np.log10(r[k - 1]))
    return float(10 ** (np.log10(g[k - 1]) + np.clip(fr, 0, 1) * (np.log10(g[k]) - np.log10(g[k - 1]))))
res = dict(seed=SD, channel_segments=int(chan.sum()), channel_length=float(L[chan].sum()), path_len_inj1p2=float(L[P12].sum()), path_len_inj1p1=float(L[P11].sum()),
           channel_b_GK9o_um_field_equivalent=dict(min=float(bG[chan].min() / FAC * 1e6), median=float(np.median(bG[chan]) / FAC * 1e6), max=float(bG[chan].max() / FAC * 1e6)), fac=FAC, states={})
for stn, (b, s, post) in STATES.items():
    lt = LinearTransient(fw.m, b=b, s=s); free = lt.free; G = conductance(net, b ** 3 / (12 * mu)); res["states"][stn] = {}
    for src in SOURCES:
        q0, q1, tst = fw.src[src]; qml = q1 if post else q0; Q = fw.PD.FAC * qml * fw.PD.MLMIN / fw.cc.H; w = int(net.wells[src])
        grid = np.unique(np.r_[np.asarray(fw.grid(1.0, tst, 12)), 1200.0]); k1200 = int(np.searchsorted(grid, 1200.0))
        ri = [lt.pos.get(int(net.wells[o]), -1) for o in OBS]; x = np.zeros(len(free)); qv = np.zeros(len(free)); qv[lt.pos[w]] = Q
        Rec = np.zeros((len(grid), len(OBS))); share = np.nan
        for k in range(1, len(grid)):
            x, _ = lt._step(grid[k] - grid[k - 1], x, qv); Rec[k] = [x[i] if i >= 0 else 0.0 for i in ri]
            if k == k1200 and src == "inj2p4" and chan.any():
                full = np.zeros(n); full[free] = x; share = float(np.max(G[chan] * np.abs(full[si[chan]] - full[sj[chan]])) / Q)
        R = Rec / 1e3 / qml; d = res["states"][stn].setdefault(src, {"q_mlmin": qml, "channel_share_1200": share})
        for j, o in enumerate(OBS):
            if o == src: continue
            row = ON[(ON.source == src) & (ON.obs == o)]; th = float(row.theta.iloc[0]) if len(row) else np.nan
            ab = np.where(R[:, j] > th)[0] if np.isfinite(th) else []
            d[o] = dict(ton=xon(grid, R[:, j], th, ab), A=float(R[grid >= 0.9 * tst, j].mean()), r1200=float(R[k1200, j]))
json.dump(res, open(FN, "x", encoding="utf-8"), indent=1, default=float)
lg = lambda a, b: round(float(np.log10(a / b)), 2) if (np.isfinite(a) and np.isfinite(b) and a > 0 and b > 0) else None
S = res["states"]; print(SD, "chan", res["channel_segments"], round(res["channel_length"], 1), "m",
      {k: (lg(S[k]["inj2p4"]["inj1p1"]["r1200"], S["pre"]["inj2p4"]["inj1p1"]["r1200"]), lg(S["pre"]["inj2p4"]["prp1p2"]["ton"], S[k]["inj2p4"]["prp1p2"]["ton"])) for k in S if k != "pre"}, flush=True)
