"""xh_drain_closure_v2 (28 Dec 2026): v1 with the onset interpolated in log t between time steps (v1 onsets were snapped to the
12-per-decade grid, steps of 0.08-0.15 log, the size of the effect). Nothing else changed.
xh_drain_closure_v1 (28 Dec 2026, DESCRIPTIVE; Bernard 12:00 "Do both 1 and 2"): can a drain or local closure make post-stimulation
cross-hole responses slower, as in the field (INJ2-4 -> PRP1-2 solid; INJ2-4 -> INJ2-1, PRP3-2 weaker)? Choices fixed here before running:
 states (per field-like network, apertures/storage from out/scen_v27_store): pre' ; post = GK9o ;
   post+D  = GK9o + drain: the INJ2-2 interval node held at dp = 0 (inventory 13 Mar: water from the INJ2-2 inner rod, 80 mL/min; in the
             perturbation sense a leak to the tunnel at constant head). Drain flow at t = 1200 s is reported to compare with 80 mL/min.
   post+C  = GK9o + closure: non-borehole segments with midpoint within 3 m of the PRP1-2 or INJ2-1 interval node, aperture x 10^(-1/3)
             (T -1 log), storage unchanged.
   post+DC = both.
 tests: sources INJ2-4, PRP1-2 (reciprocal check), INJ1-4, INJ1-1; field rates of each campaign; closed edge; TR-BDF2 on fw.grid(1, t*, 12).
 per pair: onset = first t with dp/q > theta (theta from out/onset/pairs.csv, same rule as the field, no noise, no hold); A = mean dp/q
   over t >= 0.9 t*; dp/q at 1200 s. dp/q in kPa per mL/min.
usage (from dfnhm/examples/field_analysis/windows): python3 xh_drain_closure_v2.py <seed> -> out/xh_drain_closure_v2/s<seed>.json"""
import os, sys, json, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); OUT = os.path.join(EX, "out", "xh_drain_closure_v2")
os.makedirs(OUT, exist_ok=True); SD = int(sys.argv[1]); FN = os.path.join(OUT, f"s{SD}.json"); assert not os.path.exists(FN)
os.environ["P2N_BC"] = "noflow"; sys.path[:0] = [WD, EX, os.path.dirname(EX), os.path.join(EX, "field_analysis")]
import p2n_core as C
from dfnhm.model import LinearTransient
from dfnhm.flow import laplacian
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"), encoding="utf-8")); I = C.setup_env("v16u8", CAL, 160)
M = C.Model(I, SD); fw = M.fw; net = fw.m.net; X = np.asarray(net.nodes); n = len(X); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j)
Z = np.load(os.path.join(EX, "out", "scen_v27_store", "v16u8", f"seg_{SD}.npz")); assert np.array_equal(si, Z["seg_i"])
bh = np.asarray(fw.S["bh"], bool); mid = 0.5 * (X[si] + X[sj]); mu = fw.m.fluid.mu
ON = pd.read_csv(os.path.join(EX, "out", "onset", "pairs.csv"))
SOURCES = ["inj2p4", "prp1p2", "inj1p4", "inj1p1"]; OBS = [w for w in net.wells if w.startswith(("inj", "prp"))]
near = np.zeros(len(si), bool)
for w in ("prp1p2", "inj2p1"): near |= (np.hypot(*(mid - X[int(net.wells[w])]).T) <= 3.0)
near &= ~bh; bG, sG = Z["b_GK9o"], Z["s_GK9o"]; bC = np.where(near, bG * 10 ** (-1 / 3), bG)
DRAIN = int(net.wells["inj2p2"]); OUTER0 = np.asarray(net.outer_nodes).copy(); cls = type(net); _orig = cls.outer_nodes
STATES = {"pre": (Z["b_pre"], Z["s_pre"], False, 0), "post": (bG, sG, False, 1), "post_D": (bG, sG, True, 1), "post_C": (bC, sG, False, 1), "post_DC": (bC, sG, True, 1)}
def xon(g, r, th, ab):
    if not np.isfinite(th): return np.nan
    if not len(ab): return np.inf
    k = ab[0]
    if k == 0 or r[k - 1] <= 0: return float(g[k])
    f = (np.log10(th) - np.log10(max(r[k - 1], 1e-300))) / (np.log10(r[k]) - np.log10(max(r[k - 1], 1e-300)))
    return float(10 ** (np.log10(g[k - 1]) + np.clip(f, 0, 1) * (np.log10(g[k]) - np.log10(g[k - 1]))))
res = dict(seed=SD, closure_segments=int(near.sum()), closure_length=float(np.asarray(net.seg_len)[near].sum()), states={})
for st, (b, s, drain, post) in STATES.items():
    cls.outer_nodes = property(lambda self, d=drain: np.union1d(OUTER0, [DRAIN]) if d else OUTER0)
    lt = LinearTransient(fw.m, b=b, s=s); free = lt.free; A = laplacian(net, b ** 3 / (12 * mu)) if drain else None
    for src in SOURCES:
        q0, q1, tst = fw.src[src]; qml = q1 if post else q0; Q = fw.PD.FAC * qml * fw.PD.MLMIN / fw.cc.H; w = int(net.wells[src])
        grid = np.unique(np.r_[np.asarray(fw.grid(1.0, tst, 12)), 1200.0]); k1200 = int(np.searchsorted(grid, 1200.0))
        rec = [int(net.wells[o]) for o in OBS]; ri = [lt.pos.get(r, -1) for r in rec]
        x = np.zeros(len(free)); qv = np.zeros(len(free)); qv[lt.pos[w]] = Q; Rec = np.zeros((len(grid), len(rec))); qd = np.nan
        for k in range(1, len(grid)):
            x, _ = lt._step(grid[k] - grid[k - 1], x, qv); Rec[k] = [x[i] if i >= 0 else 0.0 for i in ri]
            if drain and k == k1200: full = np.zeros(n); full[free] = x; qd = -float(np.ravel(A[DRAIN] @ full)[0])
        R = Rec / 1e3 / qml; d = res["states"].setdefault(st, {}).setdefault(src, {"q_mlmin": qml})
        if drain: d["drain_frac_1200"] = qd / Q
        for j, o in enumerate(OBS):
            if o == src: continue
            row = ON[(ON.source == src) & (ON.obs == o)]; th = float(row.theta.iloc[0]) if len(row) else np.nan
            ab = np.where(R[:, j] > th)[0] if np.isfinite(th) else []
            d[o] = dict(ton=xon(grid, R[:, j], th, ab), A=float(R[grid >= 0.9 * tst, j].mean()), r1200=float(R[k1200, j]))
cls.outer_nodes = _orig
json.dump(res, open(FN, "x", encoding="utf-8"), indent=1, default=float)
d = res["states"]; print(SD, "closure segs", res["closure_segments"], "drain frac", round(d["post_D"]["inj2p4"]["drain_frac_1200"], 3),
      {st: round(d[st]["inj2p4"]["prp1p2"]["ton"], 1) for st in d}, flush=True)
