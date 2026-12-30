"""xh_flowpaths_v2 (30 Dec 2026, DESCRIPTIVE; Bernard 12:52, plan "Flow paths, critical paths, seismicity and step-by-step states on the
v16u9 reference" approved 13:10) = xh_flowpaths_v1 on the v16u9 reference states, with:
 - network built with sitesec_v17 + LINK_FILE; apertures and storage from out/scen_gk9_v29_link (pre' -> GK9o2m; bridges = K9o2 rise > 0.3 log);
 - sources inj1p1, inj1p4, inj2p4, inj1p2, prp1p1;
 - widest paths with the tie-robust order (rounded log T descending, then segment id), as critbond_tr_v2;
 - E (new): transient flow share = time integral of |q| per segment up to the field window end of the source (max window_s of its
   links), divided by Q t_end, for a constant-rate test with the calibrated storage (dfnhm LinearTransient, TIME_SCHEME as the scenarios,
   decade grid 12 per decade from 1 s, |q| integrated by the trapezoid rule on the step end points); QC: discrete mass balance
   (LinearTransient.run_mass) of the same run.
 - VARIANT v16u8check: the v1 set-up (sitesec_v16, out/scen_gk9_v26, b_GK9o, sources inj1p4, inj1p1) to check that A reproduces v1.
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B xh_flowpaths_v2.py <seed> [v16u9|v16u8check] -> out/xh_flowpaths_v2/<variant>_s<seed>.npz/.json
--- v1 docstring ---
xh_flowpaths_v1 (28 Dec 2026, DESCRIPTIVE; Bernard 08:48; definitions fixed here before running).
Cross-hole flow structure before (pre') and after (GK9o, out/scen_gk9_v26: new interval gains + K9o bridges) for sources INJ1-4 (S3.1)
and INJ1-1 (S1.2), in three of the 9 field-like v16u8 networks: 27 (reference; largest simulated onset gain), 202 (intermediate),
194 (no onset gain). Same model as the scenarios (160 m, step-A scaling, boreholes as high-T conduits).
Definitions (per network x source x state):
 A. Radial steady flow (dfnhm.backbone.analyse, mode "radial"): source at +1e4 Pa, 160 m edge at p0. This is a steady analogue of a
    constant-rate cross-hole test (the transient tests use a closed edge; for flow paths only relative flow matters). q/Q per segment.
    Flow backbone = live segments with |q| >= 1 % Q (analyse); L_flow, number of flowing fractures; d_Q = flow-participation measure
    (channeling(): (sum l a)^2 / sum l a^2 / sum l, a = |q|/Q); L90 = length fraction carrying 90 % of sum l|q|.
    Flow share by zone = sum l|q| over the zone / sum l|q| (zones: S1, S3 = fault fractures by family incl. damage zone; bg; bridges =
    segments whose aperture rose > 0.3 log under K9o; boreholes excluded).
 B. Flow-path change: per-segment change of a = |q|/Q; backbone overlap (Jaccard of the two flow backbones, boreholes excluded) and
    flow-weighted overlap sum min(w0, w1) / sum max(w0, w1), w = l|q|/sum l|q|.
 C. Critical path to every other borehole interval: widest path (maximum spanning forest on log T, boreholes conduits);
    bottleneck log T* = smallest log T on it; binding segment, whether it is a bridge. Dipole conductance C = Q/dp (source +1e4 Pa,
    monitoring interval at p0, rest no-flow) -> dlog C.
 D. Invasion percolation from the source (perc4 invasion_from, boreholes conduits) until the invaded cluster reaches 25 m: binding
    constriction (lowest log T invaded before 25 m) value and radius; invasion step and invading log T at which each monitoring
    interval is first reached (until all reached or the 160 m edge).
usage (from dfnhm/examples/field_analysis/windows): python3 xh_flowpaths_v1.py <seed> -> out/xh_flowpaths_v1/s<seed>.npz/.json"""
import os, sys, json, numpy as np
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); OUT = os.path.join(EX, "out", "xh_flowpaths_v2"); VAR = sys.argv[2] if len(sys.argv) > 2 else "v16u9"; assert VAR in ("v16u9", "v16u8check")
os.makedirs(OUT, exist_ok=True); SD = int(sys.argv[1]); FN = os.path.join(OUT, f"{VAR}_s{SD}"); assert not os.path.exists(FN + ".json")
os.environ["P2N_BC"] = "noflow"; os.environ["IV_T0"] = "refit_v2"; os.environ["OVR_SITESEC"] = "sitesec_v17" if VAR == "v16u9" else "sitesec_v16"
if VAR == "v16u9": os.environ["LINK_FILE"] = os.path.join(EX, "out", "link_inj2p4_v1.json")
sys.path[:0] = [WD, EX, os.path.dirname(EX), os.path.join(EX, "field_analysis")]
import p2n_core as C
from dfnhm.flow import solve
from dfnhm.backbone import analyse
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"))); I = C.setup_env("v16u8", CAL, 160)
M = C.Model(I, SD); fw = M.fw; net = fw.m.net; X = np.asarray(net.nodes); n = len(X)
cwd = os.getcwd(); import p2m_metrics as PM, perc4_radial_theory as P4; os.chdir(cwd)
lo, hi = X.min(0), X.max(0); edge = np.where((np.abs(X - lo) < 1e-6).any(1) | (np.abs(X - hi) < 1e-6).any(1))[0]
type(net).outer_nodes = property(lambda self: edge)
Z = np.load(os.path.join(EX, "out", "scen_gk9_v29_link" if VAR == "v16u9" else "scen_gk9_v26", "v16u8", f"seg_{SD}.npz")); KB, KP = ("b_K9o2", "b_GK9o2m") if VAR == "v16u9" else ("b_K9o", "b_GK9o"); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j); assert np.array_equal(si, Z["seg_i"])
bh = np.asarray(fw.S["bh"], bool); L = np.asarray(net.seg_len); mu, rg, p0 = fw.m.fluid.mu, fw.m.fluid.rho_g, fw.m.p0
FNm = list(fw.Z.FNAMES); zone = np.asarray(net.fr.zone)[np.asarray(net.seg_fid)]; zs = np.array([FNm[z][:2] if 0 <= z < len(FNm) else "bg" for z in zone])
bridged = ((np.log10(Z[KB]) - np.log10(Z["b_pre"])) > 0.3) & ~bh; zcat = np.where(bh, "bh", np.where(bridged, "bridge", zs))
STATES = {"pre": Z["b_pre"], "post": Z[KP]}; SOURCES = ["inj1p1", "inj1p4", "inj2p4", "inj1p2", "prp1p1"] if VAR == "v16u9" else ["inj1p4", "inj1p1"]
STORE = {"pre": Z["s_pre"], "post": Z["s_GK9o2m"]} if VAR == "v16u9" else None
WELLS = [w for w in net.wells if w.startswith(("inj", "prp"))]
_, _, _, a_to, a_seg, ptr = PM._graph(net)
def widest(w):  # maximum spanning forest (Kruskal); returns parent-edge tree for path queries
    o = np.lexsort((np.arange(len(w)), -np.round(w, 9))); par = np.arange(n)   # tie-robust: rounded log T descending, then segment id; adj = [[] for _ in range(n)]
    def f(x):
        while par[x] != x: par[x] = par[par[x]]; x = par[x]
        return x
    for e in o:
        u, v = f(si[e]), f(sj[e])
        if u == v: continue
        par[u] = v; adj[si[e]].append((sj[e], e)); adj[sj[e]].append((si[e], e))
    return adj
def path_bottleneck(adj, w, a, b):
    st = [(a, -1)]; prev = {a: (-1, -1)}
    while st:
        x, _ = st.pop()
        if x == b: break
        for y, e in adj[x]:
            if y not in prev: prev[y] = (x, e); st.append((y, e))
    if b not in prev: return np.nan, -1
    es = []; x = b
    while x != a: x, e = prev[x]; es.append(e)
    es = [e for e in es if not bh[e]]
    if not es: return np.inf, -1
    k = min(es, key=lambda e: w[e]); return float(w[k]), int(k)
res = dict(seed=SD, sources={}); arr = {}
for st, b in STATES.items():
    T = b ** 3 / (12 * mu); lT = np.log10(rg * T); lTc = np.where(bh, lT.max() + 5, lT); adj = widest(lTc)
    for src in SOURCES:
        A = analyse(fw.m, b, mode="radial", well=src); q = np.abs(A["field"]["q"]) / abs(A["Q"]); live = A["field"]["live"]; q[~live] = 0
        w = L * q; w[bh] = 0; W = w / w.sum(); oo = np.argsort(-w); cum = np.cumsum(w[oo]) / w.sum(); nb = ~bh & live
        L90 = float(L[oo][:np.searchsorted(cum, 0.9) + 1].sum() / L[nb].sum())
        share = {z: float(W[zcat == z].sum()) for z in ("S1", "S3", "bg", "bridge")}
        s0 = int(net.wells[src]); dn = np.hypot(*(X - X[s0]).T)
        Tq, rq, sq = P4.invasion_from(n, ptr, a_to, lTc[a_seg], a_seg, s0, dn); k25 = int(np.searchsorted(rq, 25, side="left") + 1); ib = int(np.argmin(Tq[:k25]))
        inv = {}; reached = np.full(n, -1);
        for k, e in enumerate(sq):
            for v in (si[e], sj[e]):
                if reached[v] < 0: reached[v] = k
        pairs = {}
        for o in WELLS:
            if o == src: continue
            c = int(net.wells[o]); bt, be = path_bottleneck(adj, lTc, s0, c)
            p, outf = solve(net, T, np.array([s0, c]), np.array([p0 + 1e4, p0])); Cd = abs(outf[0] if np.ndim(outf) and len(outf) == 2 else outf[s0]) / 1e4
            k = int(reached[c]); pairs[o] = dict(bottleneck_logT=bt, binding_seg=be, binding_is_bridge=bool(be >= 0 and bridged[be]), binding_zone=str(zcat[be]) if be >= 0 else "",
                                              logC=float(np.log10(Cd)) if Cd > 0 else np.nan, inv_step=k, inv_logT=float(Tq[:k + 1].min()) if k >= 0 else np.nan)
        res["sources"].setdefault(src, {})[st] = dict(Q=float(A["Q"]), L_flow=float(A["L_flow"]), n_frac_flow=int(A["n_frac_flow"]), d_Q=float(A["d_Q"]), L90=L90,
            share=share, inv_binding_logT=float(Tq[ib]), inv_binding_r=float(rq[ib]), inv_binding_seg=int(sq[ib]), inv_binding_zone=str(zcat[sq[ib]]), n_inv25=k25, pairs=pairs)
        arr[f"a_{src}_{st}"] = q; arr[f"fb_{src}_{st}"] = A["flow"] & ~bh; arr[f"inv_{src}_{st}"] = np.asarray(sq[:k25]); arr[f"invr_{src}_{st}"] = np.asarray(rq[:k25])
QCT = {}
if STORE is not None:   # E: transient flow share
    from dfnhm.model import LinearTransient, decade_grid
    from dfnhm.flow import segment_flux
    import pandas as _pd
    WIN = {s_: float(g.tstar.max()) for s_, g in _pd.read_csv(os.path.join(EX, "out", "windows", "pairs.csv"), encoding="utf-8").groupby("source")}   # field window end per source
    type(net).outer_nodes = property(lambda self: np.array([], int))   # transient tests use the closed edge (P2N_BC noflow), not the radial steady outlet
    for st, b in STATES.items():
        LT = LinearTransient(fw.m, b=b, s=STORE[st]); T = b ** 3 / (12 * mu)
        for src in SOURCES:
            tend = WIN[src]; t = np.asarray(decade_grid(1.0, tend, 12)); s0 = int(net.wells[src]); Q = 1e-6
            x = np.zeros(len(LT.free)); qv = np.zeros(len(LT.free)); qv[LT.pos[s0]] = Q; vol = np.zeros(len(si))
            def qseg(xf):
                p = np.zeros(n); p[LT.free] = xf; return np.abs(segment_flux(net, T, p))
            q_prev = qseg(x)
            for k in range(1, len(t)):
                dt = t[k] - t[k - 1]; x, _ = LT._step(dt, x, qv); q_now = qseg(x); vol += 0.5 * (q_prev + q_now) * dt; q_prev = q_now
            sh = L * 0 + vol / (Q * (t[-1] - t[0])); sh[bh] = 0
            arr[f"tr_{src}_{st}"] = sh
            QCT[f"{src}_{st}"] = dict(LinearTransient(fw.m, b=b, s=STORE[st]).run_mass(t, {s0: Q}), t_end=float(t[-1]), n_steps=int(len(t) - 1))
            ww = L * sh; ww = ww / ww.sum() if ww.sum() > 0 else ww
            res["sources"][src][st]["transient_share"] = {z: float(ww[zcat == z].sum()) for z in ("S1", "S3", "bg", "bridge")}
    type(net).outer_nodes = property(lambda self: edge)
for src in SOURCES:
    a0, a1 = arr[f"a_{src}_pre"], arr[f"a_{src}_post"]; f0, f1 = arr[f"fb_{src}_pre"], arr[f"fb_{src}_post"]
    w0, w1 = L * a0, L * a1; w0[bh] = 0; w1[bh] = 0; w0 /= w0.sum(); w1 /= w1.sum()
    res["sources"][src]["change"] = dict(jaccard_backbone=float((f0 & f1).sum() / max((f0 | f1).sum(), 1)),
                                         flow_overlap=float(np.minimum(w0, w1).sum() / np.maximum(w0, w1).sum()),
                                         backbone_len_new=float(L[f1 & ~f0].sum()), backbone_len_lost=float(L[f0 & ~f1].sum()))
np.savez(FN + ".npz", si=si, sj=sj, X=X, bh=bh, zcat=zcat, bridged=bridged, b_pre=Z["b_pre"], b_post=Z[KP], well_names=np.array(WELLS), well_nodes=np.array([int(net.wells[w]) for w in WELLS]), **arr)
res["qc"] = dict(settings=__import__("dfnhm.qc", fromlist=["settings"]).settings(), variant=VAR, env={k: os.environ.get(k) for k in ("P2N_BC", "IV_T0", "OVR_SITESEC", "LINK_FILE", "TIME_SCHEME")}, transient_mass=QCT)
json.dump(res, open(FN + ".json", "x", encoding="utf-8"), indent=1, default=float)
for src in SOURCES:
    d = res["sources"][src]; print(SD, src, {k: {m: (round(d[k][m], 3) if isinstance(d[k][m], float) else d[k][m]) for m in ("d_Q", "L90", "L_flow", "inv_binding_logT", "inv_binding_r", "inv_binding_zone")} for k in ("pre", "post")}, d["change"], flush=True)
