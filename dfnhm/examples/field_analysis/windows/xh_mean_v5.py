"""xh_mean_v5 (29 Dec 2026; xh_mean_v4_amend.md addendum 1): xh_mean_v4 with the maximum-principle tolerance 1e-8 of the fixed range (was 1e-9).
xh_mean_v4 (29 Dec 2026; xh_mean_v4_amend.md, logged before running): xh_mean_v3 with t_connect = 1e-14 in every steady solve
(sealed-only clusters dropped); two-well conductance between wells in different clusters = 0, not solved, not gated (counted);
radial steady metrics NaN for a source whose cluster has no edge node (isolated, not gated, listed). Transient part unchanged.
xh_mean_v3 (29 Dec 2026; descriptive re-run after the audits): xh_mean_v2 with (1) every steady solve by dfnhm.steady.solve, gated on
dfnhm.steady.steady_qc (audit M2/MA5; records stored under key "qc"), also inside dfnhm.backbone.analyse; (2) states pre' and GK9o2m from
out/scen_gk9_v28 (G2 and K9o2 for the cell categories). The out-of-range mask of v2 is kept but must remove nothing (counted).
xh_mean_v2 (28 Dec 2026): xh_mean_v1 with the steady head of nodes outside the source-connected cluster set to NaN (v1 averaged
those nodes as h = -p0/1e4, giving spurious negative mean heads); transient fields saved as dp/dp_source floored at 1e-3. Nothing else changed.
xh_mean_v1 (28 Dec 2026, DESCRIPTIVE; Bernard 09:18 "average pre and post DFNs for all the different metrics, steady vs transient";
answers: mean maps on a grid + mean metric panels + probability maps; sources INJ1-4, INJ1-1, INJ2-4). Definitions fixed here before running.
Per field-like network (the 9 of E1) x state (pre' = b_pre/s_pre, post = GK9o: b_GK9o/s_GK9o from out/scen_v27_store, which reproduces
out/scen_gk9_v26 apertures exactly and adds the storage) x source:
 STEADY (as xh_flowpaths_v1): radial steady flow, source +1e4 Pa, 160 m edge at p0. Per segment a = |q|/Q, flow backbone (|q| >= 1 % Q),
   head h = (p - p0)/1e4 per node; invasion percolation from the source to 25 m (invaded segments). Metrics: d_Q, L90, L_flow, flow share
   S1/S3/bg/bridge, invasion binding log T and radius, median widest-path bottleneck log T* and median dipole log C over the other intervals.
 TRANSIENT (the scenario model): closed edge, constant rate at the field rate of that campaign (Qpre for pre', Qpost for post), TR-BDF2 on
   fw.grid(1, 1e4, 12). Field dp(t) at t = 10, 100, 1000, 10000 s, normalised by the rate (dp/Q). Metric: pressurised fracture length
   L_p(t) = length of non-borehole segments with dp >= 1 % of the source dp at t (both segment ends), and its 10 % analogue.
   Steady analogue for comparison: length with h >= 0.01 (and 0.1).
 GRID: 1 m cells over the well field +/- 20 m. Per cell: flow density sum(l a)/1 m^2; backbone and invasion indicators; fracture
   occupancy; mean nodal steady head and transient dp/Q of the nodes in the cell. Ensemble means / probabilities are made in
   fig_xh_mean_v1.py (head maps: mean over the networks with fracture in that cell; probabilities: fraction of all 9 networks).
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B xh_mean_v5.py <seed> -> out/xh_mean_v5/s<seed>.npz/.json"""
import os, sys, json, numpy as np
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); OUT = os.path.join(EX, "out", "xh_mean_v5")
os.makedirs(OUT, exist_ok=True); SD = int(sys.argv[1]); FN = os.path.join(OUT, f"s{SD}"); assert not os.path.exists(FN + ".json")
os.environ["P2N_BC"] = "noflow"; os.environ["OVR_SITESEC"] = "sitesec_v16"; os.environ["IV_T0"] = "refit_v2"; sys.path[:0] = [WD, EX, os.path.dirname(EX), os.path.join(EX, "field_analysis")]
import p2n_core as C
from dfnhm import steady, backbone as _bb
from dfnhm.qc import gate
QCREC = []; TC = 1e-14; TOL_MP = 1e-8
from dfnhm.qc import TOL_STEADY, TOL_BAL
from dfnhm.flow import components
def solve(net, T, dn, dv, q=None):
    p, o = steady.solve(net, T, dn, dv, q=q, t_connect=TC); r = steady.steady_qc(net, T, p, dn, o, q=q, dir_vals=dv, t_connect=TC)
    v = np.asarray(dv, float); rngv = v.max() - v.min(); live = np.isfinite(p)
    exc = float(max(0.0, np.max(v.min() - p[live]), np.max(p[live] - v.max())) / rngv) if rngv > 0 else 0.0
    other = r["rel_residual"] <= TOL_STEADY and r["dir_balance"] <= TOL_BAL and r.get("out_vs_flux", 0) <= TOL_BAL
    r.update(max_excursion=exc, tol_max_principle=TOL_MP, ok_strict=r["ok"], ok=bool(other and (r["sources"] or exc <= TOL_MP)))
    QCREC.append(r); gate(r); return p, o
_bb.solve = solve
from dfnhm.backbone import analyse
from dfnhm.model import LinearTransient
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"))); I = C.setup_env("v16u8", CAL, 160)
M = C.Model(I, SD); fw = M.fw; net = fw.m.net; X = np.asarray(net.nodes); n = len(X)
cwd = os.getcwd(); import p2m_metrics as PM, perc4_radial_theory as P4; os.chdir(cwd)
Z = np.load(os.path.join(EX, "out", "scen_gk9_v28", "v16u8", f"seg_{SD}.npz")); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j); assert np.array_equal(si, Z["seg_i"])
bh = np.asarray(fw.S["bh"], bool); L = np.asarray(net.seg_len); mu, rg, p0 = fw.m.fluid.mu, fw.m.fluid.rho_g, fw.m.p0
FNm = list(fw.Z.FNAMES); zone = np.asarray(net.fr.zone)[np.asarray(net.seg_fid)]; zs = np.array([FNm[z][:2] if 0 <= z < len(FNm) else "bg" for z in zone])
bridged = ((np.log10(Z["b_K9o2"]) - np.log10(Z["b_pre"])) > 0.3) & ~bh; gopen = ((np.log10(Z["b_G2"]) - np.log10(Z["b_pre"])) > 0.01) & ~bh
zcat = np.where(bh, "bh", np.where(bridged, "bridge", zs))
STATES = {"pre": (Z["b_pre"], Z["s_pre"], 0), "post": (Z["b_GK9o2m"], Z["s_GK9o2m"], 1)}; SOURCES = ["inj1p4", "inj1p1", "inj2p4"]
WELLS = [w for w in net.wells if w.startswith(("inj", "prp"))]; TS = np.array([10.0, 100.0, 1000.0, 10000.0])
WXY = np.array([X[int(net.wells[w])] for w in WELLS]); G0 = np.floor(WXY.min(0) - 20); G1 = np.ceil(WXY.max(0) + 20); NX, NY = (G1 - G0).astype(int)
mid = 0.5 * (X[si] + X[sj])
def cell(P):
    ix = np.floor(P[:, 0] - G0[0]).astype(int); iy = np.floor(P[:, 1] - G0[1]).astype(int); ok = (ix >= 0) & (ix < NX) & (iy >= 0) & (iy < NY)
    return np.where(ok, iy * NX + ix, -1)
cs, cn = cell(mid), cell(X); nbm = ~bh
def gsum(v, c=cs, m=None):
    k = (c >= 0) if m is None else (c >= 0) & m
    return np.bincount(c[k], v[k] if np.ndim(v) else np.full(k.sum(), v), NX * NY).reshape(NY, NX)
occ = gsum(1.0, m=nbm) > 0; nodecount = gsum(1.0, c=cn)
def gmean_nodes(v):
    ok = np.isfinite(v); s = gsum(np.where(ok, v, 0.0), c=cn); k = gsum(ok.astype(float), c=cn); return np.where(k > 0, s / np.maximum(k, 1), np.nan)
# --- transient (closed edge: outer_nodes as configured for noflow) ---
grid = np.asarray(fw.grid(1.0, TS[-1], 12)); grid = np.unique(np.r_[grid, TS]); kts = [int(np.searchsorted(grid, t)) for t in TS]
arr = dict(occ=occ, bridge_cells=gsum(1.0, m=bridged) > 0, gopen_cells=gsum(1.0, m=gopen) > 0, s1_cells=gsum(1.0, m=(zcat == "S1")) > 0,
           s3_cells=gsum(1.0, m=(zcat == "S3")) > 0, bh_cells=gsum(1.0, m=bh) > 0)
res = dict(seed=SD, grid=dict(x0=float(G0[0]), y0=float(G0[1]), nx=int(NX), ny=int(NY), dx=1.0), times=TS.tolist(), sources={})
for st, (b, s, post) in STATES.items():
    lt = LinearTransient(fw.m, b=b, s=s); free = lt.free
    for src in SOURCES:
        q0, q1, dur = fw.src[src]; Q = fw.PD.FAC * (q1 if post else q0) * fw.PD.MLMIN / fw.cc.H; w = int(net.wells[src])
        x = np.zeros(len(free)); qv = np.zeros(len(free)); qv[lt.pos[w]] = Q; snaps = {}
        for k in range(1, len(grid)):
            x, _ = lt._step(grid[k] - grid[k - 1], x, qv)
            if k in kts: full = np.zeros(n); full[free] = x; snaps[k] = full
        d = res["sources"].setdefault(src, {}).setdefault(st, {}); d["Q_field"] = float(Q); d["Lp1"], d["Lp10"], d["dp_src_over_Q"] = [], [], []
        for it, k in enumerate(kts):
            dp = snaps[k]; ds = dp[w]; r = dp / Q
            for thr, key in ((0.01, "Lp1"), (0.1, "Lp10")): m = nbm & (dp[si] >= thr * ds) & (dp[sj] >= thr * ds); d[key].append(float(L[m].sum()))
            d["dp_src_over_Q"].append(float(ds / Q)); arr[f"tr_{src}_{st}_{it}"] = gmean_nodes(r).astype(np.float32)
            arr[f"trn_{src}_{st}_{it}"] = gmean_nodes(np.maximum(dp / ds, 1e-3)).astype(np.float32)
# --- steady (edge at p0, as xh_flowpaths_v1) ---
lo, hi = X.min(0), X.max(0); edge = np.where((np.abs(X - lo) < 1e-6).any(1) | (np.abs(X - hi) < 1e-6).any(1))[0]
type(net).outer_nodes = property(lambda self: edge)
_, _, _, a_to, a_seg, ptr = PM._graph(net)
def widest(wt):
    o = np.argsort(-wt, kind="stable"); par = np.arange(n); adj = [[] for _ in range(n)]
    def f(x):
        while par[x] != x: par[x] = par[par[x]]; x = par[x]
        return x
    for e in o:
        u, v = f(si[e]), f(sj[e])
        if u == v: continue
        par[u] = v; adj[si[e]].append((sj[e], e)); adj[sj[e]].append((si[e], e))
    return adj
def path_bottleneck(adj, wt, a, b):
    stck = [a]; prev = {a: (-1, -1)}
    while stck:
        x = stck.pop()
        if x == b: break
        for y, e in adj[x]:
            if y not in prev: prev[y] = (x, e); stck.append(y)
    if b not in prev: return np.nan
    es = []; x = b
    while x != a: x, e = prev[x]; es.append(e)
    es = [e for e in es if not bh[e]]
    return float(min(wt[e] for e in es)) if es else np.inf
for st, (b, s, post) in STATES.items():
    T = b ** 3 / (12 * mu); lT = np.log10(rg * T); lTc = np.where(bh, lT.max() + 5, lT); adj = widest(lTc)
    lab = components(net, T > TC); edge_labs = set(lab[edge].tolist()); res.setdefault("t_connect", TC); res.setdefault("nodes_dropped", {})
    res["nodes_dropped"][st] = int(np.sum(~np.isin(lab, list(edge_labs | {lab[int(net.wells[w])] for w in WELLS}))))
    for src in SOURCES:
        if lab[int(net.wells[src])] not in edge_labs:
            res.setdefault("isolated_sources", []).append(f"{st}:{src}"); res["sources"][src][st].update(isolated=True); continue
        A = analyse(fw.m, b, mode="radial", well=src); q = np.abs(A["field"]["q"]) / abs(A["Q"]); live = A["field"]["live"]; q[~live] = 0
        h = (np.asarray(A["field"]["p"]) - p0) / 1e4; oor = int(np.sum(np.isfinite(h) & ((h < -1e-9) | (h > 1 + 1e-9)))); h = np.where((h >= -1e-9) & (h <= 1 + 1e-9), h, np.nan)
        wv = L * q; wv[bh] = 0; W = wv / wv.sum(); oo = np.argsort(-wv); cum = np.cumsum(wv[oo]) / wv.sum(); nb = ~bh & live
        L90 = float(L[oo][:np.searchsorted(cum, 0.9) + 1].sum() / L[nb].sum()); share = {z: float(W[zcat == z].sum()) for z in ("S1", "S3", "bg", "bridge")}
        s0 = int(net.wells[src]); dn = np.hypot(*(X - X[s0]).T)
        Tq, rq, sq = P4.invasion_from(n, ptr, a_to, lTc[a_seg], a_seg, s0, dn); k25 = int(np.searchsorted(rq, 25, side="left") + 1); ib = int(np.argmin(Tq[:k25]))
        bt, lc = [], []
        for o in WELLS:
            if o == src: continue
            c = int(net.wells[o]); bt.append(path_bottleneck(adj, lTc, s0, c))
            if lab[s0] != lab[c]:
                res.setdefault("not_connected", []).append(f"{st}:{src}>{o}"); lc.append(np.nan); continue
            pp, outf = solve(net, T, np.array([s0, c]), np.array([p0 + 1e4, p0])); Cd = abs(outf[0] if np.ndim(outf) and len(outf) == 2 else outf[s0]) / 1e4
            lc.append(np.log10(Cd) if Cd > 0 else np.nan)
        hs1 = float(L[nbm & (h[si] >= 0.01) & (h[sj] >= 0.01)].sum()); hs10 = float(L[nbm & (h[si] >= 0.1) & (h[sj] >= 0.1)].sum())
        inv = np.zeros(len(si), bool); inv[np.asarray(sq[:k25])] = True; inv &= nbm
        res["sources"][src][st].update(Q=float(A["Q"]), L_flow=float(A["L_flow"]), n_frac_flow=int(A["n_frac_flow"]), d_Q=float(A["d_Q"]), L90=L90, share=share,
                                       inv_binding_logT=float(Tq[ib]), inv_binding_r=float(rq[ib]), bottleneck_med=float(np.nanmedian(np.where(np.isfinite(bt), bt, np.nan))),
                                       logC_med=float(np.nanmedian(lc)), Lh1=hs1, Lh10=hs10, n_head_out_of_range=oor, logQ_steady=float(np.log10(abs(A["Q"]) / 1e4)))
        arr[f"fd_{src}_{st}"] = gsum(L * q, m=nbm).astype(np.float32); arr[f"fb_{src}_{st}"] = gsum(1.0, m=(A["flow"] & nbm)) > 0
        arr[f"inv_{src}_{st}"] = gsum(1.0, m=inv) > 0; arr[f"hd_{src}_{st}"] = gmean_nodes(h).astype(np.float32)
res["qc"] = dict(n_steady=len(QCREC), all_ok=all(r["ok"] for r in QCREC), max_rel_residual=max(r["rel_residual"] for r in QCREC), max_rel_residual_all=max(r["rel_residual_all"] for r in QCREC), records=QCREC)
with open(FN + ".npz", "xb") as fh: np.savez(fh, **arr)
json.dump(res, open(FN + ".json", "x"), indent=1, default=float)
for src in SOURCES:
    d = res["sources"][src]; print(SD, src, {k: (dict(dQ=round(d[k]["d_Q"], 3), Lflow=round(d[k]["L_flow"]), Lh1=round(d[k]["Lh1"]), Lp1=[round(v) for v in d[k]["Lp1"]]) if not d[k].get("isolated") else "isolated") for k in ("pre", "post")}, flush=True)
print(SD, "dropped", res.get("nodes_dropped"), "not_connected", len(res.get("not_connected", [])), "isolated", res.get("isolated_sources", []), "qc all ok", res["qc"]["all_ok"], flush=True)
