"""percband (30 Dec 2026; PRE-REGISTERED, percband_prereg.md, commit ccf94d12): (P) S1 damage-zone directional percolation band,
(D) dead ends vs model apparent storativity, (B) breadth of the conductance distribution near each pair. No flow solved.
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B percband.py -> out/percband/*"""
import os, sys, json, hashlib, numpy as np, pandas as pd, networkx as nx
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.stats import spearmanr, norm
from scipy.optimize import curve_fit
for k, v in dict(P2N_BC="noflow", OVR_SITESEC="sitesec_v16", IV_T0="refit_v2").items(): os.environ[k] = v
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); sys.path[:0] = [WD, EX, os.path.dirname(EX)]
OUT = os.path.join(EX, "out", "percband"); os.makedirs(OUT, exist_ok=True)
FILES = {k: os.path.join(OUT, f) for k, f in dict(p="p_band.json", dc="d_deadend.csv", ds="d_summary.json", bc="b_breadth.csv", bs="b_summary.json").items()}
for f in FILES.values(): assert not os.path.exists(f), f
import p2n_core as C
from dfnhm import qc
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"), encoding="utf-8")); I = C.setup_env("v16u8", CAL, 160)
import concept_model_v15 as CM
CAP = {}
_bn, _bd = CM.build_network, CM.build
def _wn(fr, *a, **k): CAP["fr_gen"] = fr; return _bn(fr, *a, **k)
def _wb(*a, **k): m, info = _bd(*a, **k); CAP["pop"] = np.asarray(info["pop"]); return m, info
CM.build_network, CM.build = _wn, _wb
SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]; SEED = 20261230; TMIN = 1e-14; RAD = 10.0
FVALS = [0.25, 0.5, 0.75, 1, 1.25, 1.5, 2, 2.5, 3]; NDRAW = 10
ON = pd.read_csv(os.path.join(EX, "out", "onset_distance_v1.csv"), encoding="utf-8")
ONP = ON[(ON.campaign == "before") & np.isfinite(ON.t_field) & (ON.t_field > 0)][["source", "obs"]].drop_duplicates()
CPU = pd.read_csv(os.path.join(EX, "out", "cp_upscale_v3", "pairs.csv"), encoding="utf-8")
PERC = json.load(open(os.path.join(EX, "out", "onsetscale", "c_perc.json"), encoding="utf-8"))
def sha(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()
QC = dict(settings=qc.settings(), seeds=SEEDS, env=dict(P2N_BC="noflow", OVR_SITESEC="sitesec_v16", IV_T0="refit_v2"), radius_m=RAD, tmin=TMIN,
          inputs={p: sha(os.path.join(EX, p)) for p in ("out/onset_distance_v1.csv", "out/cp_upscale_v3/pairs.csv", "out/onsetscale/c_perc.json")},
          note="no flow solved; networks rebuilt (wrapper after setup_env); apertures from out/scen_gk9_v28; logS from stored windowed fits")

def clip(p, q, lo, hi):
    """Liang-Barsky clip of segment p->q to box [lo, hi]; returns (p', q') or None."""
    d = q - p; t0, t1 = 0.0, 1.0
    for k in range(2):
        for pk, qk in ((-d[k], p[k] - lo[k]), (d[k], hi[k] - p[k])):
            if pk == 0:
                if qk < 0: return None
            else:
                r = qk / pk
                if pk < 0: t0 = max(t0, r)
                else: t1 = min(t1, r)
    return None if t0 > t1 else (p + t0 * d, p + t1 * d)

def intersections(S):
    """S: (n, 4) segments; returns index pairs (i<j) that intersect (proper or touching)."""
    n = len(S); P1, P2 = S[:, :2], S[:, 2:]; I_, J_ = [], []
    def orient(a, b, c): return np.sign((b[..., 0] - a[..., 0]) * (c[..., 1] - a[..., 1]) - (b[..., 1] - a[..., 1]) * (c[..., 0] - a[..., 0]))
    for i in range(n - 1):
        j = np.arange(i + 1, n); a, b = P1[i], P2[i]; c, d = P1[j], P2[j]
        bb = (np.maximum(a[0], b[0]) >= np.minimum(c[:, 0], d[:, 0])) & (np.maximum(c[:, 0], d[:, 0]) >= np.minimum(a[0], b[0])) & \
             (np.maximum(a[1], b[1]) >= np.minimum(c[:, 1], d[:, 1])) & (np.maximum(c[:, 1], d[:, 1]) >= np.minimum(a[1], b[1]))
        if not bb.any(): continue
        j = j[bb]; c, d = P1[j], P2[j]
        o1 = orient(a, b, c); o2 = orient(a, b, d); o3 = orient(c, d, np.broadcast_to(a, c.shape)); o4 = orient(c, d, np.broadcast_to(b, c.shape))
        hit = (o1 * o2 <= 0) & (o3 * o4 <= 0)
        I_.extend([i] * int(hit.sum())); J_.extend(j[hit].tolist())
    return np.array(I_, int), np.array(J_, int)

NET, P_FR = {}, {}
for sd in SEEDS:
    CAP.clear(); M = C.Model(I, sd); fw = M.fw; net = fw.m.net; si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j)
    Z = np.load(os.path.join(EX, "out", "scen_gk9_v28", "v16u8", f"seg_{sd}.npz"))
    assert np.array_equal(Z["seg_i"], si) and np.array_equal(Z["seg_j"], sj), "network differs from scen_gk9_v28"
    nodes = np.asarray(net.nodes, float); wells = dict(net.wells); pop = CAP["pop"]; fr = CAP["fr_gen"]
    xy = np.asarray(fr.xy, float); zone = np.asarray(fr.zone); core = np.asarray(fr.is_fault, bool)
    bhg = np.zeros(len(xy), bool); bhg[np.asarray(net.kept)[pop == "borehole"]] = True
    fam = np.array([fw.Z.FNAMES[z][:2] if z >= 0 else "" for z in zone])
    WXY = np.array(list(nodes[list(wells.values())])); lo, hi = WXY.min(0) - 5.0, WXY.max(0) + 5.0
    segs = {}
    for F in ("S1", "S3"):
        L_ = []
        for i in np.flatnonzero((zone >= 0) & ~core & ~bhg & (fam == F)):
            c = clip(xy[i, :2], xy[i, 2:], lo, hi)
            if c is not None and np.hypot(*(c[1] - c[0])) > 1e-9: L_.append(np.r_[c[0], c[1]])
        segs[F] = np.array(L_).reshape(-1, 4)
    P_FR[sd] = segs
    rho_g, mu = float(Z["rho_g"]), float(Z["mu"])
    NET[sd] = dict(si=si, sj=sj, nodes=nodes, wells=wells, L=np.asarray(net.seg_len, float), bh=np.asarray(Z["bh"], bool),
                   b={"pre": Z["b_pre"], "GK9o2m": Z["b_GK9o2m"]}, T={k: rho_g * Z[f"b_{k}"] ** 3 / (12 * mu) for k in ("pre", "GK9o2m")},
                   R=json.load(open(os.path.join(EX, "out", "scen_gk9_v28", "v16u8", f"r{sd}.json"), encoding="utf-8")), box=(lo, hi))
    print(sd, "built", {F: len(v) for F, v in segs.items()}, flush=True)

# ---------------- P ----------------
sd0 = SEEDS[0]; nodes, wells = NET[sd0]["nodes"], NET[sd0]["wells"]
ang = [np.arctan2(*(nodes[wells[o]] - nodes[wells[s]])[::-1]) for s, o in zip(ONP.source, ONP.obs) if s in wells and o in wells]
phi = 0.5 * np.arctan2(np.sum(np.sin(2 * np.array(ang))), np.sum(np.cos(2 * np.array(ang))))
DIRS = {"inter_well": np.array([np.cos(phi), np.sin(phi)]), "perpendicular": np.array([-np.sin(phi), np.cos(phi)])}
lo, hi = NET[sd0]["box"]; corners = np.array([[lo[0], lo[1]], [lo[0], hi[1]], [hi[0], lo[1]], [hi[0], hi[1]]])
rng = np.random.default_rng(SEED); PRES = dict(prereg="percband_prereg.md (commit ccf94d12)", qc=QC, phi_deg=float(np.degrees(phi)), box=[lo.tolist(), hi.tolist()])
for F in ("S1", "S3"):
    PRES[F] = {}
    pools = []
    for k, sd in enumerate(SEEDS):
        pool = np.vstack([P_FR[SEEDS[(k + m) % len(SEEDS)]][F] for m in range(3)]); I_, J_ = intersections(pool); pools.append((pool, I_, J_))
    for dname, d in DIRS.items():
        pc = corners @ d; pmin, pmax = pc.min(), pc.max(); P = {}
        for f in FVALS:
            hits = []
            for pool, I_, J_ in pools:
                n = len(pool); proj = np.c_[pool[:, :2] @ d, pool[:, 2:] @ d]; tmin_, tmax_ = proj.min(1) <= pmin + 0.5, proj.max(1) >= pmax - 0.5
                for _ in range(NDRAW):
                    keep = rng.random(n) < f / 3.0; idx = np.flatnonzero(keep)
                    if len(idx) == 0: hits.append(0); continue
                    m = keep[I_] & keep[J_]; pos = -np.ones(n, int); pos[idx] = np.arange(len(idx))
                    A = coo_matrix((np.ones(m.sum()), (pos[I_[m]], pos[J_[m]])), shape=(len(idx), len(idx)))
                    _, lab = connected_components(A, directed=False)
                    a = set(lab[tmin_[idx]]); b = set(lab[tmax_[idx]]); hits.append(int(len(a & b) > 0))
            P[f] = float(np.mean(hits))
        fv = np.array(FVALS, float); pv = np.array([P[f] for f in FVALS])
        try:
            (f50, s), _ = curve_fit(lambda x, m, sg: norm.cdf((x - m) / sg), fv, pv, p0=[1.0, 0.3], bounds=([0.01, 0.01], [20, 10]))
            f10, f90 = f50 + s * norm.ppf(0.1), f50 + s * norm.ppf(0.9)
            rd = "BELOW BAND" if 1 < f10 else ("ABOVE BAND" if 1 > f90 else "IN BAND")
        except Exception as e:
            f50 = s = f10 = f90 = None; rd = f"fit failed: {e}"
        PRES[F][dname] = dict(P=P, P_at_1=P[1], f50=f50, s=s, f10=f10, f90=f90, reading=rd, n_draws_per_f=len(SEEDS) * NDRAW,
                              n_fractures_per_network={str(sd): int(len(P_FR[sd][F])) for sd in SEEDS})
        print(F, dname, PRES[F][dname]["P"], rd, flush=True)
json.dump(PRES, open(FILES["p"], "x", encoding="utf-8"), indent=1, default=float)

# ---------------- D and B: graph helpers ----------------
def build_graph(N, state):
    T = N["T"][state]; si, sj = N["si"], N["sj"]; G = nx.Graph(); best = {}
    for e in np.flatnonzero(T >= TMIN):
        a, b = int(si[e]), int(sj[e])
        if a == b: continue
        key = (a, b) if a < b else (b, a)
        if key not in best or T[e] > T[best[key]]: best[key] = e
    G.add_edges_from(best.keys()); return G

rows_d = []
for sd in SEEDS:
    N = NET[sd]; mid = (N["nodes"][N["si"]] + N["nodes"][N["sj"]]) / 2
    for state in ("pre", "GK9o2m"):
        G = build_graph(N, state); comp = {}
        for k, cset in enumerate(nx.connected_components(G)):
            for v in cset: comp[v] = k
        blocks = list(nx.biconnected_component_edges(G)); eblk = {}
        for k, es in enumerate(blocks):
            for a, b in es: eblk[(a, b) if a < b else (b, a)] = k
        arts = set(nx.articulation_points(G)); BT = nx.Graph(); nblk = {}
        for k, es in enumerate(blocks):
            ns = {v for e in es for v in e}
            for v in ns:
                nblk.setdefault(v, []).append(k)
                if v in arts: BT.add_edge(("b", k), ("a", v))
        if len(blocks) and BT.number_of_nodes() == 0: BT.add_nodes_from(("b", k) for k in range(len(blocks)))
        for k in range(len(blocks)): BT.add_node(("b", k))
        T = N["T"][state]; bb = N["b"][state]; vol = N["L"] * bb; ok_seg = T >= TMIN
        segkey = [((int(a), int(b)) if a < b else (int(b), int(a))) for a, b in zip(N["si"], N["sj"])]
        segblk = np.array([eblk.get(k, -1) for k in segkey]); segcomp = np.array([comp.get(int(a), -1) for a in N["si"]])
        for key, rec in N["R"]["states"][state].items():
            s_name, o_name = key.split(">")
            lS = rec.get("logS")
            if lS is None or not np.isfinite(lS) or s_name not in N["wells"] or o_name not in N["wells"]: continue
            s, t = int(N["wells"][s_name]), int(N["wells"][o_name])
            if s not in comp or t not in comp or comp[s] != comp[t]: continue
            ts = ("a", s) if s in arts else ("b", nblk[s][0]); tt = ("a", t) if t in arts else ("b", nblk[t][0])
            path = nx.shortest_path(BT, ts, tt); bbk = {n[1] for n in path if n[0] == "b"}
            near = (np.hypot(*(mid - N["nodes"][s]).T) <= RAD) | (np.hypot(*(mid - N["nodes"][t]).T) <= RAD)
            sel = near & ok_seg & (segcomp == comp[s])
            if not sel.any(): continue
            dead = sel & ~np.isin(segblk, list(bbk))
            rows_d.append(dict(seed=sd, state=state, pair=key, logS=float(lS), DE=float(vol[dead].sum() / vol[sel].sum()), n_seg=int(sel.sum())))
        print(sd, state, "dead ends done", flush=True)
D = pd.DataFrame(rows_d); D.to_csv(FILES["dc"], index=False, encoding="utf-8")

def strat_test(df, x, y, sign, nperm=10000, seed=SEED):
    g = [h for _, h in df.groupby("seed") if len(h) >= 6]
    def stat(gs): return float(np.mean([spearmanr(h[x], h[y])[0] for h in gs]))
    obs = stat(g); rng = np.random.default_rng(seed); cnt = 0
    for _ in range(nperm):
        gp = [h.assign(**{y: rng.permutation(h[y].values)}) for h in g]
        cnt += (stat(gp) >= obs) if sign > 0 else (stat(gp) <= obs)
    return obs, (cnt + 1) / (nperm + 1), len(g), int(sum(len(h) for h in g))
DS = dict(prereg="percband_prereg.md (commit ccf94d12)", qc=QC)
for lab, st in (("D1_pre", "pre"), ("D2_post", "GK9o2m")):
    r, p, ng, n = strat_test(D[D.state == st], "DE", "logS", +1)
    DS[lab] = dict(stat=r, p=p, n_networks=ng, n_pairs=n, reading="SUPPORTED" if (p < 0.05 and r > 0) else "NOT SUPPORTED",
                   median_DE=float(D[D.state == st].DE.median()))
W = D.pivot_table(index=["seed", "pair"], columns="state", values=["DE", "logS"]).dropna().reset_index()
W.columns = ["seed", "pair", "DE_post", "DE_pre", "logS_post", "logS_pre"]
W["dDE"] = W.DE_post - W.DE_pre; W["dlogS"] = W.logS_post - W.logS_pre
r, p, ng, n = strat_test(W, "dDE", "dlogS", +1)
DS["D3_change"] = dict(stat=r, p=p, n_networks=ng, n_pairs=n, reading="SUPPORTED" if (p < 0.05 and r > 0) else "NOT SUPPORTED",
                       share_DE_fell=float((W.dDE < 0).mean()), median_dDE=float(W.dDE.median()), median_dlogS=float(W.dlogS.median()))
json.dump(DS, open(FILES["ds"], "x", encoding="utf-8"), indent=1, default=float); print(json.dumps({k: v for k, v in DS.items() if k != "qc"}, indent=1, default=float))

# ---------------- B ----------------
rows_b = []
GP = {}
for sd in SEEDS:
    N = NET[sd]; G = build_graph(N, "pre"); comp = {}
    for k, cset in enumerate(nx.connected_components(G)):
        for v in cset: comp[v] = k
    mid = (N["nodes"][N["si"]] + N["nodes"][N["sj"]]) / 2; T = N["T"]["pre"]; segcomp = np.array([comp.get(int(a), -1) for a in N["si"]])
    x = PERC["per_network"][str(sd)]["background"] / 5.6; Rstar = (1 + 1.3 / (1 - 1 / x)) if x > 1 else None
    for r_ in CPU[(CPU.seed == sd) & (CPU.pre_P_connected == True)].itertuples():
        s, t = int(N["wells"][r_.source]), int(N["wells"][r_.target])
        near = (np.hypot(*(mid - N["nodes"][s]).T) <= RAD) | (np.hypot(*(mid - N["nodes"][t]).T) <= RAD)
        sel = near & (T >= TMIN) & (segcomp == comp.get(s, -2))
        lt = np.log10(T[sel]); Tc = 10 ** r_.pre_P_logTc; rr = 1 / T[sel]
        R = float(rr.max() / np.mean(1 / T[sel][T[sel] >= Tc])) if (T[sel] >= Tc).any() else np.nan
        rows_b.append(dict(seed=sd, hs=r_.hs, source=r_.source, target=r_.target, sigma_logT=float(lt.std()), n_seg=int(sel.sum()), log10_R=float(np.log10(R)),
                           x=x, Rstar=Rstar, meets=(bool(R > Rstar) if Rstar is not None else None), logTc=float(r_.pre_P_logTc), logCeff=float(r_.pre_logCeff)))
B = pd.DataFrame(rows_b); bfit, afit = np.polyfit(B.logTc, B.logCeff, 1); B["abs_res"] = np.abs(B.logCeff - (afit + bfit * B.logTc))
B.to_csv(FILES["bc"], index=False, encoding="utf-8")
rho = spearmanr(B.sigma_logT, B.abs_res)[0]; rngb = np.random.default_rng(SEED)
pb = (1 + sum(spearmanr(B.sigma_logT, rngb.permutation(B.abs_res.values))[0] <= rho for _ in range(10000))) / 10001
mt = B.meets.dropna()
BS = dict(prereg="percband_prereg.md (commit ccf94d12)", qc=QC, n_pairs=int(len(B)), B1_share_meeting=float(mt.mean()) if len(mt) else None,
          B1_n_defined=int(len(mt)), B1_n_undefined=int(B.meets.isna().sum()), B2=dict(rho=float(rho), p=float(pb), reading="SUPPORTED" if (pb < 0.05 and rho < 0) else "NOT SUPPORTED"),
          fit_slope=float(bfit), fit_intercept=float(afit), median_sigma_logT=float(B.sigma_logT.median()), median_log10_R=float(B.log10_R.median()))
json.dump(BS, open(FILES["bs"], "x", encoding="utf-8"), indent=1, default=float); print(json.dumps({k: v for k, v in BS.items() if k != "qc"}, indent=1, default=float))
