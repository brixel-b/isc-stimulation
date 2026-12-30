"""zoneperc_v2 (30 Dec 2026, 03:25; DESCRIPTIVE; Changed: spanning criterion. The independent audit of 30 Dec found that the percband/
zoneperc_v1 criterion (reach within 0.5 m of the extreme corner projection along an oblique direction) can hardly be met, so P = 0 is
uninformative. v2 tests spanning between opposite faces of the axis-aligned well box (x faces and y faces, 0.5 m tolerance), with the same
pools, density factors, draws and stretch factors. Zone part (Z) is unchanged and not re-reported here.
--- original v1 header follows ---
zoneperc_v1 (30 Dec 2026; DESCRIPTIVE, decided after the percband results; agreed with Bernard 03:03-03:04): why are the denser
damage zones far below the percolation threshold? No flow solved.
(Z) per population, per network: number, mean length, P21 = sum(l)/A and percolation parameter p = sum(l^2)/A.
    background: A = domain (as onsetscale_c C3); damage S1/S3: fractures with centre within 3 beta of the core, A = core length x 6 beta
    (as onsetscale_c C3; gate: must reproduce out/onsetscale/c_perc.json) and, as a sensitivity, within 1 m, A = core length x 2 m.
(L) damage-only spanning of the well box (percband part P procedure: same box, directions, pools of 3 networks, density factors f,
    10 draws, seed 20261230) with every damage fracture stretched about its centre by a factor lam = 1, 2, 4 (number unchanged).
    lam = 1 must reproduce out/percband/p_band.json (gate). Also S1 and S3 damage together (seed 20261231).
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B zoneperc_v2.py -> out/zoneperc_v2/*"""
import os, sys, json, hashlib, numpy as np, pandas as pd
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree
for k, v in dict(P2N_BC="noflow", OVR_SITESEC="sitesec_v16", IV_T0="refit_v2").items(): os.environ[k] = v
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); sys.path[:0] = [WD, EX, os.path.dirname(EX)]
OUT = os.path.join(EX, "out", "zoneperc_v2"); os.makedirs(OUT, exist_ok=True)
F_Z, F_L, F_S = (os.path.join(OUT, f) for f in ("zones.csv", "spanning.csv", "summary.json"))
for f in (F_Z, F_L, F_S): assert not os.path.exists(f), f
import p2n_core as C
from dfnhm import qc
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"), encoding="utf-8")); I = C.setup_env("v16u8", CAL, 160)
import concept_model_v15 as CM          # wrappers installed after setup_env (onsetscale fix 1)
CAP = {}; _bn, _bd = CM.build_network, CM.build
def _wn(fr, *a, **k): CAP["fr_gen"] = fr; return _bn(fr, *a, **k)
def _wb(*a, **k): m, info = _bd(*a, **k); CAP["pop"] = np.asarray(info["pop"]); return m, info
CM.build_network, CM.build = _wn, _wb
SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]; BETA = dict(S1=0.64, S3=1.02); SEED = 20261230
FVALS = [0.25, 0.5, 0.75, 1, 1.25, 1.5, 2, 2.5, 3]; NDRAW = 10; LAMS = [1, 2, 4]
ON = pd.read_csv(os.path.join(EX, "out", "onset_distance_v1.csv"), encoding="utf-8")
ONP = ON[(ON.campaign == "before") & np.isfinite(ON.t_field) & (ON.t_field > 0)][["source", "obs"]].drop_duplicates()
PERC = json.load(open(os.path.join(EX, "out", "onsetscale", "c_perc.json"), encoding="utf-8"))
PB = json.load(open(os.path.join(EX, "out", "percband", "p_band.json"), encoding="utf-8"))

def clip(p, q, lo, hi):   # as percband.py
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

def intersections(S):     # as percband.py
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

zrows, RAW, BOX = [], {}, None
for sd in SEEDS:
    CAP.clear(); M = C.Model(I, sd); fw = M.fw; net = fw.m.net
    Z = np.load(os.path.join(EX, "out", "scen_gk9_v28", "v16u8", f"seg_{sd}.npz"))
    assert np.array_equal(Z["seg_i"], np.asarray(net.seg_i)) and np.array_equal(Z["seg_j"], np.asarray(net.seg_j)), "network differs from scen_gk9_v28"
    fr = CAP["fr_gen"]; pop = CAP["pop"]; xy = np.asarray(fr.xy, float); L = float(fw.Z.L); zone = np.asarray(fr.zone); core = np.asarray(fr.is_fault, bool)
    a, b = xy[:, :2], xy[:, 2:]; lg = np.hypot(*(b - a).T); cen = (a + b) / 2
    def clipped_len(i, n=200):   # as onsetscale_c C3
        t = np.linspace(0, 1, n); P = a[i] + t[:, None] * (b[i] - a[i]); ins = (P[:, 0] >= 0) & (P[:, 0] <= L) & (P[:, 1] >= 0) & (P[:, 1] <= L)
        return lg[i] * ins.mean()
    lc = np.array([clipped_len(i) for i in range(len(xy))])
    fam = np.array([fw.Z.FNAMES[z][:2] if z >= 0 else "" for z in zone])
    bhg = np.zeros(len(xy), bool); bhg[np.asarray(net.kept)[pop == "borehole"]] = True
    nb = (zone < 0) & ~core & ~bhg
    zrows.append(dict(seed=sd, zone="background", strip="domain", n=int(nb.sum()), area=L ** 2, mean_len=float(lc[nb].mean()),
                      P21=float(lc[nb].sum() / L ** 2), p=float(np.sum(lc[nb] ** 2) / L ** 2)))
    nodes = np.asarray(net.nodes, float); wells = dict(net.wells); WXY = nodes[list(wells.values())]; lo, hi = WXY.min(0) - 5.0, WXY.max(0) + 5.0
    if BOX is None: BOX = (lo, hi)
    RAW[sd] = {}
    for F in ("S1", "S3"):
        cm = core & (fam == F); cl = float(lc[cm].sum())
        pts = np.concatenate([a[i] + np.linspace(0, 1, 400)[:, None] * (b[i] - a[i]) for i in np.flatnonzero(cm)]); d = cKDTree(pts).query(cen)[0]
        dz = (zone >= 0) & ~core & (fam == F)
        for strip, w in (("3beta", 3 * BETA[F]), ("1m", 1.0)):
            m = dz & (d <= w); A = cl * 2 * w
            zrows.append(dict(seed=sd, zone=f"damage_{F}", strip=strip, n=int(m.sum()), area=A, mean_len=float(lc[m].mean()),
                              P21=float(lc[m].sum() / A), p=float(np.sum(lc[m] ** 2) / A)))
        RAW[sd][F] = np.c_[a[dz & ~bhg], b[dz & ~bhg]]   # percband: (zone >= 0) & ~core & ~bhg & fam == F
    print(sd, "zones done", flush=True)
ZD = pd.DataFrame(zrows); ZD.to_csv(F_Z, index=False, encoding="utf-8")
gate_z = all(abs(float(ZD[(ZD.seed == sd) & (ZD.zone == "background")].p.iloc[0]) - PERC["per_network"][str(sd)]["background"]) < 1e-9 and
             all(abs(float(ZD[(ZD.seed == sd) & (ZD.zone == f"damage_{F}") & (ZD.strip == "3beta")].p.iloc[0]) - PERC["per_network"][str(sd)][f"damage_{F}"]) < 1e-9 for F in ("S1", "S3"))
             for sd in SEEDS)

# ---------------- L: spanning with stretched damage fractures ----------------
nodes, wells = None, None
CAP.clear(); M = C.Model(I, SEEDS[0]); net = M.fw.m.net; nodes = np.asarray(net.nodes, float); wells = dict(net.wells)
ang = [np.arctan2(*(nodes[wells[o]] - nodes[wells[s]])[::-1]) for s, o in zip(ONP.source, ONP.obs) if s in wells and o in wells]
phi = 0.5 * np.arctan2(np.sum(np.sin(2 * np.array(ang))), np.sum(np.cos(2 * np.array(ang))))
assert abs(np.degrees(phi) - PB["phi_deg"]) < 1e-9 and np.allclose(BOX[0], PB["box"][0]) and np.allclose(BOX[1], PB["box"][1])
DIRS = {"x_faces": np.array([1.0, 0.0]), "y_faces": np.array([0.0, 1.0])}
lo, hi = BOX; corners = np.array([[lo[0], lo[1]], [lo[0], hi[1]], [hi[0], lo[1]], [hi[0], hi[1]]])
def boxsegs(raw, lam):
    c = (raw[:, :2] + raw[:, 2:]) / 2; h = (raw[:, 2:] - raw[:, :2]) / 2; p, q = c - lam * h, c + lam * h; out = []
    for i in range(len(raw)):
        r = clip(p[i], q[i], lo, hi)
        if r is not None and np.hypot(*(r[1] - r[0])) > 1e-9: out.append(np.r_[r[0], r[1]])
    return np.array(out).reshape(-1, 4)
lrows = []
def run(groups, lam, rng):
    for gname, fams in groups:
        pools = []
        for k, sd in enumerate(SEEDS):
            pool = np.vstack([boxsegs(np.vstack([RAW[SEEDS[(k + m) % len(SEEDS)]][F] for F in fams]), lam) for m in range(3)])
            I_, J_ = intersections(pool); pools.append((pool, I_, J_))
        for dname, d in DIRS.items():
            pc = corners @ d; pmin, pmax = pc.min(), pc.max()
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
                        hits.append(int(len(set(lab[tmin_[idx]]) & set(lab[tmax_[idx]])) > 0))
                lrows.append(dict(group=gname, lam=lam, direction=dname, f=f, P=float(np.mean(hits)), n_draws=len(hits),
                                  mean_pool_size=float(np.mean([len(pp[0]) for pp in pools]))))
        print(gname, "lam", lam, "done", flush=True)
for lam in LAMS:
    run([("S1", ("S1",)), ("S3", ("S3",))], lam, np.random.default_rng(SEED))
    run([("S1+S3", ("S1", "S3"))], lam, np.random.default_rng(SEED + 1))
LD = pd.DataFrame(lrows); LD.to_csv(F_L, index=False, encoding="utf-8")
gate_l = None   # v2 changes the criterion: no reproduction gate against percband
med = ZD.groupby(["zone", "strip"])[["n", "mean_len", "P21", "p"]].median().reset_index()
S = dict(kind="DESCRIPTIVE (decided after the percband results and the 30 Dec audit)", gate_zones_reproduce_c_perc=bool(gate_z), gate_lam1_reproduces_percband="n/a (criterion changed)",
         p_c_isotropic_2d=5.6, zones_median=med.to_dict(orient="records"),
         spanning_P_at_f1={f"{r.group}|lam{r.lam}|{r.direction}": float(r.P) for r in LD[LD.f == 1].itertuples()},
         spanning_P_max_over_f={f"{g}|lam{l}|{dn}": float(x.P.max()) for (g, l, dn), x in LD.groupby(["group", "lam", "direction"])},
         qc=dict(settings=qc.settings(), seeds=SEEDS, beta=BETA, seed=SEED, fvals=FVALS, ndraw=NDRAW, lams=LAMS, box=[lo.tolist(), hi.tolist()], phi_deg=float(np.degrees(phi)),
                 inputs={p: hashlib.sha256(open(os.path.join(EX, p), "rb").read()).hexdigest() for p in ("out/onset_distance_v1.csv", "out/onsetscale/c_perc.json", "out/percband/p_band.json")},
                 note="no flow solved; networks rebuilt (wrappers after setup_env, seg_i/seg_j checked); stretching keeps fracture count and centre"))
json.dump(S, open(F_S, "x", encoding="utf-8"), indent=1, default=float)
print(json.dumps({k: v for k, v in S.items() if k != "qc"}, indent=1, default=float))
