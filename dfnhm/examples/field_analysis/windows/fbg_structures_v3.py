"""fbg_structures_v3 (31 Dec 2026, DESCRIPTIVE; rules fbg_structures_prereg.md + amend1 + amend2) = v2 with steady_refined_v3 (extended-precision refinement), so B4 covers 247.
v2 docstring: fbg_structures_v2 = v1 with B4 only for networks whose steady solves pass the gate.
v1 docstring: fbg_structures_v1: mapped structures (Bernard's
GTS viewer) and v16u9 model structures near the FBG sensors nearest PRP1-2 and PRP2-2.
usage (from dfnhm/examples/field_analysis/windows): VIEWER=<path to gts_boreholes_2_dfn_v15_r27.html> python3 -I -B fbg_structures_v1.py
-> out/fbg_structures_v1/A_logged.csv, A_faults.csv, B_offplane.csv, B_paths.csv, B_hs5.csv, summary.json"""
import os, sys, json, base64, hashlib, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.dirname(os.path.dirname(EX))
OUT = os.path.join(EX, "out", "fbg_structures_v3"); os.makedirs(OUT, exist_ok=True); assert not os.path.exists(os.path.join(OUT, "summary.json"))
GEO = os.path.join(ROOT, "isc_in", "src", "data")
# ---------------- A. viewer geology ----------------
vp = os.environ["VIEWER"]; vsha = hashlib.sha256(open(vp, "rb").read()).hexdigest()[:12]; assert vsha == "dd127f3bf855", vsha
s = open(vp, encoding="utf-8").read(); i = s.find("Plotly.newPlot("); j = s.find("[", i); data, _ = json.JSONDecoder().raw_decode(s[j:])
def arr(v):
    if isinstance(v, dict):
        a = np.frombuffer(base64.b64decode(v["bdata"]), dtype=v["dtype"]).astype(float)
        return a.reshape([int(q) for q in v["shape"].split(",")]) if "shape" in v else a
    return np.asarray([np.nan if q is None else q for q in v], float)
SURF = {t["name"].split()[0]: np.stack([arr(t["x"]), arr(t["y"]), arr(t["z"])], -1) for t in data if t.get("type") == "surface" and t.get("name", "").endswith("fault zone")}
assert sorted(SURF) == ["S1.0", "S1.1", "S1.2", "S1.3", "S3.1", "S3.2"], sorted(SURF)
LOG = []
for t in data:
    if t.get("type") == "scatter3d" and t.get("mode") == "markers" and t.get("customdata") is not None and isinstance(t["customdata"][0][0], str) and t["customdata"][0][0][:3] in ("FBS", "INJ", "PRP", "GEO", "SBH"):
        for c in t["customdata"]: LOG.append(dict(type=t["name"], borehole=c[0], depth_m=float(c[1]), dipdir=float(c[2]), dip=float(c[3]), aperture_mm=float(c[4])))
LOG = pd.DataFrame(LOG)
P = pd.read_csv(os.path.join(EX, "out", "hs_fbg_v2", "sensor_positions.csv"), encoding="utf-8"); N = pd.read_csv(os.path.join(EX, "out", "hs_fbg_v2", "nearest.csv"), encoding="utf-8")
M = pd.read_csv(os.path.join(GEO, "interval_midpoints.csv"), index_col=0, encoding="utf-8")
SENS = [(r.interval, int(r.fbs), int(r.sensor), float(r.depth_m), np.array([r.x, r.y, r.z])) for r in N.itertuples()]
rowsA = []
for iv, k, sn, d, _ in SENS:
    q = LOG[(LOG.borehole == f"FBS{k}") & (LOG.depth_m.between(d - 1.5, d + 1.5))].sort_values("depth_m")
    for r in q.itertuples(): rowsA.append(dict(interval=iv, fbs=k, sensor=sn, sensor_depth_m=d, type=r.type, depth_m=r.depth_m, dipdir=r.dipdir, dip=r.dip, aperture_mm=r.aperture_mm, d_along_m=round(r.depth_m - d, 2)))
A1 = pd.DataFrame(rowsA); A1.to_csv(os.path.join(OUT, "A_logged.csv"), index=False, encoding="utf-8")
between = {}
for iv in ("prp1p2", "prp2p2"):
    ds = sorted(d for v, k, sn, d, _ in SENS if v == iv); fb = [k for v, k, *_ in SENS if v == iv][0]
    q = LOG[(LOG.borehole == f"FBS{fb}") & LOG.depth_m.between(ds[0], ds[-1])].sort_values("depth_m")
    between[iv] = dict(borehole=f"FBS{fb}", sensor_depths=ds, structures=[f"{r.type} @ {r.depth_m:.2f} m ({r.dipdir:.0f}/{r.dip:.0f})" for r in q.itertuples()])
def tri(G):
    a, b = G.shape[:2]; T = []
    for u in range(a - 1):
        for v in range(b - 1):
            p00, p01, p10, p11 = G[u, v], G[u, v + 1], G[u + 1, v], G[u + 1, v + 1]
            for t in ((p00, p10, p11), (p00, p11, p01)):
                if np.all(np.isfinite(t)): T.append(t)
    return np.array(T)
def pt_tri(p, T):   # exact closest points on triangles (Ericson), vectorised over triangles
    a, b, c = T[:, 0], T[:, 1], T[:, 2]; ab, ac, ap = b - a, c - a, p - a
    d1, d2 = (ab * ap).sum(1), (ac * ap).sum(1); bp = p - b; d3, d4 = (ab * bp).sum(1), (ac * bp).sum(1); cp = p - c; d5, d6 = (ab * cp).sum(1), (ac * cp).sum(1)
    va, vb, vc = d3 * d6 - d5 * d4, d5 * d2 - d1 * d6, d1 * d4 - d3 * d2
    den = va + vb + vc; den = np.where(den == 0, 1e-30, den); v_, w_ = vb / den, vc / den; X = a + ab * v_[:, None] + ac * w_[:, None]
    m = (d1 <= 0) & (d2 <= 0); X[m] = a[m]
    m = (d3 >= 0) & (d4 <= d3); X[m] = b[m]
    m = (d6 >= 0) & (d5 <= d6); X[m] = c[m]
    m = (vc <= 0) & (d1 >= 0) & (d3 <= 0); t_ = d1 / np.where(d1 - d3 == 0, 1e-30, d1 - d3); X[m] = (a + ab * t_[:, None])[m]
    m = (vb <= 0) & (d2 >= 0) & (d6 <= 0); t_ = d2 / np.where(d2 - d6 == 0, 1e-30, d2 - d6); X[m] = (a + ac * t_[:, None])[m]
    m = (va <= 0) & ((d4 - d3) >= 0) & ((d5 - d6) >= 0); t_ = (d4 - d3) / np.where((d4 - d3) + (d5 - d6) == 0, 1e-30, (d4 - d3) + (d5 - d6)); X[m] = (b + (c - b) * t_[:, None])[m]
    dd = np.linalg.norm(X - p, axis=1); k = int(np.argmin(dd)); nrm = np.cross(ab[k], ac[k]); nrm /= np.linalg.norm(nrm)
    if nrm[2] < 0: nrm = -nrm   # normal pointing up: side +1 = hanging wall (above)
    return float(dd[k]), int(np.sign(np.dot(p - X[k], nrm)) or 1)
TRI = {n: tri(G) for n, G in SURF.items()}
PTS = [(f"{iv}:FBS{k}@{d:.2f}", p) for iv, k, sn, d, p in SENS] + [(n, M.loc[n, ["x", "y", "z"]].values.astype(float)) for n in ("prp1p2", "prp2p2", "inj1p3")]
rowsF = []
for nm, p in PTS:
    for fz, T in TRI.items():
        d, sd = pt_tri(p, T); rowsF.append(dict(point=nm, fault=fz, dist_m=round(d, 2), side=sd))
AF = pd.DataFrame(rowsF); AF.to_csv(os.path.join(OUT, "A_faults.csv"), index=False, encoding="utf-8")
sep = {}
for iv in ("prp1p2", "prp2p2"):
    names = [nm for nm, _ in PTS if nm.startswith(iv + ":")]; sep[iv] = {}
    for fz in TRI:
        q = AF[(AF.fault == fz) & AF.point.isin(names)]
        if q.side.nunique() > 1 and (q.dist_m <= 5).all(): sep[iv][fz] = q[["point", "dist_m", "side"]].to_dict("records")
# ---------------- B. model ----------------
for k, v in dict(P2N_BC="noflow", IV_T0="refit_v2", OVR_SITESEC="sitesec_v17", LINK_FILE=os.path.join(EX, "out", "link_inj2p4_v1.json")).items(): os.environ[k] = v
sys.path[:0] = [WD, EX, os.path.dirname(EX), os.path.join(EX, "field_analysis")]
import p2n_core as C, steady_refined_v3 as SR
from dfnhm import qc as QC
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"), encoding="utf-8")); I = C.setup_env("v16u8", CAL, 160)
SG = json.load(open(os.path.join(ROOT, "dfnhm", "field", "site_geom.json"), encoding="utf-8")); c0 = np.array(SG["c0"]); Vt = np.array(SG["Vt"])
IC = pd.read_csv(os.path.join(ROOT, "data", "ISC_interval_coordinates.csv"), encoding="utf-8") if os.path.exists(os.path.join(ROOT, "data", "ISC_interval_coordinates.csv")) else None
SQ = os.path.join(EX, "out", "scen_gk9_v29_seq", "v16u8"); STATES = ["after_HS4", "after_HS5", "after_HS1"]
def seg_dist(p, A_, B_):
    ab = B_ - A_; t = np.clip(((p - A_) * ab).sum(1) / np.maximum((ab * ab).sum(1), 1e-30), 0, 1); return np.linalg.norm(A_ + ab * t[:, None] - p, axis=1)
def crosses(A_, B_, c, d):
    o = lambda a, b, e: np.sign((b[..., 0] - a[..., 0]) * (e[..., 1] - a[..., 1]) - (b[..., 1] - a[..., 1]) * (e[..., 0] - a[..., 0]))
    return bool(np.any((o(A_, B_, c) != o(A_, B_, d)) & (o(np.broadcast_to(c, A_.shape), np.broadcast_to(d, A_.shape), A_) != o(np.broadcast_to(c, A_.shape), np.broadcast_to(d, A_.shape), B_))))
rowsO, rowsP, rowsH, qcs, proj, failed = [], [], [], [], {}, []
for sd in (27, 199, 218, 247):
    Mo = C.Model(I, sd); fw = Mo.fw; net = fw.m.net; X = np.asarray(net.nodes); n = len(X); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j)
    lo, hi = X.min(0), X.max(0); edge = np.where((np.abs(X - lo) < 1e-6).any(1) | (np.abs(X - hi) < 1e-6).any(1))[0]; type(net).outer_nodes = property(lambda self: edge)
    Zs = np.load(os.path.join(SQ, f"seg_{sd}.npz")); assert np.array_equal(Zs["seg_i"], si); bh = np.asarray(Zs["bh"], bool); mu = fw.m.fluid.mu
    SHIFT = np.asarray(fw.Z.SHIFT, float); FN = list(fw.Z.FNAMES)
    prj = lambda Q: np.c_[(np.atleast_2d(Q) - c0) @ Vt[1], -(np.atleast_2d(Q) - c0) @ Vt[0]] + SHIFT
    off = lambda Q: float((np.asarray(Q) - c0) @ Vt[2])
    # projection check on the interval wells (model node vs projected midpoint)
    mm = {w: float(np.linalg.norm(X[int(net.wells[w])] - prj(M.loc[w, ["x", "y", "z"]].values.astype(float))[0])) for w in net.wells if w in M.index}
    proj[sd] = dict(max_mismatch_m=max(mm.values()), per_well=mm); assert max(mm.values()) < 0.5, (sd, mm)
    fid = np.asarray(net.seg_fid); zone = np.asarray(net.fr.zone); isf = np.asarray(net.fr.is_fault, bool)
    zname = lambda e: (FN[int(zone[fid[e]])] if isf[fid[e]] and 0 <= int(zone[fid[e]]) < len(FN) else f"fracture {int(fid[e])}")
    A_, B_ = X[si], X[sj]; sp = {nm: prj(p)[0] for (iv, k, sn, d, p), nm in zip(SENS, [f"{iv}:FBS{k}@{d:.2f}" for iv, k, sn, d, p in SENS])}
    if sd == 27:
        for (iv, k, sn, d, p) in SENS: rowsO.append(dict(point=f"{iv}:FBS{k}@{d:.2f}", offplane_m=round(off(p), 2), flag="off-plane" if abs(off(p)) > 3 else ""))
        for w in ("prp1p2", "prp2p2", "inj1p3"): rowsO.append(dict(point=w, offplane_m=round(off(M.loc[w, ["x", "y", "z"]].values.astype(float)), 2), flag=""))
    s0 = int(net.wells["inj1p3"])
    def widest(w):
        o = np.lexsort((np.arange(len(w)), -np.round(w, 9))); par = np.arange(n); adj = [[] for _ in range(n)]
        def f(x):
            while par[x] != x: par[x] = par[par[x]]; x = par[x]
            return x
        for e in o:
            u, v = f(si[e]), f(sj[e])
            if u == v: continue
            par[u] = v; adj[si[e]].append((sj[e], e)); adj[sj[e]].append((si[e], e))
        return adj
    def path(adj, a, b):
        prev = {a: (-1, -1)}; st = [a]
        while st:
            x = st.pop()
            for y, e in adj[x]:
                if y not in prev: prev[y] = (x, e); st.append(y)
        if b not in prev: return []
        es = []; x = b
        while x != a: x, e = prev[x]; es.append(e)
        return [e for e in es if not bh[e]]
    for stt in STATES:
        b = Zs[f"b_{stt}"]; T = b ** 3 / (12 * mu); lT = np.log10(fw.m.fluid.rho_g * T); lTc = np.where(bh, lT.max() + 5, lT); adj = widest(lTc)
        for iv in ("prp1p2", "prp2p2"):
            es = np.array(path(adj, s0, int(net.wells[iv])), int); grp = [(nm, p) for nm, p in sp.items() if nm.startswith(iv + ":")]
            ds = sorted(grp, key=lambda x: float(x[0].split("@")[1])); c_, d_ = ds[0][1], ds[-1][1]
            cr = crosses(A_[es], B_[es], c_, d_) if len(es) else False
            for nm, p in grp:
                dd = seg_dist(p, A_[es], B_[es]) if len(es) else np.array([np.inf]); near = es[dd <= 3] if len(es) else []
                rowsP.append(dict(seed=sd, state=stt, receiver=iv, sensor=nm, path_len_segs=len(es), dist_to_path_m=round(float(dd.min()), 2),
                                  path_crosses_sensor_span=cr, zones_within_3m=";".join(sorted({zname(e) for e in near})), bottleneck_logT=round(float(lT[es].min()), 2) if len(es) else np.nan))
    b4, b5 = Zs["b_after_HS4"], Zs["b_after_HS5"]; opened = np.flatnonzero((b5 > 1.01 * b4) & ~bh); br = np.flatnonzero(np.asarray(Zs["newbr_HS5"], bool))
    share, recs = {}, []
    for stt in ("after_HS4", "after_HS5"):
        T = Zs[f"b_{stt}"] ** 3 / (12 * mu); p_, q_, Q_, live_, c_ = SR.radial(net, T, s0, edge); recs.append(dict(seed=sd, state=stt, **c_))
        q = np.abs(q_) / abs(Q_) if Q_ != 0 else np.zeros(len(si)); q[~live_] = 0; q[bh] = 0; share[stt] = q
    use_b4 = all(r["ok"] for r in recs)
    if use_b4: qcs.extend(recs)
    else: failed.extend(recs)
    for nm, p in sp.items():
        dall = seg_dist(p, A_, B_); w2 = dall <= 2
        rowsH.append(dict(seed=sd, sensor=nm, dist_opened_HS5_m=round(float(seg_dist(p, A_[opened], B_[opened]).min()), 2) if len(opened) else np.nan, n_opened=len(opened),
                          dist_bridge_HS5_m=round(float(seg_dist(p, A_[br], B_[br]).min()), 2) if len(br) else np.nan, n_bridge=len(br),
                          share2m_after_HS4=float(share["after_HS4"][w2].sum()) if use_b4 else np.nan, share2m_after_HS5=float(share["after_HS5"][w2].sum()) if use_b4 else np.nan, b4_qc="pass" if use_b4 else "failed, excluded"))
gate = QC.gate(*qcs)
pd.DataFrame(rowsO).to_csv(os.path.join(OUT, "B_offplane.csv"), index=False, encoding="utf-8")
BP = pd.DataFrame(rowsP); BP.to_csv(os.path.join(OUT, "B_paths.csv"), index=False, encoding="utf-8")
BH = pd.DataFrame(rowsH); BH.to_csv(os.path.join(OUT, "B_hs5.csv"), index=False, encoding="utf-8")
print("A1 between sensors:", json.dumps(between, indent=1)); print(A1.to_string(index=False)); print("A2 separating fault zones:", json.dumps(sep, indent=1))
print(AF.pivot(index="point", columns="fault", values="dist_m").to_string())
print(pd.DataFrame(rowsO).to_string(index=False)); print(BP.to_string(index=False)); print(BH.round(4).to_string(index=False))
json.dump(dict(kind="DESCRIPTIVE", rules="fbg_structures_prereg.md + fbg_structures_amend1.md + fbg_structures_amend2.md", viewer_sha256_12=vsha, between=between, separating=sep, projection_check=proj,
               qc=dict(settings=QC.settings(), steady=gate, records=qcs, failed_excluded=failed)), open(os.path.join(OUT, "summary.json"), "w", encoding="utf-8"), indent=1, default=str)
