"""steady247_diag_v1 (31 Dec 2026, DESCRIPTIVE; rules steady247_prereg.md, committed before running): why the HS5-source radial steady
solve of network 247 (state after_HS4) fails the 1e-6 Q imbalance gate, and whether extended-precision refinement fixes it.
usage: python3 -I -B steady247_diag_v1.py -> out/steady247_diag_v1/summary.json"""
import os, sys, json, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); OUT = os.path.join(EX, "out", "steady247_diag_v1")
os.makedirs(OUT, exist_ok=True); assert not os.path.exists(os.path.join(OUT, "summary.json"))
for k, v in dict(P2N_BC="noflow", IV_T0="refit_v2", OVR_SITESEC="sitesec_v17", LINK_FILE=os.path.join(EX, "out", "link_inj2p4_v1.json")).items(): os.environ[k] = v
sys.path[:0] = [WD, EX, os.path.dirname(EX), os.path.join(EX, "field_analysis")]
import p2n_core as C, steady_refined_v2 as SR
from scipy.sparse.linalg import splu
from scipy.sparse import diags
from dfnhm.flow import laplacian, components, segment_flux
from dfnhm import qc as QC
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"), encoding="utf-8")); I = C.setup_env("v16u8", CAL, 160)
sd = 247; M = C.Model(I, sd); fw = M.fw; net = fw.m.net; X = np.asarray(net.nodes); n = len(X); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j)
lo, hi = X.min(0), X.max(0); edge = np.where((np.abs(X - lo) < 1e-6).any(1) | (np.abs(X - hi) < 1e-6).any(1))[0]
Zs = np.load(os.path.join(EX, "out", "scen_gk9_v29_seq", "v16u8", f"seg_{sd}.npz")); assert np.array_equal(Zs["seg_i"], si); bh = np.asarray(Zs["bh"], bool); mu = fw.m.fluid.mu
s0 = int(net.wells["inj1p3"]); F2 = pd.read_csv(os.path.join(EX, "out", "fbg_structures_v2", "B_hs5.csv"), encoding="utf-8")
SG = json.load(open(os.path.join(os.path.dirname(os.path.dirname(EX)), "dfnhm", "field", "site_geom.json"), encoding="utf-8")); c0, Vt = np.array(SG["c0"]), np.array(SG["Vt"]); SHIFT = np.asarray(fw.Z.SHIFT, float)
P = pd.read_csv(os.path.join(EX, "out", "hs_fbg_v2", "nearest.csv"), encoding="utf-8")
SP = {f"{r.interval}:FBS{int(r.fbs)}@{r.depth_m:.2f}": np.c_[(np.array([[r.x, r.y, r.z]]) - c0) @ Vt[1], -(np.array([[r.x, r.y, r.z]]) - c0) @ Vt[0]][0] + SHIFT for r in P.itertuples()}
def seg_dist(p, A_, B_):
    ab = B_ - A_; t = np.clip(((p - A_) * ab).sum(1) / np.maximum((ab * ab).sum(1), 1e-30), 0, 1); return np.linalg.norm(A_ + ab * t[:, None] - p, axis=1)
def describe(T, p, q, Q):
    div = np.bincount(si, q, n) - np.bincount(sj, q, n); dn = np.append(edge, s0); fr = ~np.isnan(p); fr[dn] = False
    k = int(np.flatnonzero(fr)[np.argmax(np.abs(div[fr]))]); adj = np.flatnonzero((si == k) | (sj == k)); lT = np.log10(fw.m.fluid.rho_g * T)
    live = ~(np.isnan(p[si]) | np.isnan(p[sj]))
    return dict(Q=float(Q), max_imb_over_Q=float(np.abs(div[fr]).max() / abs(Q)), max_imb_over_maxq=float(np.abs(div[fr]).max() / np.abs(q[live]).max()),
                node=k, node_n_seg=int(len(adj)), node_adj_logT=[round(float(v), 2) for v in lT[adj]], node_p=float(p[k]), live_logT_range=[float(lT[live].min()), float(lT[live].max())])
res = {}
for stt in ("after_HS4", "after_HS5"):
    T = Zs[f"b_{stt}"] ** 3 / (12 * mu)
    p1, q1, Q1, live1, c1 = SR.radial(net, T, s0, edge); d1 = describe(T, p1, q1, Q1)
    # extended-precision refinement with the same scaled LU
    A = laplacian(net, T); lab = components(net); dn = np.append(edge, s0); dv = np.r_[np.zeros(len(edge)), 1e4]; live = np.isin(lab, np.unique(lab[dn]))
    isd = np.zeros(n, bool); isd[dn] = True; free = np.flatnonzero(live & ~isd); p2 = np.full(n, np.nan); p2[dn] = dv
    Aff = A[free][:, free].tocsc(); rhs = -(A[free][:, dn] @ p2[dn]); d = 1.0 / np.sqrt(Aff.diagonal()); lu = splu((diags(d) @ Aff @ diags(d)).tocsc()); sol = lambda r: d * lu.solve(d * r)
    AffL = Aff.tocsr().astype(np.longdouble); rhsL = rhs.astype(np.longdouble); x = sol(rhs).astype(np.longdouble); hist = []
    def imb_of(xv):
        pp = p2.copy(); pp[free] = np.asarray(xv, float); qq = segment_flux(net, T, pp); dv_ = np.bincount(si, qq, n) - np.bincount(sj, qq, n); Qv = float((A[dn] @ np.where(np.isnan(pp), 0, pp))[-1])
        fr = ~np.isnan(pp); fr[dn] = False; return float(np.abs(dv_[fr]).max() / abs(Qv)), pp, qq, Qv
    best = imb_of(x); hist.append(best[0])
    for it in range(30):
        r = rhsL - AffL @ x; x_new = x + sol(np.asarray(r, float)).astype(np.longdouble); cand = imb_of(x_new)
        if cand[0] >= best[0]: break
        x, best = x_new, cand; hist.append(best[0])
    p2v, q2, Q2 = best[1], best[2], best[3]; c2 = QC.steady_qc(net, T, p2v, dn); c2 = dict(c2, max_imbalance_over_Q=best[0], tol_cw=SR.TOL_CW, tol_imb=SR.TOL_IMB)
    c2["ok"] = bool(c2["rel_residual"] <= SR.TOL_CW and best[0] <= SR.TOL_IMB and c2["dir_balance"] <= QC.TOL_BAL); d2 = describe(T, p2v, q2, Q2)
    sh1 = np.abs(q1) / abs(Q1); sh1[~live1] = 0; sh1[bh] = 0; live2 = ~(np.isnan(p2v[si]) | np.isnan(p2v[sj])); sh2 = np.abs(q2) / abs(Q2); sh2[~live2] = 0; sh2[bh] = 0
    A_, B_ = X[si], X[sj]; s2m = {nm: dict(baseline=float(sh1[seg_dist(pv, A_, B_) <= 2].sum()), refined=float(sh2[seg_dist(pv, A_, B_) <= 2].sum())) for nm, pv in SP.items()}
    res[stt] = dict(baseline=dict(qc=c1, **d1), refined=dict(qc=c2, history_imb_over_Q=hist, **d2), max_abs_share_diff=float(np.abs(sh1 - sh2).max()), share2m=s2m)
    print(stt, "baseline ok", c1["ok"], "imb/Q %.3g" % d1["max_imb_over_Q"], "imb/max|q| %.3g" % d1["max_imb_over_maxq"], "Q %.3g" % Q1, "node adj logT", d1["node_adj_logT"])
    print(stt, "refined ok", c2["ok"], "imb/Q %.3g" % d2["max_imb_over_Q"], "steps", len(hist) - 1, "history", ["%.2g" % h for h in hist], "max |dshare| %.3g" % res[stt]["max_abs_share_diff"])
    print("  share2m", {k: (round(v["baseline"], 6), round(v["refined"], 6)) for k, v in s2m.items()})
decision = "write steady_refined_v3 and fbg_structures_v3 (B4 for 247)" if all(res[s]["refined"]["qc"]["ok"] for s in res) else "247 stays excluded from B4"
json.dump(dict(kind="DESCRIPTIVE", rules="steady247_prereg.md", network=sd, source="inj1p3", results=res, decision=decision, settings=QC.settings()),
          open(os.path.join(OUT, "summary.json"), "x", encoding="utf-8"), indent=1, default=float)
print("decision:", decision)
