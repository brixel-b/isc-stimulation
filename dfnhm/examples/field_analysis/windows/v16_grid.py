"""v16 geometry pre-check (23 Dec 2026; DESCRIPTIVE, no registration, no calibration). Modelling plan section 10, Bernard 11:03:
sealed fractures ignored (SEALED_IMP 0, as M-B); vary only the damage-zone maximum length.
Variants:
  mb   : M-B reference (GEN v13, sealed ignored), as in step 2
  L8   : GEN v15 (log-based orientation, intensity profile), SEALED_IMP 0, damage-zone lmax 8 m (= v15 default)
  L16  : same, lmax 16 m
  L32  : same, lmax 32 m
  U8, U16 : as L8, L16 with the upper-bound intensity (whole logged P21 in fractures >= lmin: bg 0.818, peaks S1 1.723, S3 2.757)
Damage-zone intensity (P21) is kept by the generator: a longer maximum length gives fewer, longer fractures.
All variants: M-B transmissivity structure (m14, scatter per 0.5 m), 80 m fixed-pressure edge, no tunnel, and the SAME prior centre
(M-B Phase 2a choice: M14_SHIFT +2.5, H 40 m, line source; element multipliers 0). v16 would redo Phase 2a at registration.
Per seed (27-50) it reports:
  (i)  n0 = fitted responding pairs with no simulated onset at the prior centre (P2N admissibility: n0 <= 2)
  (ii) share of time-integrated flow per element group for the INJ1-1, INJ1-4, INJ2-4 field tests
  (iii) S1 vs S3 connectivity: median widest-path bottleneck log T to the edge of the S1 and S3 stimulation intervals (= d_int + T*;
        T* is a common offset and is NaN when a well is disconnected)
  (iv) damage-zone connectivity per family: percolation parameter p = sum(l^2)/A over the band |d| < 2 beta (A = trace length x 4 beta;
       2D isotropic threshold ~5.6, higher for aligned sets) and the longest along-strike extent of one connected damage-only cluster.
usage (from dfnhm/examples/field_analysis/windows): python3 v16_grid.py <variant> <seed> -> out/v16_grid/<variant>_r<seed>.json"""
import os, sys, json, time, numpy as np
VAR, SEED = sys.argv[1], int(sys.argv[2]); t0 = time.time()
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); sys.path[:0] = [WD, EX, os.path.dirname(EX)]
OUT = os.path.join(EX, "out", "v16_grid"); os.makedirs(OUT, exist_ok=True); FN = os.path.join(OUT, f"{VAR}_r{SEED}.json"); assert not os.path.exists(FN)
EXTRA = {} if VAR == "mb" else dict(GEN="v15", SEALED_IMP="0", DZ_LMAX=VAR[1:])
if VAR.startswith("U"):   # 23 Dec, upper bound: the whole logged in-section intensity (dz_fit in_section_P21) carried by fractures >= lmin
    EXTRA.update(V15_BG_P21="0.818", V15_DZ_PEAK_S1="1.723", V15_DZ_PEAK_S3="2.757")
os.environ.update(EXTRA)
import p2n_core as C
cal = json.load(open(os.path.join(EX, "out", "p2n", "mb", "2a_choice.json")))
I = C.setup_env("mb" if VAR == "mb" else "v15", cal, 80); os.environ.update(EXTRA)
M = C.Model(I, SEED); fw = M.fw; net = fw.m.net; u = fw.u
import concept_model_v15 as CM, sitesec_v15 as SS
assert CM.GEN == ("v13" if VAR == "mb" else "v15") and SS.SEALED_IMP is False, (CM.GEN, SS.SEALED_IMP)
x0 = np.zeros(18); f = M.features(x0); rw = C.rows(False, M.pairs)
n0 = int(sum(1 for q, k, y in rw if k == "log_ton" and not f[q]["resp"]))
res = dict(variant=VAR, seed=SEED, env=EXTRA, cal=cal, n0=n0, admissible=bool(n0 <= 2), flow={})
# (ii) flow shares
b, s = fw.properties(x0[:9], x0[9:18], 0.0); sol = fw.LT(fw.m, b=b, s=s)
n = len(net.seg_len); ln = np.asarray(net.seg_len); bh = np.asarray(fw.S["bh"], bool); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j)
segel = np.full(n, -2)
for e in sorted(set(fw.el)):
    w = np.bincount(u["sid"], u["l"] * (fw.el == e), n); segel = np.where(w > 0.5 * ln, e, segel)
GRP = dict(background=segel == -1, dmg_S1=segel == 6, dmg_S3=segel == 7, traces=(segel >= 0) & (segel <= 5))
res["length"] = {g: float(ln[k & ~bh].sum()) for g, k in GRP.items()}
T = b ** 3 / (12 * fw.m.fluid.mu)
for src in ["inj1p1", "inj1p4", "inj2p4"]:
    q0, q1, dur = fw.src[src]; Q = fw.PD.FAC * q0 * fw.PD.MLMIN / fw.cc.H; t = np.asarray(fw.grid(1.0, dur, 12))
    _, rec = sol.run(t, q={net.wells[src]: Q}, record=list(sol.free)); P = np.zeros((len(t), len(net.nodes))); P[:, sol.free] = rec
    V = np.where(bh, 0.0, np.trapezoid(T[None, :] * np.abs(P[:, si] - P[:, sj]), t, axis=0)); sh = V / V.sum()
    res["flow"][src] = {g: float(sh[k & ~bh].sum()) for g, k in GRP.items()}
# (iii) S1 vs S3 connectivity
import p2m_metrics as P2M, perc_inv1 as P1, perc3_radial as P3R
si_, sj_, nn, a_to, a_seg, ptr = P2M._graph(net); tun = [int(k) for k in net.outer_nodes]
Tlog = np.log10(fw.m.fluid.rho_g * b ** 3 / (12 * fw.m.fluid.mu)); Tlog = np.where(bh, Tlog.max() + 5, Tlog)
W = {k: int(v) for k, v in net.wells.items()}; Tt = P1.crit(Tlog, si_, sj_, nn, [[v] for v in W.values()] + [tun]); dint = {}
for h, k in P2M.HSI.items():
    bw = P3R.widest(nn, ptr, a_to, Tlog[a_seg], W[k]); dint[h] = float(np.max(bw[tun]))   # bottleneck log T to the edge (T* is a common offset)
res.update(Tstar=float(Tt), bottleneck=dint, S1_med=float(np.median([dint[h] for h in P2M.S1HS])), S3_med=float(np.median([dint[h] for h in P2M.S3HS])))
res["S1_less_connected"] = bool(res["S1_med"] < res["S3_med"])
# (iv) damage-zone connectivity per family
from scipy.sparse import coo_matrix; from scipy.sparse.csgraph import connected_components
mid = 0.5 * (net.nodes[si] + net.nodes[sj]); fid = np.asarray(net.seg_fid); BETA = dict(S1=0.638, S3=1.023)
res["dz"] = {}
for fam, etr, edz in (("S1", [0, 1, 2, 3], 6), ("S3", [4, 5], 7)):
    tr = np.isin(segel, etr) & ~bh; X = mid[tr]; c = np.average(X, 0, ln[tr]); _, _, vt = np.linalg.svd((X - c) * np.sqrt(ln[tr])[:, None], full_matrices=False)
    tdir, ndir = vt[0], vt[1]; Ltr = float(ln[tr].sum())
    dz = (segel == edz) & ~bh; lf = np.bincount(fid[dz], ln[dz]); lf = lf[lf > 0]
    pz = float((lf ** 2).sum() / (Ltr * 4 * BETA[fam]))
    ii, jj = si[dz], sj[dz]; G = coo_matrix((np.ones(len(ii)), (ii, jj)), shape=(len(net.nodes),) * 2)
    _, lab = connected_components(G, directed=False); lseg = lab[ii]; proj = (mid[dz] - c) @ tdir
    ext = max((float(np.ptp(proj[lseg == L_])) for L_ in np.unique(lseg)), default=0.0)
    res["dz"][fam] = dict(trace_length=Ltr, n_fractures=int(len(lf)), mean_length=float(lf.mean()) if len(lf) else 0.0, p=pz,
                          max_cluster_extent=ext)
res["seconds"] = round(time.time() - t0, 1)
json.dump(res, open(FN, "x"), indent=1)
print(VAR, SEED, "n0", n0, {k: round(v["dmg_S1"] + v["dmg_S3"], 3) for k, v in res["flow"].items()}, "S1", round(res["S1_med"], 2), "S3", round(res["S3_med"], 2),
      {k: (round(v["p"], 2), round(v["max_cluster_extent"], 1)) for k, v in res["dz"].items()}, res["seconds"], "s", flush=True)
