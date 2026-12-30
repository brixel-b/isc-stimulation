"""path_inj1p1_prp3p1_v1 (31 Dec 2026, DESCRIPTIVE diagnostic for the design of a pre'' state; no rule, no model run): in the v16u9
states pre and after_HS1 of the 4 field-like networks, the widest path (as seq_flowpaths_v3) INJ1-1 -> PRP3-1: bottleneck log T, the
zones it uses, and how many successive bottleneck cuts are needed before the widest path's bottleneck drops below log T -10
(a rough count of independent routes). Also the model response flags of the pair in each state (r<seed>.json).
usage: python3 -I -B path_inj1p1_prp3p1_v1.py -> out/path_inj1p1_prp3p1_v1.json"""
import os, sys, json, numpy as np
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); FN = os.path.join(EX, "out", "path_inj1p1_prp3p1_v1.json"); assert not os.path.exists(FN)
for k, v in dict(P2N_BC="noflow", IV_T0="refit_v2", OVR_SITESEC="sitesec_v17", LINK_FILE=os.path.join(EX, "out", "link_inj2p4_v1.json")).items(): os.environ[k] = v
sys.path[:0] = [WD, EX, os.path.dirname(EX), os.path.join(EX, "field_analysis")]
import p2n_core as C
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"), encoding="utf-8")); I = C.setup_env("v16u8", CAL, 160)
SQ = os.path.join(EX, "out", "scen_gk9_v29_seq", "v16u8"); res = {}
for sd in (27, 199, 218, 247):
    Mo = C.Model(I, sd); fw = Mo.fw; net = fw.m.net; X = np.asarray(net.nodes); n = len(X); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j)
    Zs = np.load(os.path.join(SQ, f"seg_{sd}.npz")); assert np.array_equal(Zs["seg_i"], si); bh = np.asarray(Zs["bh"], bool); mu = fw.m.fluid.mu
    R = json.load(open(os.path.join(SQ, f"r{sd}.json"), encoding="utf-8")); FNm = list(fw.Z.FNAMES); fid = np.asarray(net.seg_fid); zone = np.asarray(net.fr.zone); isf = np.asarray(net.fr.is_fault, bool)
    zname = lambda e: (FNm[int(zone[fid[e]])] if isf[fid[e]] and 0 <= int(zone[fid[e]]) < len(FNm) else "background")
    a, b = int(net.wells["inj1p1"]), int(net.wells["prp3p1"]); res[sd] = {}
    for stt in ("pre", "after_HS2", "after_HS1"):
        T = Zs[f"b_{stt}"] ** 3 / (12 * mu); lT = np.log10(fw.m.fluid.rho_g * T); w = np.where(bh, lT.max() + 5, lT).copy(); cuts = []
        for it in range(25):
            o = np.lexsort((np.arange(len(w)), -np.round(w, 9))); par = np.arange(n); adj = [[] for _ in range(n)]
            def f(x):
                while par[x] != x: par[x] = par[par[x]]; x = par[x]
                return x
            for e in o:
                u, v = f(si[e]), f(sj[e])
                if u == v: continue
                par[u] = v; adj[si[e]].append((sj[e], e)); adj[sj[e]].append((si[e], e))
            prev = {a: (-1, -1)}; st = [a]
            while st:
                x = st.pop()
                for y, e in adj[x]:
                    if y not in prev: prev[y] = (x, e); st.append(y)
            if b not in prev: break
            es = []; x = b
            while x != a: x, e = prev[x]; es.append(e)
            es = [e for e in es if not bh[e]]; k = min(es, key=lambda e: (round(w[e], 9), e)); bt = float(w[k])
            if it == 0: first = dict(bottleneck_logT=round(bt, 2), bottleneck_zone=zname(k), bottleneck_fid=int(fid[k]), path_zones=sorted({zname(e) for e in es}),
                                     path_len_m=round(float(np.linalg.norm(X[si[es]] - X[sj[es]], axis=1).sum()), 1))
            cuts.append(dict(cut=it, bottleneck_logT=round(bt, 2), zone=zname(k), fid=int(fid[k])))
            if bt < -10: break
            w[fid == fid[k]] = -15   # cut the whole fracture of the bottleneck segment
        resp = R["states"][stt].get("inj1p1>prp3p1", {})
        res[sd][stt] = dict(model_responds=bool(resp.get("resp")), ton_on=resp.get("ton_on"), widest=first, n_fracture_cuts_to_below_m10=sum(c["bottleneck_logT"] >= -10 for c in cuts), cuts=cuts[:8])
        print(sd, stt, "resp", res[sd][stt]["model_responds"], first, "cuts", [(c["zone"], c["bottleneck_logT"]) for c in cuts[:8]], flush=True)
json.dump(res, open(FN, "x", encoding="utf-8"), indent=1, default=float)
