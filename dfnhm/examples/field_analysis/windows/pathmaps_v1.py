"""pathmaps_v1 (31 Dec 2026, DESCRIPTIVE; Bernard 01:54 "can we show a figure of this" = the evolving weakest links of verify_seq_v1 P4; same
definitions as verify_seq_prereg.md P4, no new rule): for each stimulation k and network, the widest paths (max spanning tree on log T, ties by
segment id, borehole segments excluded) from the stimulated interval to every interval classed HYDRAULIC during k (hs_monitor_v4), in the
states before and after step k; their segments, log T and bottleneck segment; plus the network segments and fault zones for the map.
usage: python3 -I -B pathmaps_v1.py -> out/pathmaps_v1/paths_<seed>.npz, summary.json"""
import os, sys, json, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); OUT = os.path.join(EX, "out", "pathmaps_v1")
os.makedirs(OUT, exist_ok=True); assert not os.path.exists(os.path.join(OUT, "summary.json"))
for k, v in dict(P2N_BC="noflow", IV_T0="refit_v2", OVR_SITESEC="sitesec_v17", LINK_FILE=os.path.join(EX, "out", "link_inj2p4_v1.json")).items(): os.environ[k] = v
sys.path[:0] = [WD, EX, os.path.dirname(EX), os.path.join(EX, "field_analysis")]
import p2n_core as C
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"), encoding="utf-8")); I = C.setup_env("v16u8", CAL, 160)
SQ = os.path.join(EX, "out", "scen_gk9_v29_seq", "v16u8"); ORDER = ["HS2", "HS4", "HS5", "HS3", "HS8", "HS1"]
R4 = pd.read_csv(os.path.join(EX, "out", "hs_monitor_v4", "responses.csv"), encoding="utf-8"); summ = {}
for sd in (27, 199, 218, 247):
    M = C.Model(I, sd); fw = M.fw; net = fw.m.net; X = np.asarray(net.nodes); n = len(X); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j)
    Zs = np.load(os.path.join(SQ, f"seg_{sd}.npz")); assert np.array_equal(Zs["seg_i"], si); bh = np.asarray(Zs["bh"], bool); mu = fw.m.fluid.mu; rg = fw.m.fluid.rho_g
    FN = list(fw.Z.FNAMES); fid = np.asarray(net.seg_fid); zone = np.asarray(net.fr.zone); isf = np.asarray(net.fr.is_fault, bool)
    zid = np.array([int(zone[fid[e]]) if isf[fid[e]] and 0 <= int(zone[fid[e]]) < len(FN) else -1 for e in range(len(si))])
    lT = lambda b: np.log10(rg * b ** 3 / (12 * mu)); states = ["pre"] + [f"after_{h}" for h in ORDER]; out = dict(seg_i=si, seg_j=sj, nodes=X, bh=bh, zone=zid, fnames=np.array(FN))
    W = {o: int(net.wells[o]) for o in net.wells}; out["well_names"] = np.array(list(W)); out["well_nodes"] = np.array(list(W.values()))
    out["logT_pre"] = lT(Zs["b_pre"]); summ[sd] = {}
    for k, h in enumerate(ORDER):
        src = fw.Z.INJ[h]; resp = [o for o in R4[(R4.hs == h) & (R4.cls == "HYDRAULIC")].obs if o in W]
        for tag, stt in (("before", states[k]), ("after", states[k + 1])):
            w = lT(Zs[f"b_{stt}"]); out[f"logT_{h}_{tag}"] = w; wc = np.where(bh, w.max() + 5, w)
            od = np.lexsort((np.arange(len(wc)), -np.round(wc, 9))); par = np.arange(n); adj = [[] for _ in range(n)]
            def f(x):
                while par[x] != x: par[x] = par[par[x]]; x = par[x]
                return x
            for e in od:
                u, v = f(si[e]), f(sj[e])
                if u == v: continue
                par[u] = v; adj[si[e]].append((sj[e], e)); adj[sj[e]].append((si[e], e))
            a0 = W[src]; prev = {a0: (-1, -1)}; st = [a0]
            while st:
                x = st.pop()
                for y, e in adj[x]:
                    if y not in prev: prev[y] = (x, e); st.append(y)
            used = np.zeros(len(si), bool); bn = {}
            for o in resp:
                if W[o] not in prev: continue
                es = []; x = W[o]
                while x != a0: x, e = prev[x]; es.append(e)
                es = [e for e in es if not bh[e]]; used[es] = True
                kmin = min(es, key=lambda e: (round(float(wc[e]), 9), e)); bn[o] = dict(seg=int(kmin), logT=float(wc[kmin]), zone=(FN[zid[kmin]] if zid[kmin] >= 0 else "background"))
            out[f"path_{h}_{tag}"] = used; summ[sd][f"{h}_{tag}"] = dict(source=src, responders=resp, bottlenecks=bn)
        print(sd, h, {o: (round(summ[sd][f"{h}_before"]["bottlenecks"][o]["logT"], 2), round(summ[sd][f"{h}_after"]["bottlenecks"][o]["logT"], 2), summ[sd][f"{h}_after"]["bottlenecks"][o]["zone"]) for o in summ[sd][f"{h}_after"]["bottlenecks"]}, flush=True)
    np.savez_compressed(os.path.join(OUT, f"paths_{sd}.npz"), **out)
json.dump(dict(kind="DESCRIPTIVE", rules="verify_seq_prereg.md P4 (definitions)", per_network=summ), open(os.path.join(OUT, "summary.json"), "x", encoding="utf-8"), indent=1, default=float)
