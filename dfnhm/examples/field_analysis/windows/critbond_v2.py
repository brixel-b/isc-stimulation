"""critbond_v2 (29 Dec 2026, DESCRIPTIVE; v1 crashed in its summary (object-dtype boolean column); only change: cast to bool, outputs v2; Bernard 13:34 "we also use critical bonds"): critical bonds (critical-path analysis: the
bottleneck segment of the widest (maximum-bottleneck) path) between each stimulated interval and its bridge target, before (pre') and
after (GK9o2m), on the open network (T >= 1e-14, boreholes as conduits), same pairs and graphs as redbond_v1.
Per pair: critical log T before and after (delta = critical conductance gain); does the after widest path use a bridge; is the before
critical bond still on the after widest path (opened in place) or by-passed; is the after critical bond a bridged segment.
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B critbond_v2.py -> out/critbond_v2.json/.csv"""
import os, sys, json, numpy as np, pandas as pd, networkx as nx
for k, v in dict(P2N_BC="noflow", OVR_SITESEC="sitesec_v16", IV_T0="refit_v2").items(): os.environ[k] = v
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); sys.path[:0] = [WD, EX, os.path.dirname(EX)]
JS = os.path.join(EX, "out", "critbond_v2.json"); CSV = JS.replace(".json", ".csv"); assert not os.path.exists(JS)
import p2n_core as C
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"), encoding="utf-8")); I = C.setup_env("v16u8", CAL, 160)
SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]; rows = []
def graph(Tk, si, sj, tmin=1e-14):
    G = nx.Graph()
    for e in np.flatnonzero(Tk >= tmin):
        a, b = int(si[e]), int(sj[e])
        if a != b and (not G.has_edge(a, b) or Tk[e] > G[a][b]["T"]): G.add_edge(a, b, T=float(Tk[e]), seg=int(e))
    return G
def widest(G, s, t, Tk):
    Tm = nx.maximum_spanning_tree(G, weight="T"); p = nx.shortest_path(Tm, s, t); es = [Tm[a][b]["seg"] for a, b in zip(p[:-1], p[1:])]
    return es, min(es, key=lambda e: (round(float(np.log10(Tk[e])), 9), e))   # tie-robust: rounded log T, then segment id
for sd in SEEDS:
    M = C.Model(I, sd); fw = M.fw; net = fw.m.net; si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j)
    Z = np.load(os.path.join(EX, "out", "scen_gk9_v28", "v16u8", f"seg_{sd}.npz")); bh = np.asarray(fw.S["bh"], bool)
    R = json.load(open(os.path.join(EX, "out", "scen_gk9_v28", "v16u8", f"r{sd}.json"), encoding="utf-8"))
    T = {k: fw.m.fluid.rho_g * Z[f"b_{k}"] ** 3 / (12 * fw.m.fluid.mu) for k in ("pre", "GK9o2m")}
    br = ((np.log10(Z["b_K9o2"]) - np.log10(Z["b_pre"])) > 0.3) & ~bh; G0, G1 = graph(T["pre"], si, sj), graph(T["GK9o2m"], si, sj)
    for hs, kv in R["k9"].items():
        if not kv.get("target"): continue
        s, t = int(net.wells[fw.Z.INJ[hs]]), int(net.wells[kv["target"]]); rec = dict(seed=sd, hs=hs, source=fw.Z.INJ[hs], target=kv["target"])
        pre_ok = s in G0 and t in G0 and nx.has_path(G0, s, t)
        e1, k1 = widest(G1, s, t, T["GK9o2m"]); rec.update(crit_logT_post=float(np.log10(T["GK9o2m"][k1])), post_path_uses_bridge=bool(br[e1].any()), post_crit_is_bridge=bool(br[k1]))
        if pre_ok:
            e0, k0 = widest(G0, s, t, T["pre"]); rec.update(pre_connected=True, crit_logT_pre=float(np.log10(T["pre"][k0])), dlogT_crit=rec["crit_logT_post"] - float(np.log10(T["pre"][k0])),
                                                           pre_crit_on_post_path=bool(k0 in set(e1)), pre_crit_opened=float(np.log10(T["GK9o2m"][k0] / T["pre"][k0])))
        else: rec.update(pre_connected=False)
        rows.append(rec)
    print(sd, "done", flush=True)
D = pd.DataFrame(rows); D["pre_crit_on_post_path"] = D.pre_crit_on_post_path.astype("boolean"); D.to_csv(CSV, index=False, encoding="utf-8"); P = D[D.pre_connected].copy(); P["pre_crit_on_post_path"] = P.pre_crit_on_post_path.astype(bool)
S = dict(n=int(len(D)), n_pre_connected=int(len(P)), median_dlogT_crit=float(P.dlogT_crit.median()), n_crit_gain_gt_0p05=int((P.dlogT_crit > 0.05).sum()),
         post_path_uses_bridge=int(D.post_path_uses_bridge.sum()), post_crit_is_bridge=int(D.post_crit_is_bridge.sum()),
         pre_crit_bypassed=int((~P.pre_crit_on_post_path).sum()), pre_crit_opened_in_place=int((P.pre_crit_on_post_path & (P.pre_crit_opened > 0.05)).sum()),
         pre_crit_unchanged_on_path=int((P.pre_crit_on_post_path & (P.pre_crit_opened <= 0.05)).sum()),
         median_dlogT_crit_bypassed=float(P[~P.pre_crit_on_post_path].dlogT_crit.median()) if (~P.pre_crit_on_post_path).any() else None)
json.dump(S, open(JS, "x", encoding="utf-8"), indent=1, default=float); print(json.dumps(S, indent=1, default=float))
print(D.round(2).to_string(index=False))
