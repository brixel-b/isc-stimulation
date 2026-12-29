"""redbond_v1 (29 Dec 2026, DESCRIPTIVE; Bernard 13:30-13:32 "are bridges the same as red bonds?"): are the K9o2 bridges red bonds
(singly connected links) of the post-stimulation network, and were they the critical (bottleneck) bonds before?
Graph: nodes of the model network; an edge per segment whose transmissivity is >= 1e-14 (t_connect of the steady solver; boreholes
included as conduits), in pre' and in GK9o2m (out/scen_gk9_v28). Bridged segments: K9o2 log aperture rise > 0.3 against pre' (not borehole).
For each stimulation with a bridge (scen_v28 k9 record: source = stimulated interval fw.Z.INJ[HS], target well):
  - pre_connected: are source and target connected in pre' (open segments only)?
  - red bonds of the pair in GK9o2m: cut edges of the graph (networkx.bridges) lying on a source-target path (a cut edge on one such path
    lies on all of them); bridge_is_red: any bridged segment among them; n_red, red length, and red length that is bridged.
  - critical bond in pre' with sealed links allowed (T >= 1e-16): bottleneck (widest-path) segment between source and target; is it bridged?
Also, network-wide: share of bridged segments that are cut edges of the GK9o2m graph, against the share of all open non-borehole segments.
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B redbond_v1.py -> out/redbond_v1.json/.csv"""
import os, sys, json, numpy as np, pandas as pd, networkx as nx
for k, v in dict(P2N_BC="noflow", OVR_SITESEC="sitesec_v16", IV_T0="refit_v2").items(): os.environ[k] = v
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); sys.path[:0] = [WD, EX, os.path.dirname(EX)]
JS = os.path.join(EX, "out", "redbond_v1.json"); CSV = JS.replace(".json", ".csv"); assert not os.path.exists(JS)
import p2n_core as C
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"), encoding="utf-8")); I = C.setup_env("v16u8", CAL, 160)
SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]; rows, net_rows = [], []
for sd in SEEDS:
    M = C.Model(I, sd); fw = M.fw; net = fw.m.net; si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j); L = np.asarray(net.seg_len)
    Z = np.load(os.path.join(EX, "out", "scen_gk9_v28", "v16u8", f"seg_{sd}.npz")); assert np.array_equal(si, Z["seg_i"]); bh = np.asarray(fw.S["bh"], bool)
    R = json.load(open(os.path.join(EX, "out", "scen_gk9_v28", "v16u8", f"r{sd}.json"), encoding="utf-8"))
    T = lambda k: fw.m.fluid.rho_g * Z[f"b_{k}"] ** 3 / (12 * fw.m.fluid.mu)
    br = ((np.log10(Z["b_K9o2"]) - np.log10(Z["b_pre"])) > 0.3) & ~bh
    def graph(Tk, tmin):
        G = nx.Graph(); k = np.flatnonzero(Tk >= tmin)
        for e in k:
            a, b = int(si[e]), int(sj[e])
            if a == b: continue
            if G.has_edge(a, b):   # parallel segments: keep the more conductive, mark as multiple (a parallel pair is never a cut edge)
                G[a][b]["multi"] = True
                if Tk[e] > G[a][b]["T"]: G[a][b].update(T=float(Tk[e]), seg=int(e))
            else: G.add_edge(a, b, T=float(Tk[e]), seg=int(e), multi=False)
        return G
    Gpre, Gpost = graph(T("pre"), 1e-14), graph(T("GK9o2m"), 1e-14)
    cut = {Gpost[a][b]["seg"] for a, b in nx.bridges(Gpost) if not Gpost[a][b]["multi"]}
    openseg = np.flatnonzero((T("GK9o2m") >= 1e-14) & ~bh)
    net_rows.append(dict(seed=sd, n_bridged=int(br.sum()), frac_bridged_cut=float(np.mean([e in cut for e in np.flatnonzero(br)])) if br.any() else np.nan,
                         frac_open_cut=float(np.mean([e in cut for e in openseg])), len_bridged=float(L[br].sum())))
    Gsealed = graph(np.maximum(T("pre"), 0), 1e-16)
    for hs, kv in R["k9"].items():
        if not kv.get("target"): continue
        s, t = int(net.wells[fw.Z.INJ[hs]]), int(net.wells[kv["target"]]); rec = dict(seed=sd, hs=hs, source=fw.Z.INJ[hs], target=kv["target"], sealed_len=kv["sealed_len"])
        rec["pre_connected"] = bool(s in Gpre and t in Gpre and nx.has_path(Gpre, s, t))
        if s in Gpost and t in Gpost and nx.has_path(Gpost, s, t):
            path = nx.shortest_path(Gpost, s, t); pe = {Gpost[a][b]["seg"] for a, b in zip(path[:-1], path[1:])}; red = pe & cut
            rec.update(post_connected=True, n_red=len(red), red_len=float(L[list(red)].sum()) if red else 0.0, red_len_bridged=float(L[[e for e in red if br[e]]].sum()) if red else 0.0,
                       bridge_is_red=bool(any(br[e] for e in red)), bridged_on_path=bool(any(br[e] for e in pe)))
        else: rec.update(post_connected=False)
        # critical (bottleneck) bond in pre' with sealed links allowed: maximum spanning tree path minimum
        if s in Gsealed and t in Gsealed and nx.has_path(Gsealed, s, t):
            Tm = nx.maximum_spanning_tree(Gsealed, weight="T"); p2 = nx.shortest_path(Tm, s, t); es = [Tm[a][b]["seg"] for a, b in zip(p2[:-1], p2[1:])]
            kb = min(es, key=lambda e: T("pre")[e]); rec.update(critical_logT_pre=float(np.log10(T("pre")[kb])), critical_is_bridged=bool(br[kb]))
        rows.append(rec)
    print(sd, "done", flush=True)
D = pd.DataFrame(rows); N = pd.DataFrame(net_rows); D.to_csv(CSV, index=False, encoding="utf-8")
P = D[D.post_connected == True]
S = dict(n_paths=int(len(D)), n_post_connected=int(len(P)), pre_connected=int(D.pre_connected.sum()),
         bridge_is_red=int(P.bridge_is_red.sum()), bridge_is_red_when_pre_disconnected=int(P[~P.pre_connected].bridge_is_red.sum()), n_pre_disconnected=int((~P.pre_connected).sum()),
         bridge_is_red_when_pre_connected=int(P[P.pre_connected].bridge_is_red.sum()), n_pre_connected_post=int(P.pre_connected.sum()),
         bridged_on_post_path=int(P.bridged_on_path.sum()), median_n_red=float(P.n_red.median()), critical_is_bridged=int(D.critical_is_bridged.sum()) if "critical_is_bridged" in D else None,
         network=dict(median_frac_bridged_cut=float(N.frac_bridged_cut.median()), median_frac_open_cut=float(N.frac_open_cut.median())), per_network=N.to_dict("records"))
json.dump(S, open(JS, "x", encoding="utf-8"), indent=1, default=float); print(json.dumps({k: v for k, v in S.items() if k != "per_network"}, indent=1, default=float))
print(D[["seed", "hs", "source", "target", "pre_connected", "post_connected", "bridge_is_red", "n_red", "critical_is_bridged"]].to_string(index=False))
