"""bridge_reach_v2 (29 Dec 2026, DESCRIPTIVE; v1 used the model event set Z.EV, which keeps only events within ~3 m of the 2D section (HS3: 2 of 53). v2 uses all events of the viewer catalogue (isc_in/src/data/seismic_catalogue_viewer.csv) projected into the model plane with site_geom.json (in-plane (u2, -u1) + SHIFT); off-plane distance reported. Otherwise as v1. Bernard 16:09: are the K9o2 bridges that a stimulation relies on inside the zone reached by
that stimulation's seismicity, or beyond it? (Mechanism question: direct pressurisation vs stress transfer / aseismic slip ahead of pressure.)
For each of the 38 pairs (stimulated interval HS -> K9o2 target, scen_v28 k9 records), the bridged segments (K9o2 log aperture rise > 0.3, not
borehole) on the after-stimulation (GK9o2m) widest path (graph and tie rule as critbond_v2). Per bridged segment: distance of its midpoint from
the stimulated interval (Z.XY[source]) and from the nearest event of that same HS (Z.EV[hs]); all distances in the 2D model plane (map view). Event-cloud reach of the HS: 50th, 90th
percentile and maximum distance of its events from the interval. Classes per bridge: inside (d <= p90 reach), fringe (p90 < d <= max), beyond (d > max).
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B bridge_reach_v2.py -> out/bridge_reach_v2.csv/.json"""
import os, sys, json, numpy as np, pandas as pd, networkx as nx
from scipy.spatial import cKDTree
for k, v in dict(P2N_BC="noflow", OVR_SITESEC="sitesec_v16", IV_T0="refit_v2").items(): os.environ[k] = v
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); sys.path[:0] = [WD, EX, os.path.dirname(EX)]
JS = os.path.join(EX, "out", "bridge_reach_v2.json"); CSV = JS.replace(".json", ".csv"); assert not os.path.exists(JS)
import p2n_core as C
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"), encoding="utf-8")); I = C.setup_env("v16u8", CAL, 160)
SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]; rows = []; ev_rows = {}
ROOT = os.path.abspath(os.path.join(EX, "..", "..")); GG = json.load(open(os.path.join(ROOT, "dfnhm", "field", "site_geom.json"), encoding="utf-8")); c0 = np.array(GG["c0"]); VT = np.array(GG["Vt"])
CAT = pd.read_csv(os.path.join(ROOT, "isc_in", "src", "data", "seismic_catalogue_viewer.csv")); P3 = CAT[["x", "y", "z"]].values - c0; U = P3 @ VT[:2].T; CAT["u"], CAT["v"], CAT["off"] = U[:, 1], -U[:, 0], P3 @ VT[2]
EVALL = None
for sd in SEEDS:
    M = C.Model(I, sd); fw = M.fw; net = fw.m.net; Zm = fw.Z; si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j); X = np.asarray(net.nodes); mid = 0.5 * (X[si] + X[sj]); L = np.asarray(net.seg_len)
    Z = np.load(os.path.join(EX, "out", "scen_gk9_v28", "v16u8", f"seg_{sd}.npz")); assert np.array_equal(si, Z["seg_i"]); bh = np.asarray(fw.S["bh"], bool)
    R = json.load(open(os.path.join(EX, "out", "scen_gk9_v28", "v16u8", f"r{sd}.json"), encoding="utf-8"))
    T = fw.m.fluid.rho_g * Z["b_GK9o2m"] ** 3 / (12 * fw.m.fluid.mu); br = ((np.log10(Z["b_K9o2"]) - np.log10(Z["b_pre"])) > 0.3) & ~bh
    G = nx.Graph()
    for e in np.flatnonzero(T >= 1e-14):
        a, b = int(si[e]), int(sj[e])
        if a != b and (not G.has_edge(a, b) or T[e] > G[a][b]["T"]): G.add_edge(a, b, T=float(T[e]), seg=int(e))
    Tm = nx.maximum_spanning_tree(G, weight="T")
    for hs, kv in R["k9"].items():
        if not kv.get("target"): continue
        src = fw.Z.INJ[hs]; s, t = int(net.wells[src]), int(net.wells[kv["target"]]); p = nx.shortest_path(Tm, s, t)
        es = np.array([Tm[a][b]["seg"] for a, b in zip(p[:-1], p[1:])]); eb = es[br[es]]
        if EVALL is None:
            sh = np.array([np.asarray(Zm.XY[k]) - np.asarray(GG["intervals"][k]) for k in GG["intervals"] if k in Zm.XY]); assert np.ptp(sh, axis=0).max() < 1e-9
            EVALL = {h: g[["u", "v"]].values + sh[0] for h, g in CAT.groupby("hs")}
        x0 = np.asarray(Zm.XY[src], float); EV = EVALL.get(hs, np.zeros((0, 2)))
        if len(EV) == 0: reach = dict(n_ev=0, p50=np.nan, p90=np.nan, dmax=np.nan); tree = None
        else:
            de = np.linalg.norm(EV - x0, axis=1); reach = dict(n_ev=int(len(EV)), p50=float(np.percentile(de, 50)), p90=float(np.percentile(de, 90)), dmax=float(de.max())); tree = cKDTree(EV)
        for e in eb:
            d = float(np.linalg.norm(mid[e] - x0)); dn = float(tree.query(mid[e])[0]) if tree is not None else np.nan
            cls = "no events" if tree is None else ("inside" if d <= reach["p90"] else ("fringe" if d <= reach["dmax"] else "beyond"))
            rows.append(dict(seed=sd, hs=hs, source=src, target=kv["target"], seg=int(e), length=float(L[e]), d_source=d, d_nearest_event=dn, cls=cls, **reach))
    print(sd, "done", flush=True)
D = pd.DataFrame(rows); D.to_csv(CSV, index=False, encoding="utf-8")
P = D.groupby(["seed", "hs"]).agg(d_source=("d_source", "median"), p90=("p90", "first"), dmax=("dmax", "first"), n_ev=("n_ev", "first"),
                                 frac_inside=("cls", lambda c: float(np.mean(c == "inside"))), frac_beyond=("cls", lambda c: float(np.mean(c == "beyond")))).reset_index()
S = dict(event_source='viewer catalogue, all events projected', n_events=CAT.groupby('hs').size().to_dict(), median_abs_offplane=CAT.assign(a=CAT.off.abs()).groupby('hs').a.median().round(2).to_dict(), n_bridged_segments=int(len(D)), n_pairs=int(len(P)), class_counts=D.cls.value_counts().to_dict(),
         median_d_source=float(D.d_source.median()), median_d_nearest_event=float(D.d_nearest_event.median()),
         per_hs_reach=D.groupby("hs").agg(n_ev=("n_ev", "first"), p50=("p50", "first"), p90=("p90", "first"), dmax=("dmax", "first")).round(2).to_dict("index"),
         pairs_mostly_inside=int((P.frac_inside >= 0.5).sum()), pairs_any_beyond=int((P.frac_beyond > 0).sum()),
         by_hs=D.groupby("hs").cls.value_counts().unstack(fill_value=0).to_dict("index"))
json.dump(S, open(JS, "x", encoding="utf-8"), indent=1, default=float); print(json.dumps(S, indent=1, default=float))
