"""critsharp_v1 (30 Dec 2026; DESCRIPTIVE, decided after the coregap results; agreed with Bernard 03:03-03:04): how sharp are the
critical bonds of the field pairs before stimulation (state pre, coregap BASE)? Also: the S1gap -13/-12 question and a per-fracture
recount of the onsetscale C2 bridges. No flow solved.
Per field pair (onsetscale C1b pairs, 9 networks):
  - logT of the critical bond k (weakest segment of the widest path, ties by rounded logT then segment id, as onsetscale_c/coregap);
  - gap_next: logT of the weakest path segment with a different (rounded) logT minus logT(k); n_tied: path segments within 0.05 log of k;
  - gap_med: median path logT minus logT(k);
  - drop_rep: logT(k) minus the widest-path value between the pair when segment k alone is removed (all parallel segments kept):
    0 means an equally wide by-pass exists (no unique constriction);
  - path composition by length: core S1, core S3, damage, background-long, background-short, borehole.
S1gap: logT of sealed and open S1-core segments in b_pre, and the number of segments with logT in [-13, -12).
Bridges: onsetscale C2 counted per distinct fracture (per path and overall) as well as per segment.
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B critsharp_v1.py -> out/critsharp_v1/*"""
import os, sys, json, heapq, hashlib, numpy as np, pandas as pd, networkx as nx
for k, v in dict(P2N_BC="noflow", OVR_SITESEC="sitesec_v16", IV_T0="refit_v2").items(): os.environ[k] = v
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); sys.path[:0] = [WD, EX, os.path.dirname(EX)]
OUT = os.path.join(EX, "out", "critsharp_v1"); os.makedirs(OUT, exist_ok=True)
F_PAIRS, F_GAP, F_BR, F_SUM = (os.path.join(OUT, f) for f in ("pairs.csv", "s1gap.csv", "bridges.csv", "summary.json"))
for f in (F_PAIRS, F_GAP, F_BR, F_SUM): assert not os.path.exists(f), f
import p2n_core as C
from dfnhm import qc
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"), encoding="utf-8")); I = C.setup_env("v16u8", CAL, 160)
import concept_model_v15 as CM          # wrapper installed after setup_env (onsetscale fix 1)
CAP = {}; _bd = CM.build
def _wb(*a, **k): m, info = _bd(*a, **k); CAP["pop"] = np.asarray(info["pop"]); return m, info
CM.build = _wb
SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]; TMIN = 1e-14; LONG = 8.0; TIE = 0.05
ON = pd.read_csv(os.path.join(EX, "out", "onset_distance_v1.csv"), encoding="utf-8")
ONP = ON[(ON.campaign == "before") & np.isfinite(ON.t_field) & (ON.t_field > 0)][["source", "obs"]].drop_duplicates()
REF = pd.read_csv(os.path.join(EX, "out", "coregap", "c_bonds.csv"), encoding="utf-8"); REF = REF[REF.scenario == "BASE"]

def graph(T, si, sj):
    G = nx.Graph()
    for e in np.flatnonzero(T >= TMIN):
        a, b = int(si[e]), int(sj[e])
        if a != b and (not G.has_edge(a, b) or T[e] > G[a][b]["T"]): G.add_edge(a, b, T=float(T[e]), seg=int(e))
    return G

def widest_value(adj, s, t, lw, skip):
    """max over s-t paths of the min logT (multigraph adjacency: node -> list of (nbr, seg)); segment 'skip' removed."""
    best = {s: np.inf}; h = [(-np.inf, s)]
    while h:
        w, u = heapq.heappop(h); w = -w
        if u == t: return w
        if w < best.get(u, -np.inf): continue
        for v, e in adj.get(u, ()):
            if e == skip: continue
            nw = min(w, lw[e])
            if nw > best.get(v, -np.inf): best[v] = nw; heapq.heappush(h, (-nw, v))
    return -np.inf

rows, gaprows, brrows = [], [], []
for sd in SEEDS:
    CAP.clear(); M = C.Model(I, sd); fw = M.fw; net = fw.m.net; si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j)
    Z = np.load(os.path.join(EX, "out", "scen_gk9_v28", "v16u8", f"seg_{sd}.npz"))
    assert np.array_equal(Z["seg_i"], si) and np.array_equal(Z["seg_j"], sj), "network differs from scen_gk9_v28"
    pop = CAP["pop"]; fid = np.asarray(net.seg_fid); flen = np.asarray(net.fr.length, float); zone = np.asarray(net.fr.zone)
    famf = np.array([fw.Z.FNAMES[z][:2] if z >= 0 else "" for z in zone]); seal = np.asarray(net.seg_sealed, bool); slen = np.asarray(net.seg_len, float)
    rg, mu = float(Z["rho_g"]), float(Z["mu"]); T = rg * Z["b_pre"] ** 3 / (12 * mu); lw = np.log10(np.maximum(T, 1e-300))
    def cls(e):
        p = str(pop[fid[e]])
        if p == "background": return "background-long" if flen[fid[e]] >= LONG else "background-short"
        return f"core-{famf[fid[e]]}" if p == "core" else p
    s1c = (pop[fid] == "core") & (famf[fid] == "S1")
    for lab, m in (("S1core_sealed", s1c & seal), ("S1core_open", s1c & ~seal), ("all", np.ones(len(T), bool))):
        x = lw[m]
        gaprows.append(dict(seed=sd, set=lab, n=int(m.sum()), n_ge_tmin=int((T[m] >= TMIN).sum()),
                            logT_min=float(x.min()) if len(x) else None, logT_med=float(np.median(x)) if len(x) else None, logT_max=float(x.max()) if len(x) else None,
                            n_in_m13_m12=int(((x >= -13) & (x < -12)).sum()), n_in_m14_m13=int(((x >= -14) & (x < -13)).sum())))
    G = graph(T, si, sj); Tm = nx.maximum_spanning_tree(G, weight="T"); comp = {v: k for k, cs in enumerate(nx.connected_components(Tm)) for v in cs}
    adj = {}
    for e in np.flatnonzero(T >= TMIN):
        a, b = int(si[e]), int(sj[e])
        if a != b: adj.setdefault(a, []).append((b, int(e))); adj.setdefault(b, []).append((a, int(e)))
    for s_name, o_name in zip(ONP.source, ONP.obs):
        if s_name not in net.wells or o_name not in net.wells: continue
        s, t = int(net.wells[s_name]), int(net.wells[o_name]); rec = dict(seed=sd, source=s_name, obs=o_name)
        if s not in comp or t not in comp or comp[s] != comp[t]: rec["type"] = "not connected"; rows.append(rec); continue
        p = nx.shortest_path(Tm, s, t); es = [Tm[a][b]["seg"] for a, b in zip(p[:-1], p[1:])]
        k = min(es, key=lambda e: (round(float(lw[e]), 9), e)); x = np.array([lw[e] for e in es]); r = np.round(x, 9)
        other = x[r > round(float(lw[k]), 9)]
        wrep = widest_value(adj, s, t, lw, k)
        comp_len = {}
        for e in es: c = cls(e); comp_len[c] = comp_len.get(c, 0.0) + float(slen[e])
        tot = sum(comp_len.values())
        rec.update(type=cls(k), closed_patch=bool(seal[k]), logT_crit=float(lw[k]), n_path=len(es), path_len=tot,
                   gap_next=float(other.min() - lw[k]) if len(other) else np.nan, n_tied=int((x <= lw[k] + TIE).sum()),
                   gap_med=float(np.median(x) - lw[k]), drop_rep=float(lw[k] - wrep) if np.isfinite(wrep) else np.inf,
                   **{f"frac_{c}": v / tot for c, v in comp_len.items()})
        rows.append(rec)
    # C2 bridges per distinct fracture (onsetscale_c definition: K9o2 bridge segments on the after widest path of the (a) pairs)
    R = json.load(open(os.path.join(EX, "out", "scen_gk9_v28", "v16u8", f"r{sd}.json"), encoding="utf-8"))
    T1 = rg * Z["b_GK9o2m"] ** 3 / (12 * mu); bh = np.asarray(fw.S["bh"], bool)
    br = ((np.log10(Z["b_K9o2"]) - np.log10(Z["b_pre"])) > 0.3) & ~bh; G1 = graph(T1, si, sj); Tm1 = nx.maximum_spanning_tree(G1, weight="T")
    for hs, kv in R["k9"].items():
        if not kv.get("target"): continue
        s, t = int(net.wells[fw.Z.INJ[hs]]), int(net.wells[kv["target"]])
        p = nx.shortest_path(Tm1, s, t); es = [Tm1[a][b]["seg"] for a, b in zip(p[:-1], p[1:])]
        for e in es:
            if br[e]: brrows.append(dict(seed=sd, hs=hs, target=kv["target"], seg=int(e), fid=int(fid[e]), type=cls(e).replace("core-S1", "core").replace("core-S3", "core"), length=float(flen[fid[e]])))
    print(sd, "done", flush=True)

D = pd.DataFrame(rows); D.to_csv(F_PAIRS, index=False, encoding="utf-8")
GP = pd.DataFrame(gaprows); GP.to_csv(F_GAP, index=False, encoding="utf-8")
BR = pd.DataFrame(brrows); BR.to_csv(F_BR, index=False, encoding="utf-8")
Cn = D[D.type != "not connected"].copy()
# gate: same critical-bond types as coregap BASE (core-S1/core-S3 -> core)
mine = Cn.type.str.replace("core-S1", "core").str.replace("core-S3", "core").value_counts().to_dict()
ref = REF[REF.type != "not connected"].type.value_counts().to_dict(); gate = mine == ref
def q(v): v = np.asarray(v, float); v = v[np.isfinite(v)]; return dict(n=int(len(v)), q25=float(np.quantile(v, .25)), median=float(np.median(v)), q75=float(np.quantile(v, .75))) if len(v) else dict(n=0)
by = {}
for ty, g in Cn.groupby("type"):
    by[ty] = dict(n=int(len(g)), logT_crit=q(g.logT_crit), gap_next=q(g.gap_next), gap_med=q(g.gap_med), drop_rep=q(g.drop_rep),
                  share_drop_rep_lt_0p1=float((g.drop_rep < 0.1).mean()), share_drop_rep_ge_1=float((g.drop_rep >= 1).mean()),
                  share_n_tied_gt1=float((g.n_tied > 1).mean()), median_path_frac={c: float(g[c].fillna(0).median()) for c in g.columns if c.startswith("frac_")})
brf = BR.drop_duplicates(["seed", "hs", "fid"]); bru = BR.drop_duplicates(["seed", "fid"])
def sh(s): c = s.value_counts(); return {k: float(v / c.sum()) for k, v in c.items()}
S = dict(kind="DESCRIPTIVE (decided after the coregap results)", gate_matches_coregap_BASE=bool(gate), counts=mine, ref_counts=ref,
         n_connected=int(len(Cn)), all=dict(logT_crit=q(Cn.logT_crit), gap_next=q(Cn.gap_next), gap_med=q(Cn.gap_med), drop_rep=q(Cn.drop_rep),
         share_drop_rep_lt_0p1=float((Cn.drop_rep < 0.1).mean()), share_drop_rep_ge_1=float((Cn.drop_rep >= 1).mean())), by_type=by,
         s1gap=dict(sealed_S1core_logT_range=[float(GP[GP.set == "S1core_sealed"].logT_min.min()), float(GP[GP.set == "S1core_sealed"].logT_max.max())],
                    sealed_S1core_n_ge_tmin=int(GP[GP.set == "S1core_sealed"].n_ge_tmin.sum()), sealed_S1core_n=int(GP[GP.set == "S1core_sealed"].n.sum()),
                    all_segments_in_m13_m12=int(GP[GP.set == "all"].n_in_m13_m12.sum())),
         bridges=dict(per_segment=dict(n=int(len(BR)), shares=sh(BR.type)), per_fracture_per_path=dict(n=int(len(brf)), shares=sh(brf.type)),
                      per_fracture_per_network=dict(n=int(len(bru)), shares=sh(bru.type))),
         qc=dict(settings=qc.settings(), seeds=SEEDS, tmin=TMIN, tie_log=TIE, long_m=LONG, env=dict(P2N_BC="noflow", OVR_SITESEC="sitesec_v16", IV_T0="refit_v2"),
                 inputs={p: hashlib.sha256(open(os.path.join(EX, p), "rb").read()).hexdigest() for p in ("out/onset_distance_v1.csv", "out/coregap/c_bonds.csv")},
                 note="no flow solved; networks rebuilt (wrapper after setup_env, seg_i/seg_j checked); apertures from out/scen_gk9_v28"))
json.dump(S, open(F_SUM, "x", encoding="utf-8"), indent=1, default=float)
print(json.dumps({k: v for k, v in S.items() if k != "qc"}, indent=1, default=float))
