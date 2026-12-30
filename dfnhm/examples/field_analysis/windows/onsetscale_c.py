"""onsetscale_c (30 Dec 2026; PRE-REGISTERED, field_analysis/onset/onsetscale_prereg.md part C, commit 41469a67): fracture type of critical
bonds and K9o2 bridges, and percolation parameter per population, on the 9 field-like networks (v16u8, 160 m). No flow solved.
Networks rebuilt as critbond_v2 (same environment); concept_model_v15.build is wrapped only to read info['pop'] and the generated fractures.
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B onsetscale_c.py -> out/onsetscale/c_critbond.csv, c_summary.json, c_perc.json"""
import os, sys, json, hashlib, numpy as np, pandas as pd, networkx as nx
for k, v in dict(P2N_BC="noflow", OVR_SITESEC="sitesec_v16", IV_T0="refit_v2").items(): os.environ[k] = v
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); sys.path[:0] = [WD, EX, os.path.dirname(EX)]
OUT = os.path.join(EX, "out", "onsetscale"); os.makedirs(OUT, exist_ok=True)
CSV, JS, JP = (os.path.join(OUT, f) for f in ("c_critbond.csv", "c_summary.json", "c_perc.json"))
for f in (CSV, JS, JP): assert not os.path.exists(f)
import p2n_core as C
from dfnhm import qc
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"), encoding="utf-8")); I = C.setup_env("v16u8", CAL, 160)
# Fix 30 Dec 02:20 (before any part-C output): wrap only after setup_env, as prune_check_v1; wrapping before it built a different network
import concept_model_v15 as CM
CAP = {}
_bn, _bd = CM.build_network, CM.build
def _wn(fr, *a, **k): CAP["fr_gen"] = fr; return _bn(fr, *a, **k)
def _wb(*a, **k): m, info = _bd(*a, **k); CAP["pop"] = np.asarray(info["pop"]); return m, info
CM.build_network, CM.build = _wn, _wb
SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]; LONG = 8.0; BETA = dict(S1=0.64, S3=1.02)
ON = pd.read_csv(os.path.join(EX, "out", "onset_distance_v1.csv"), encoding="utf-8")
ONP = ON[(ON.campaign == "before") & np.isfinite(ON.t_field) & (ON.t_field > 0)][["source", "obs"]].drop_duplicates()

def graph(Tk, si, sj, tmin=1e-14):
    G = nx.Graph()
    for e in np.flatnonzero(Tk >= tmin):
        a, b = int(si[e]), int(sj[e])
        if a != b and (not G.has_edge(a, b) or Tk[e] > G[a][b]["T"]): G.add_edge(a, b, T=float(Tk[e]), seg=int(e))
    return G
def widest(G, s, t, Tk):
    Tm = nx.maximum_spanning_tree(G, weight="T"); p = nx.shortest_path(Tm, s, t); es = [Tm[a][b]["seg"] for a, b in zip(p[:-1], p[1:])]
    return es, min(es, key=lambda e: (round(float(np.log10(Tk[e])), 9), e))

rows, perc = [], {}
for sd in SEEDS:
    CAP.clear(); M = C.Model(I, sd); fw = M.fw; net = fw.m.net; si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j)
    pop = CAP["pop"]; fid = np.asarray(net.seg_fid); flen = np.asarray(net.fr.length, float)
    assert len(pop) == len(flen), (len(pop), len(flen))
    def cls(e):
        p = str(pop[fid[e]]); L = float(flen[fid[e]])
        return ("background-long" if L >= LONG else "background-short") if p == "background" else p, L
    Z = np.load(os.path.join(EX, "out", "scen_gk9_v28", "v16u8", f"seg_{sd}.npz")); bh = np.asarray(fw.S["bh"], bool)
    assert len(Z["b_pre"]) == len(si) and np.array_equal(Z["seg_i"], si) and np.array_equal(Z["seg_j"], sj), "network differs from scen_gk9_v28"
    R = json.load(open(os.path.join(EX, "out", "scen_gk9_v28", "v16u8", f"r{sd}.json"), encoding="utf-8"))
    T = {k: fw.m.fluid.rho_g * Z[f"b_{k}"] ** 3 / (12 * fw.m.fluid.mu) for k in ("pre", "GK9o2m")}
    br = ((np.log10(Z["b_K9o2"]) - np.log10(Z["b_pre"])) > 0.3) & ~bh; G0, G1 = graph(T["pre"], si, sj), graph(T["GK9o2m"], si, sj)
    # (a) stimulated interval -> bridge target (critbond_v2 pairs)
    for hs, kv in R["k9"].items():
        if not kv.get("target"): continue
        s, t = int(net.wells[fw.Z.INJ[hs]]), int(net.wells[kv["target"]])
        e1, k1 = widest(G1, s, t, T["GK9o2m"]); c1, l1 = cls(k1)
        rec = dict(set="a", seed=sd, hs=hs, source=fw.Z.INJ[hs], obs=kv["target"], crit_after=c1, crit_after_len=l1,
                   bridges_on_path=";".join(f"{cls(e)[0]}:{cls(e)[1]:.1f}" for e in e1 if br[e]))
        if s in G0 and t in G0 and nx.has_path(G0, s, t):
            e0, k0 = widest(G0, s, t, T["pre"]); c0, l0 = cls(k0); rec.update(crit_before=c0, crit_before_len=l0)
        rows.append(rec)
    # (b) field pairs with an onset before stimulation
    for s_name, o_name in zip(ONP.source, ONP.obs):
        if s_name not in net.wells or o_name not in net.wells: continue
        s, t = int(net.wells[s_name]), int(net.wells[o_name])
        if not (s in G0 and t in G0 and nx.has_path(G0, s, t)): rows.append(dict(set="b", seed=sd, source=s_name, obs=o_name, crit_before="not connected")); continue
        e0, k0 = widest(G0, s, t, T["pre"]); c0, l0 = cls(k0); rows.append(dict(set="b", seed=sd, source=s_name, obs=o_name, crit_before=c0, crit_before_len=l0))
    # C3 percolation parameter
    fr = CAP["fr_gen"]; xy = np.asarray(fr.xy, float); L = float(fw.Z.L); zone = np.asarray(fr.zone); core = np.asarray(fr.is_fault, bool)
    a, b = xy[:, :2], xy[:, 2:]; lg = np.hypot(*(b - a).T)
    # clip to domain by sampling
    def clipped_len(i, n=200):
        t = np.linspace(0, 1, n); P = a[i] + t[:, None] * (b[i] - a[i]); ins = (P[:, 0] >= 0) & (P[:, 0] <= L) & (P[:, 1] >= 0) & (P[:, 1] <= L)
        return lg[i] * ins.mean()
    lc = np.array([clipped_len(i) for i in range(len(xy))]); cen = (a + b) / 2
    fam = np.array([fw.Z.FNAMES[z][:2] if z >= 0 else "" for z in zone])
    # generated population labels are per kept fracture only; classify generated fractures by zone/core: core = is_fault; damage = zone >= 0 & not core & not borehole-like
    bhg = np.zeros(len(xy), bool); bhg[np.asarray(net.kept)[pop == "borehole"]] = True   # borehole fractures (always kept) excluded
    nb = (zone < 0) & ~core & ~bhg
    P = dict(background=float(np.sum(lc[nb] ** 2) / L ** 2))
    from scipy.spatial import cKDTree
    for F in ("S1", "S3"):
        cm = core & (fam == F); cl = float(lc[cm].sum())
        pts = np.concatenate([a[i] + np.linspace(0, 1, 400)[:, None] * (b[i] - a[i]) for i in np.flatnonzero(cm)]); d = cKDTree(pts).query(cen)[0]
        dm = (zone >= 0) & ~core & (fam == F) & (d <= 3 * BETA[F])
        P[f"damage_{F}"] = float(np.sum(lc[dm] ** 2) / (cl * 6 * BETA[F])) if cl > 0 else None
        P[f"core_length_{F}"] = cl; P[f"n_damage_{F}"] = int(dm.sum())
    P["n_background"] = int(nb.sum()); perc[sd] = P
    print(sd, "done", P, flush=True)

D = pd.DataFrame(rows); D.to_csv(CSV, index=False, encoding="utf-8")
def shares(col, sub):
    v = sub[col].dropna(); v = v[v != "not connected"]; c = v.value_counts(); n = int(len(v))
    sh = {k: float(x / n) for k, x in c.items()} if n else {}
    small = sh.get("damage", 0) + sh.get("background-short", 0)
    rd = "LONG-FRACTURE CONTROL" if n and c.idxmax() == "background-long" else ("SMALL-FRACTURE CONTROL" if small > 0.5 else "MIXED")
    nets = {k: int(sub[sub[col] == k].seed.nunique()) for k in c.index}
    return dict(n=n, counts={k: int(x) for k, x in c.items()}, shares=sh, n_networks=nets, reading=rd)
A, Bb = D[D.set == "a"], D[D.set == "b"]
brl = [x.split(":")[0] for s in A.bridges_on_path.dropna() for x in s.split(";") if x]
bc = pd.Series(brl).value_counts() if brl else pd.Series(dtype=int); nbr = int(len(brl))
bsh = {k: float(x / nbr) for k, x in bc.items()} if nbr else {}
brd = "LONG-FRACTURE CONTROL" if nbr and bc.idxmax() == "background-long" else ("SMALL-FRACTURE CONTROL" if bsh.get("damage", 0) + bsh.get("background-short", 0) > 0.5 else "MIXED")
S = dict(prereg="onsetscale_prereg.md (commit 41469a67)", qc=dict(settings=qc.settings(), seeds=SEEDS, long_m=LONG, env=dict(P2N_BC="noflow", OVR_SITESEC="sitesec_v16", IV_T0="refit_v2"),
         note="no flow solved; networks rebuilt; segment apertures from out/scen_gk9_v28"),
         C1b_field_pairs_before=shares("crit_before", Bb), C1b_not_connected=int((Bb.crit_before == "not connected").sum()),
         C1a_before=shares("crit_before", A), C1a_after=shares("crit_after", A),
         C2_bridges=dict(n=nbr, counts={k: int(x) for k, x in bc.items()}, shares=bsh, reading=brd),
         C1b_median_len_by_class={k: float(g.crit_before_len.median()) for k, g in Bb[Bb.crit_before != "not connected"].groupby("crit_before")})
json.dump(S, open(JS, "x", encoding="utf-8"), indent=1, default=float)
PS = dict(prereg=S["prereg"], qc=S["qc"], p_c_isotropic_2d=5.6, per_network=perc,
          median={k: float(np.median([perc[s][k] for s in SEEDS if perc[s].get(k) is not None])) for k in ("background", "damage_S1", "damage_S3")})
json.dump(PS, open(JP, "x", encoding="utf-8"), indent=1, default=float)
print(json.dumps(S, indent=1, default=float)); print(json.dumps(PS["median"], indent=1))
