"""critlink_v16u9_v1 (30 Dec 2026; DESCRIPTIVE, v16u9 first look) = critlink_v1 on the v16u9 networks (sitesec_v17 + LINK_FILE, apertures
out/scen_gk9_v29_link); adds the flags fixed_link (critical bond on the inj2p4 linking fracture) and link_on_path.
--- critlink_v1 docstring ---
critlink_v1 (30 Dec 2026, 04:20; DESCRIPTIVE; Bernard 04:14: "critical bonds lie on fault cores or, for S3 at least, also on linking
fractures connecting the two sub-parallel cores S3.1 and S3.2"). Tests that statement on the critical bonds of the field pairs before
stimulation (state pre, same graph and bottleneck rule as onsetscale_c / coregap BASE / critsharp_v1; MST ties as there). No flow solved.
Class of the fracture carrying each critical bond, by the fault cores it intersects (shares a network node with):
  core:<name> (bond on a core segment); link:S3.1-S3.2; link:S1-S3; link:S1-S1 (two S1 cores); touch:<core> (one core only);
  borehole; free (no core). Also for each class: the share of cut bonds (no by-pass; from critsharp_v1) and the by-pass drop.
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B critlink_v16u9_v1.py -> out/critlink_v16u9_v1/*"""
import os, sys, json, hashlib, numpy as np, pandas as pd, networkx as nx
for k, v in dict(P2N_BC="noflow", OVR_SITESEC="sitesec_v17", IV_T0="refit_v2", LINK_FILE=os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "out", "link_inj2p4_v1.json")).items(): os.environ[k] = v
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); sys.path[:0] = [WD, EX, os.path.dirname(EX)]
OUT = os.path.join(EX, "out", "critlink_v16u9_v1"); os.makedirs(OUT, exist_ok=True)
F_P, F_S = os.path.join(OUT, "bonds.csv"), os.path.join(OUT, "summary.json")
for f in (F_P, F_S): assert not os.path.exists(f), f
import p2n_core as C
from dfnhm import qc
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"), encoding="utf-8")); I = C.setup_env("v16u8", CAL, 160)
import concept_model_v15 as CM          # wrapper installed after setup_env (onsetscale fix 1)
CAP = {}; _bd = CM.build
def _wb(*a, **k): m, info = _bd(*a, **k); CAP["pop"] = np.asarray(info["pop"]); return m, info
CM.build = _wb
SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]; TMIN = 1e-14
ON = pd.read_csv(os.path.join(EX, "out", "onset_distance_v1.csv"), encoding="utf-8")
ONP = ON[(ON.campaign == "before") & np.isfinite(ON.t_field) & (ON.t_field > 0)][["source", "obs"]].drop_duplicates()

rows = []
for sd in SEEDS:
    CAP.clear(); M = C.Model(I, sd); fw = M.fw; net = fw.m.net; si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j)
    Z = np.load(os.path.join(EX, "out", "scen_gk9_v29_link", "v16u8", f"seg_{sd}.npz"))
    assert np.array_equal(Z["seg_i"], si) and np.array_equal(Z["seg_j"], sj), "network differs from scen_gk9_v28"
    pop = CAP["pop"]; fid = np.asarray(net.seg_fid); zone = np.asarray(net.fr.zone)
    T = float(Z["rho_g"]) * Z["b_pre"] ** 3 / (12 * float(Z["mu"])); lw = np.log10(np.maximum(T, 1e-300))
    corename = {f: fw.Z.FNAMES[zone[f]] for f in np.unique(fid) if str(pop[f]) == "core"}
    LKXY = np.asarray(json.load(open(os.environ['LINK_FILE'], encoding='utf-8'))['pieces'][0]['xy']) + np.r_[fw.Z.SHIFT, fw.Z.SHIFT]
    LINKF = int(np.argmin(np.abs(np.asarray(net.fr.xy, float) - LKXY[None, :]).max(1)))
    cnodes = {}
    for f, nm in corename.items():
        m = fid == f; cnodes.setdefault(nm, set()).update(si[m].tolist() + sj[m].tolist())
    G = nx.Graph()
    for e in np.flatnonzero(T >= TMIN):
        a, b = int(si[e]), int(sj[e])
        if a != b and (not G.has_edge(a, b) or T[e] > G[a][b]["T"]): G.add_edge(a, b, T=float(T[e]), seg=int(e))
    Tm = nx.maximum_spanning_tree(G, weight="T"); comp = {v: k for k, cs in enumerate(nx.connected_components(Tm)) for v in cs}
    for s_name, o_name in zip(ONP.source, ONP.obs):
        if s_name not in net.wells or o_name not in net.wells: continue
        s, t = int(net.wells[s_name]), int(net.wells[o_name])
        if s not in comp or t not in comp or comp[s] != comp[t]: continue
        p = nx.shortest_path(Tm, s, t); es = [Tm[a][b]["seg"] for a, b in zip(p[:-1], p[1:])]
        k = min(es, key=lambda e: (round(float(lw[e]), 9), e)); f = int(fid[k]); pp = str(pop[f])
        if pp == "core": cls, touched = f"core:{corename[f]}", [corename[f]]
        else:
            m = fid == f; nn = set(si[m].tolist() + sj[m].tolist()); touched = sorted(n for n, cs in cnodes.items() if nn & cs)
            fams = sorted({x[:2] for x in touched})
            if pp == "borehole": cls = "borehole"
            elif {"S3.1", "S3.2"} <= set(touched): cls = "link:S3.1-S3.2"
            elif fams == ["S1", "S3"]: cls = "link:S1-S3"
            elif len([x for x in touched if x[:2] == "S1"]) >= 2: cls = "link:S1-S1"
            elif len(touched) == 1: cls = f"touch:{touched[0]}"
            else: cls = "free"
        rows.append(dict(seed=sd, source=s_name, obs=o_name, seg=int(k), pop=pp, cls=cls, touched=";".join(touched), logT=float(lw[k]), fixed_link=bool(f == LINKF), link_on_path=bool(any(int(fid[e]) == LINKF for e in es))))
    print(sd, "done", flush=True)
D = pd.DataFrame(rows)
D.to_csv(F_P, index=False, encoding="utf-8"); n = len(D)
by = {c: dict(n=int(len(g)), share=float(len(g) / n), n_networks=int(g.seed.nunique())) for c, g in D.groupby("cls")}
s3core = D.cls.str.startswith("core:S3").sum(); s3link = (D.cls == "link:S3.1-S3.2").sum()
inj = D[(D.source == "inj2p4") | (D.obs == "inj2p4")]
extra = dict(n_fixed_link_bonds=int(D.fixed_link.sum()), share_fixed_link=float(D.fixed_link.mean()), share_paths_using_link=float(D.link_on_path.mean()),
             inj2p4_pairs=dict(n=int(len(inj)), classes=inj.cls.value_counts().to_dict(), share_paths_using_link=float(inj.link_on_path.mean()) if len(inj) else None,
                               n_fixed_link_bonds=int(inj.fixed_link.sum())))
S = dict(kind="DESCRIPTIVE (v16u9 first look)", n=n, **extra,
         classes=by, share_core=float(D.cls.str.startswith("core:").sum() / n), share_S3_core=float(s3core / n), share_S3_link=float(s3link / n),
         share_core_or_S3_link=float((D.cls.str.startswith("core:") | (D.cls == "link:S3.1-S3.2")).sum() / n),
         share_core_or_any_link=float((D.cls.str.startswith("core:") | D.cls.str.startswith("link:")).sum() / n),
         qc=dict(settings=qc.settings(), seeds=SEEDS, tmin=TMIN, env=dict(P2N_BC="noflow", OVR_SITESEC="sitesec_v17", IV_T0="refit_v2", LINK_FILE=os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "out", "link_inj2p4_v1.json")),
                 inputs={p: hashlib.sha256(open(os.path.join(EX, p), "rb").read()).hexdigest() for p in ("out/onset_distance_v1.csv", "out/link_inj2p4_v1.json")},
                 note="no flow solved; MST ties as onsetscale_c (insertion order), see audit 30 Dec item 2"))
json.dump(S, open(F_S, "x", encoding="utf-8"), indent=1, default=float)
print(json.dumps({k: v for k, v in S.items() if k != "qc"}, indent=1, default=float))
