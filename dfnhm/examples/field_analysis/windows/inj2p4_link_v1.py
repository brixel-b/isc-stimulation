"""inj2p4_link_v1 (30 Dec 2026, 04:25; DESCRIPTIVE; Bernard 04:15: "inj2p4 is precisely intersecting and injecting from a linking fracture"):
in each of the 9 networks, which fractures meet the inj2p4 interval node (and lie within 2 m of it, R_INT), and do they link S3.1 and S3.2?
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B inj2p4_link_v1.py -> out/inj2p4_link_v1/*"""
import os, sys, json, numpy as np, pandas as pd
for k, v in dict(P2N_BC="noflow", OVR_SITESEC="sitesec_v16", IV_T0="refit_v2").items(): os.environ[k] = v
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); sys.path[:0] = [WD, EX, os.path.dirname(EX)]
OUT = os.path.join(EX, "out", "inj2p4_link_v1"); os.makedirs(OUT, exist_ok=True); F = os.path.join(OUT, "fractures.csv"); FS = os.path.join(OUT, "summary.json")
for f in (F, FS): assert not os.path.exists(f), f
import p2n_core as C
from dfnhm import qc
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"), encoding="utf-8")); I = C.setup_env("v16u8", CAL, 160)
import concept_model_v15 as CM
CAP = {}; _bd = CM.build
def _wb(*a, **k): m, info = _bd(*a, **k); CAP["pop"] = np.asarray(info["pop"]); return m, info
CM.build = _wb
SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]; W = "inj2p4"; RINT = 2.0
rows = []
for sd in SEEDS:
    CAP.clear(); M = C.Model(I, sd); fw = M.fw; net = fw.m.net; si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j)
    Z = np.load(os.path.join(EX, "out", "scen_gk9_v28", "v16u8", f"seg_{sd}.npz"))
    assert np.array_equal(Z["seg_i"], si) and np.array_equal(Z["seg_j"], sj)
    pop = CAP["pop"]; fid = np.asarray(net.seg_fid); zone = np.asarray(net.fr.zone); nodes = np.asarray(net.nodes, float)
    T = float(Z["rho_g"]) * Z["b_pre"] ** 3 / (12 * float(Z["mu"]))
    cn = {}
    for f in np.unique(fid):
        if str(pop[f]) == "core": m = fid == f; cn.setdefault(fw.Z.FNAMES[zone[f]], set()).update(si[m].tolist() + sj[m].tolist())
    w = int(net.wells[W]); mid = 0.5 * (nodes[si] + nodes[sj]); d = np.hypot(*(mid - nodes[w]).T)
    at_node = set(fid[(si == w) | (sj == w)].tolist()); near = set(fid[d <= RINT].tolist())
    for f in sorted(near | at_node):
        m = fid == f; nn = set(si[m].tolist() + sj[m].tolist()); touched = sorted(k for k, s in cn.items() if nn & s)
        rows.append(dict(seed=sd, fid=int(f), pop=str(pop[f]), core=fw.Z.FNAMES[zone[f]] if str(pop[f]) == "core" else "", meets_node=f in at_node,
                         length=float(net.fr.length[f]), touched=";".join(touched), links_S3=("S3.1" in touched and "S3.2" in touched) and str(pop[f]) != "core",
                         logT_med=float(np.median(np.log10(T[m])))))
    print(sd, "done", flush=True)
D = pd.DataFrame(rows); D.to_csv(F, index=False, encoding="utf-8")
S = dict(kind="DESCRIPTIVE (Bernard 04:15)", well=W, r_int=RINT,
         networks_with_S3_link_at_node=int(D[D.meets_node & D.links_S3].seed.nunique()), networks_with_S3_link_within_2m=int(D[D.links_S3].seed.nunique()),
         per_network={str(sd): dict(at_node=";".join(f"{r.pop}{':'+r.core if r.core else ''}:{r.length:.1f}m[{r.touched}]" for r in g[g.meets_node].itertuples()),
                                    links_within_2m=int(g.links_S3.sum())) for sd, g in D.groupby("seed")},
         qc=dict(settings=qc.settings(), seeds=SEEDS, note="no flow solved"))
json.dump(S, open(FS, "x", encoding="utf-8"), indent=1, default=float); print(json.dumps({k: v for k, v in S.items() if k != "qc"}, indent=1))
