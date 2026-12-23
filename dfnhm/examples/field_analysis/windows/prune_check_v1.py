"""Pruning check (23 Dec 2026; DESCRIPTIVE). concept_model_v15.build calls build_network(..., prune=True): fracture clusters touching neither
the domain edge nor a packed interval are dropped. Here, for the v16 generator (GEN v15, SEALED_IMP 0, damage-zone lmax 8 m = v15 default)
and the M-B generator (GEN v13), seeds 27-50 at 80 m, the in-section intensity P21 of OPEN (non-sealed) fractures against distance to the
nearest S1 / S3 core is computed (same bins and same classification as fig_generator_vs_logs_v1) for
  gen   : every generated fracture (clipped to the domain), before pruning
  kept  : fractures kept in the flow network
and compared with the logs: total open P21 (dz_fit in_section_P21 profile) and the part carried by fractures >= lmin that the v15
generator targets (truncation correction l0 = 0.15 m: peaks S1 1.037, S3 1.541, background 0.681).
usage (from dfnhm/examples/field_analysis/windows): python3 prune_check_v1.py <mb|v16> -> out/prune_check_v1/<model>.json"""
import os, sys, json, numpy as np
MODEL = sys.argv[1]
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); sys.path[:0] = [WD, EX, os.path.dirname(EX)]
OUT = os.path.join(EX, "out", "prune_check_v1"); os.makedirs(OUT, exist_ok=True); FN = os.environ.get("PC_OUT", os.path.join(OUT, f"{MODEL}.json")); assert not os.path.exists(FN)
EXTRA = {} if MODEL == "mb" else dict(GEN="v15", SEALED_IMP="0"); os.environ.update(EXTRA)
import p2n_core as C
I = C.setup_env("mb" if MODEL == "mb" else "v15", dict(M14_SHIFT=2.5, H=40.0, LINE=1), 80); os.environ.update(EXTRA)
import concept_model_v15 as CM
assert CM.GEN == ("v13" if MODEL == "mb" else "v15")
CAP = {}
_bn = CM.build_network
def _wrap(fr, *a, **k):
    CAP["fr"] = fr; net = _bn(fr, *a, **k); CAP["net"] = net; return net
CM.build_network = _wrap
_bd = CM.build
def _wrapb(*a, **k):
    m, info = _bd(*a, **k); CAP["pop"] = np.asarray(info["pop"]); return m, info
CM.build = _wrapb
from scipy.spatial import cKDTree
EDGES = [0.0, 0.5, 1.0, 2.0, 3.0, 5.0, 8.0, 12.0, 20.0]; DS = 0.05; res = dict(model=MODEL, env=EXTRA, seeds={})
for sd in [int(v) for v in os.environ.get("PC_SEEDS", "").split(",") if v] or range(27, 51):
    CAP.clear(); fw = I.Forward(sd); fr, net = CAP["fr"], CAP["net"]; L = float(fw.Z.L)
    xy = np.asarray(fr.xy, float); core = np.asarray(fr.is_fault, bool); sealed = np.asarray(fr.sealed, bool); zone = np.asarray(fr.zone)
    kept = np.zeros(len(xy), bool); kept[np.asarray(net.kept)] = True
    pop = CAP["pop"]; kid = np.asarray(net.kept); assert len(pop) == len(kid), (len(pop), len(kid))
    bhf = np.zeros(len(xy), bool); bhf[kid] = pop == "borehole"          # info['pop'] is per kept fracture; borehole fractures are always kept
    # sample every fracture at DS
    P, F = [], []
    for i in range(len(xy)):
        a, b = xy[i, :2], xy[i, 2:]; n = max(1, int(np.ceil(np.hypot(*(b - a)) / DS))); t = (np.arange(n) + 0.5) / n
        P.append(a + t[:, None] * (b - a)); F.append(np.full(n, i))
    P = np.concatenate(P); F = np.concatenate(F); dl = np.array([np.hypot(*(xy[i, 2:] - xy[i, :2])) / max(1, int(np.ceil(np.hypot(*(xy[i, 2:] - xy[i, :2])) / DS))) for i in range(len(xy))])[F]
    ins = (P[:, 0] >= 0) & (P[:, 0] <= L) & (P[:, 1] >= 0) & (P[:, 1] <= L)
    fam_core = {}
    for fam in ("S1", "S3"):
        cf = core & np.array([(z >= 0) and fw.Z.FNAMES[z][:2] == fam for z in zone]); fam_core[fam] = cKDTree(P[np.isin(F, np.where(cf)[0])])
    d = {fam: fam_core[fam].query(P)[0] for fam in ("S1", "S3")}; near = np.where(d["S1"] <= d["S3"], "S1", "S3"); dmin = np.minimum(d["S1"], d["S3"])
    g = np.stack(np.meshgrid(np.arange(0, L, 0.25) + 0.125, np.arange(0, L, 0.25) + 0.125), -1).reshape(-1, 2)
    gd = {fam: fam_core[fam].query(g)[0] for fam in ("S1", "S3")}; gnear = np.where(gd["S1"] <= gd["S3"], "S1", "S3"); gmin = np.minimum(gd["S1"], gd["S3"])
    base = ins & ~core[F] & (True if os.environ.get("PC_ALL") == "1" else ~sealed[F]) & ~bhf[F]; S = {}   # PC_ALL=1: sealed counted too (v16: they carry flow)
    for lab, m0 in (("gen", base), ("kept", base & kept[F])):
        for fam in ("S1", "S3"):
            S[f"{lab}_{fam}"] = [float(dl[m0 & (near == fam) & (dmin >= a) & (dmin < b)].sum() / (np.sum((gnear == fam) & (gmin >= a) & (gmin < b)) * 0.0625)) for a, b in zip(EDGES[:-1], EDGES[1:])]
        S[f"{lab}_far"] = float(dl[m0 & (dmin > 8)].sum() / (np.sum(gmin > 8) * 0.0625))
    S["kept_length_share"] = float(dl[base & kept[F]].sum() / dl[base].sum()); res["seeds"][sd] = S
    print(sd, "kept share", round(S["kept_length_share"], 3), "S3 0-0.5", round(S["gen_S3"][0], 2), round(S["kept_S3"][0], 2), "far", round(S["gen_far"], 2), round(S["kept_far"], 2), flush=True)
json.dump(res, open(FN, "x"), indent=1)
