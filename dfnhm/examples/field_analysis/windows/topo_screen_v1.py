"""Topology screen (23 Dec 2026; DESCRIPTIVE; rule decided by Bernard 13:25 for future registrations): a network is used if at most 2
field-responding pairs (pre-stimulation status RESPONDS, in the 2D section) have no flow path at all between the source and observation
intervals, through flowing segments (log T > -14, i.e. excluding the impermeable sealed fractures of v15 at -15), whatever their T.
Applied after the fact to the step-2 geometries and the v16 pre-check variants, seeds 27-50, 80 m domain (pruning as in the model).
Variants: mb, v15 (sealed impermeable), L8/L16/L32 (v16 at log-target intensity), U8/U16 (v16 upper-bound intensity; U8 = v16u8).
T is taken at the M-B prior centre (multipliers 0); it only decides which segments flow (sealed in v15), so the result is T-independent.
usage (from dfnhm/examples/field_analysis/windows): python3 topo_screen_v1.py <variant> -> out/topo_screen_v1/<variant>.json"""
import os, sys, json, numpy as np
VAR = sys.argv[1]
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); sys.path[:0] = [WD, EX, os.path.dirname(EX)]
OUT = os.path.join(EX, "out", "topo_screen_v1"); os.makedirs(OUT, exist_ok=True); FN = os.path.join(OUT, f"{VAR}.json"); assert not os.path.exists(FN)
EXTRA = {"mb": {}, "v15": dict(GEN="v15", SEALED_IMP="1")}.get(VAR) if VAR in ("mb", "v15") else dict(GEN="v15", SEALED_IMP="0", DZ_LMAX=VAR[1:])
if VAR.startswith("U"): EXTRA.update(V15_BG_P21="0.818", V15_DZ_PEAK_S1="1.723", V15_DZ_PEAK_S3="2.757")
os.environ.update(EXTRA)
import p2n_core as C
cal = json.load(open(os.path.join(EX, "out", "p2n", "mb", "2a_choice.json")))
I = C.setup_env("mb" if VAR == "mb" else "v15", cal, 80); os.environ.update(EXTRA)
from scipy.sparse import coo_matrix; from scipy.sparse.csgraph import connected_components
res = dict(variant=VAR, env=EXTRA, rule="<= 2 responding pairs without a flow path", seeds={})
for sd in range(27, 51):
    M = C.Model(I, sd); fw = M.fw; net = fw.m.net
    import concept_model_v15 as CM, sitesec_v15 as SS
    assert CM.GEN == ("v13" if VAR == "mb" else "v15") and SS.SEALED_IMP == (VAR == "v15")
    b, _ = fw.properties(np.zeros(9), np.zeros(9), 0.0); lT = np.log10(fw.m.fluid.rho_g * b ** 3 / (12 * fw.m.fluid.mu))
    k = lT > -14; si, sj = np.asarray(net.seg_i)[k], np.asarray(net.seg_j)[k]; nn = len(net.nodes)
    _, lab = connected_components(coo_matrix((np.ones(len(si)), (si, sj)), shape=(nn, nn)), directed=False)
    resp = set(zip(C.P.source[C.P.pre_3 == "RESPONDS"], C.P.obs[C.P.pre_3 == "RESPONDS"]))
    pr = [p for p in M.pairs if p in resp]; held = {(s, o) for s, o in M.pairs if f"{s}>{o}" in C.HELDOUT} if hasattr(C, "HELDOUT") else set()
    disc = [f"{s}>{o}" for s, o in pr if lab[net.wells[s]] != lab[net.wells[o]]]
    res["seeds"][sd] = dict(n_responding=len(pr), disconnected=disc, n_disconnected=len(disc), passes=len(disc) <= 2)
    print(VAR, sd, "responding", len(pr), "disconnected", len(disc), disc[:4], flush=True)
res["n_pass"] = int(sum(v["passes"] for v in res["seeds"].values())); res["pass_seeds"] = [s for s, v in res["seeds"].items() if v["passes"]]
json.dump(res, open(FN, "x"), indent=1); print(VAR, "PASS", res["n_pass"], "of 24", res["pass_seeds"])
