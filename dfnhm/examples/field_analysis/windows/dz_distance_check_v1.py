"""dz_distance_check_v1 (30 Dec 2026, DESCRIPTIVE; Bernard 02:43 "3 m from the main fault plane sounds way too far"): where do the model's
damage-zone fractures lie relative to their fault core? Distance from each damage fracture's centre to the nearest core trace of its family
(S1, S3), generated fractures (before pruning) and kept ones, in the 9 field-like networks (v16u8, same build as percband), against the
log-derived generator profile excess P21(d) = A exp(-d/beta) (beta 0.64 m S1, 1.02 m S3; v15_prereg.md).
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B dz_distance_check_v1.py -> out/dz_distance_check_v1.json"""
import os, sys, json, numpy as np
from scipy.spatial import cKDTree
for k, v in dict(P2N_BC="noflow", OVR_SITESEC="sitesec_v16", IV_T0="refit_v2").items(): os.environ[k] = v
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); sys.path[:0] = [WD, EX, os.path.dirname(EX)]
JS = os.path.join(EX, "out", "dz_distance_check_v1.json"); assert not os.path.exists(JS)
import p2n_core as C
from dfnhm import qc
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"), encoding="utf-8")); I = C.setup_env("v16u8", CAL, 160)
import concept_model_v15 as CM
CAP = {}; _bn, _bd = CM.build_network, CM.build
def _wn(fr, *a, **k): CAP["fr"] = fr; return _bn(fr, *a, **k)
def _wb(*a, **k): m, info = _bd(*a, **k); CAP["pop"] = np.asarray(info["pop"]); return m, info
CM.build_network, CM.build = _wn, _wb
SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]; BETA = dict(S1=0.64, S3=1.02)
D = {F: dict(gen=[], kept=[], gen_len=[]) for F in BETA}
for sd in SEEDS:
    CAP.clear(); M = C.Model(I, sd); net = M.fw.m.net; fr = CAP["fr"]; xy = np.asarray(fr.xy, float); zone = np.asarray(fr.zone); core = np.asarray(fr.is_fault, bool)
    fam = np.array([M.fw.Z.FNAMES[z][:2] if z >= 0 else "" for z in zone]); kept = np.zeros(len(xy), bool); kept[np.asarray(net.kept)] = True
    cen = (xy[:, :2] + xy[:, 2:]) / 2; lg = np.hypot(*(xy[:, 2:] - xy[:, :2]).T)
    for F in BETA:
        cm = core & (fam == F)
        pts = np.concatenate([xy[i, :2] + np.linspace(0, 1, 4000)[:, None] * (xy[i, 2:] - xy[i, :2]) for i in np.flatnonzero(cm)])
        dm = (zone >= 0) & ~core & (fam == F); d = cKDTree(pts).query(cen[dm])[0]
        D[F]["gen"] += d.tolist(); D[F]["kept"] += d[kept[dm]].tolist(); D[F]["gen_len"] += lg[dm].tolist()
    print(sd, "done", flush=True)
R = dict(qc=dict(settings=qc.settings(), seeds=SEEDS), note="distance = fracture centre to nearest core trace of its family (m)")
for F, b in BETA.items():
    g, k, L = np.array(D[F]["gen"]), np.array(D[F]["kept"]), np.array(D[F]["gen_len"])
    R[F] = dict(beta=b, expected_median_if_exponential=b * np.log(2), expected_p90_if_exponential=b * np.log(10),
                gen=dict(n=len(g), median=float(np.median(g)), p90=float(np.percentile(g, 90)), share_within_1m=float((g <= 1).mean()), share_within_3beta=float((g <= 3 * b).mean()), max=float(g.max())),
                kept=dict(n=len(k), median=float(np.median(k)), p90=float(np.percentile(k, 90)), share_within_1m=float((k <= 1).mean())),
                length=dict(median=float(np.median(L)), p90=float(np.percentile(L, 90))))
json.dump(R, open(JS, "x", encoding="utf-8"), indent=1, default=float); print(json.dumps({F: R[F] for F in BETA}, indent=1, default=float))
