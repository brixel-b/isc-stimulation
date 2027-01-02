"""pathmaps_v2 (2 Jan 2027; v16u10_prereg.md stage 1b item 3; audit_c1_v1 A2 and B1) = pathmaps_v1 with:
  1. widest paths on the OPEN graph (dfnhm.paths_graph): a responder joined to the source only through closed segments is DISCONNECTED
     (listed, no bottleneck) instead of getting a closed "bottleneck";
  2. calibration, step-by-step states and networks as arguments (rebuild_io_v2; field-like flags from --fieldlike-file, which is computed on the final states at the same calibration); provenance;
  3. all networks of the states folder (v16u10 option a), each with its field-like flag.
Definitions otherwise as verify_seq_prereg.md P4 / pathmaps_v1. Every pair here joins a stimulated interval to a responder: pair class A.
usage (from dfnhm/examples/field_analysis/windows):
  python3 -I -B pathmaps_v2.py --cal-file <choice.json> --states <step states folder> --fieldlike-file <fieldlike.json> --out <new folder>
Check on C0: connected pairs must give exactly pathmaps_v1's bottlenecks (check_pathmaps_v2.py)."""
import os, sys, json, argparse
import numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); sys.path[:0] = [WD, EX, os.path.dirname(EX), os.path.join(EX, "field_analysis")]
import rebuild_io_v2 as RIO
A = argparse.ArgumentParser(); RIO.add_args(A, need_fieldlike=False); A.add_argument("--fieldlike-file", required=True, help="fieldlike_v2 output for the FINAL states at this calibration"); a = A.parse_args()
FLJ = json.loads(open(RIO._path(a.fieldlike_file), encoding="utf-8").read())
CTX = RIO.Context(a); OUT = str(CTX.out)   # Context checks the states were built at --cal-file
FL = {int(k): v["field_like"] for k, v in FLJ["per_network"].items()}
assert FLJ["cal"] == CTX.cal, (FLJ["cal"], CTX.cal)
for k, v in dict(P2N_BC="noflow", IV_T0="refit_v2", OVR_SITESEC="sitesec_v17", LINK_FILE=os.path.join(EX, "out", "link_inj2p4_v1.json")).items(): os.environ[k] = v
import p2n_core as C
from dfnhm.paths_graph import Forest
I = C.setup_env("v16u8", dict(CTX.cal), 160)
SQ = str(CTX.sdir); ORDER = ["HS2", "HS4", "HS5", "HS3", "HS8", "HS1"]
R4 = pd.read_csv(os.path.join(EX, "out", "hs_monitor_v4", "responses.csv"), encoding="utf-8"); summ = {}
SEEDS = sorted(CTX.networks); assert set(SEEDS) <= set(FL), (sorted(FL), SEEDS)   # all networks of the states folder, each with its flag
for sd in SEEDS:
    M = C.Model(I, sd); fw = M.fw; CTX.check_model(fw); net = fw.m.net; X = np.asarray(net.nodes); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j)
    Zs = np.load(os.path.join(SQ, f"seg_{sd}.npz"), allow_pickle=False); assert np.array_equal(Zs["seg_i"], si); bh = np.asarray(Zs["bh"], bool); mu = fw.m.fluid.mu; rg = fw.m.fluid.rho_g
    FN = list(fw.Z.FNAMES); fid = np.asarray(net.seg_fid); zone = np.asarray(net.fr.zone); isf = np.asarray(net.fr.is_fault, bool)
    zid = np.array([int(zone[fid[e]]) if isf[fid[e]] and 0 <= int(zone[fid[e]]) < len(FN) else -1 for e in range(len(si))])
    lT = lambda b: np.log10(rg * b ** 3 / (12 * mu)); states = ["pre"] + [f"after_{h}" for h in ORDER]; out = dict(seg_i=si, seg_j=sj, nodes=X, bh=bh, zone=zid, fnames=np.array(FN))
    W = {o: int(net.wells[o]) for o in net.wells}; out["well_names"] = np.array(list(W)); out["well_nodes"] = np.array(list(W.values()))
    out["logT_pre"] = lT(Zs["b_pre"]); summ[sd] = dict(field_like=FL[sd])
    for k, h in enumerate(ORDER):
        src = fw.Z.INJ[h]; resp = [o for o in R4[(R4.hs == h) & (R4.cls == "HYDRAULIC")].obs if o in W]
        for tag, stt in (("before", states[k]), ("after", states[k + 1])):
            w = lT(Zs[f"b_{stt}"]); out[f"logT_{h}_{tag}"] = w; F = Forest(si, sj, w, bh)
            used = np.zeros(len(si), bool); bn = {}; disc = []
            for o in resp:
                p = F.path(W[src], W[o])
                if p is None: disc.append(o); continue
                es = [e for e in p if not bh[e]]; used[es] = True; kmin = F.bottleneck(p)
                bn[o] = dict(seg=int(kmin), logT=float(F.w[kmin]), zone=(FN[zid[kmin]] if zid[kmin] >= 0 else "background"))
            out[f"path_{h}_{tag}"] = used; summ[sd][f"{h}_{tag}"] = dict(source=src, responders=resp, bottlenecks=bn, disconnected=disc)
        print(sd, h, {o: (round(summ[sd][f"{h}_before"]["bottlenecks"][o]["logT"], 2) if o in summ[sd][f"{h}_before"]["bottlenecks"] else None,
                          round(summ[sd][f"{h}_after"]["bottlenecks"][o]["logT"], 2), summ[sd][f"{h}_after"]["bottlenecks"][o]["zone"]) for o in summ[sd][f"{h}_after"]["bottlenecks"]},
              "disconnected after:", summ[sd][f"{h}_after"]["disconnected"], flush=True)
    np.savez_compressed(os.path.join(OUT, f"paths_{sd}.npz"), **out)
json.dump(dict(kind="DESCRIPTIVE", rules="verify_seq_prereg.md P4 (definitions) + open-graph paths (audit A2)", per_network=summ,
               provenance=CTX.record(extra_inputs=[os.path.join(EX, "out", "hs_monitor_v4", "responses.csv")])),
          open(os.path.join(OUT, "summary.json"), "x", encoding="utf-8"), indent=1, default=float)
