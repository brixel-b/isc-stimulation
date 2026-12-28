"""qc_fieldlike_v1 (28 Dec 2026, DESCRIPTIVE check for the modelling v3 doc): transient mass balance (dfnhm.qc.transient_qc, threshold
1e-5) of the 9 field-like networks in states pre' and GK9o (out/scen_v27_store), closed edge, field rates, sources INJ1-1, INJ1-4,
INJ2-4, PRP1-2, time grid fw.grid(1, t*, 12) as the scenario runs. The current scenario scripts do not store QC; this checks them.
usage (from dfnhm/examples): python3 field_analysis/windows/qc_fieldlike_v1.py -> out/qc_fieldlike_v1.json"""
import os, sys, json, numpy as np
EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); WD = os.path.join(EX, "field_analysis", "windows")
os.environ["P2N_BC"] = "noflow"; sys.path[:0] = [WD, EX, os.path.dirname(EX), os.path.join(EX, "field_analysis")]
FN = os.path.join(EX, "out", "qc_fieldlike_v1.json"); assert not os.path.exists(FN)
import p2n_core as C
from dfnhm.model import LinearTransient
from dfnhm.qc import transient_qc, TOL_MASS
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"), encoding="utf-8")); I = C.setup_env("v16u8", CAL, 160)
out = []
for sd in [27, 59, 87, 194, 199, 202, 218, 231, 247]:
    M = C.Model(I, sd); fw = M.fw; net = fw.m.net; Z = np.load(os.path.join(EX, "out", "scen_v27_store", "v16u8", f"seg_{sd}.npz"))
    for st, b, s, post in (("pre", Z["b_pre"], Z["s_pre"], 0), ("GK9o", Z["b_GK9o"], Z["s_GK9o"], 1)):
        lt = LinearTransient(fw.m, b=b, s=s)
        for src in ("inj1p1", "inj1p4", "inj2p4", "prp1p2"):
            q0, q1, tst = fw.src[src]; Q = fw.PD.FAC * (q1 if post else q0) * fw.PD.MLMIN / fw.cc.H
            r = transient_qc(lt, np.asarray(fw.grid(1.0, tst, 12)), {int(net.wells[src]): Q}); r.update(seed=sd, state=st, src=src, n_drained=int(len(fw.m.net.outer_nodes))); out.append(r)
    print(sd, max(o["rel_mass_error"] for o in out if o["seed"] == sd), flush=True)
json.dump(dict(tol=TOL_MASS, runs=out, max_rel_mass_error=max(o["rel_mass_error"] for o in out), all_ok=all(o["ok"] for o in out)), open(FN, "x", encoding="utf-8"), indent=1, default=float)
print("max", max(o["rel_mass_error"] for o in out), "all ok", all(o["ok"] for o in out), "drained nodes", out[0]["n_drained"])
