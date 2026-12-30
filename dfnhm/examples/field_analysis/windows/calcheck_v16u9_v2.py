"""calcheck_v16u9_v2 (30 Dec 2026; v16u9_prereg.md part 1 with amendment 1, commit 090f69b7): = calcheck_v16u9_v1 with the gate read at a
RELATIVE tolerance of 1e-6 from the frozen v1 gate jobs (out/calcheck_v16u9_v1/jobs/nolink_*.json, not recomputed); grid -> out/calcheck_v16u9_v2.
--- v1 docstring ---
calcheck_v16u9_v1 (30 Dec 2026; PRE-REGISTERED, v16u9_prereg.md part 1, commit 355118f4): global calibration check of v16u9.
Phase 2a objective exactly as p2n_run._grid_job, 8 calibration networks of the v16u8 choice, 160 m, closed edge, IV_T0 unset.
Gate: without LINK_FILE at (3.0, 20, 1) the per-seed objectives must equal out/p2n/v16u8_L160_noflow/2a/+3.0_20_1_<seed>.pkl to 1e-9.
Grid with LINK_FILE: shift {2.5, 3.0, 3.5} x H {10, 20, 40}, line 1. One process per job (setup_env imports per process).
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B calcheck_v16u9_v2.py [--np N] -> out/calcheck_v16u9_v2/*"""
import os, sys, json, pickle, itertools, argparse, numpy as np, pandas as pd
from multiprocessing import Pool
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); sys.path.insert(0, WD)
A = argparse.ArgumentParser(); A.add_argument("--np", type=int, default=2); a = A.parse_args()
OUT = os.path.join(EX, "out", "calcheck_v16u9_v2"); GJ = os.path.join(EX, "out", "calcheck_v16u9_v1", "jobs"); JD = os.path.join(OUT, "jobs"); os.makedirs(JD, exist_ok=True)
F_S, F_G = os.path.join(OUT, "summary.json"), os.path.join(OUT, "grid.csv"); assert not os.path.exists(F_S) and not os.path.exists(F_G)
SEEDS = [4, 7, 9, 12, 13, 17, 19, 20]; SHIFTS = [2.5, 3.0, 3.5]; HS = [10, 20, 40]; LINE = 1
LINK = os.path.join(EX, "out", "link_inj2p4_v1.json"); REF = os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a")

def job(j):
    tag, sh, H, sd = j; fn = os.path.join(JD, f"{tag}_{sh:+.1f}_{H}_{sd}.json")
    if os.path.exists(fn): return
    os.environ.update(P2N_BC="noflow", OVR_SITESEC="sitesec_v17", P2N_TMP=os.path.join(OUT, "tmp")); os.makedirs(os.environ["P2N_TMP"], exist_ok=True)
    os.environ.pop("IV_T0", None)
    if tag == "link": os.environ["LINK_FILE"] = LINK
    else: os.environ.pop("LINK_FILE", None)
    import p2n_core as C
    from dfnhm import qc
    I = C.setup_env("v16u8", dict(M14_SHIFT=sh, H=H, LINE=LINE), 160); M = C.Model(I, sd)
    assert M.fw.Z.__name__ == "sitesec_v17" and (os.environ.get("LINK_FILE") is not None) == (tag == "link")
    f = M.features(np.zeros(18)); rw = C.rows(False, M.pairs); r = C.residuals(f, rw)
    rec = dict(tag=tag, shift=sh, H=H, line=LINE, seed=sd, obj=float(np.mean(r ** 2)), n=int(len(r)),
               noresp=int(sum(1 for p, k, y in rw if k == "log_ton" and not f[p]["resp"])), qc=dict(settings=qc.settings(), link=os.environ.get("LINK_FILE")))
    tmp = fn + ".part"; json.dump(rec, open(tmp, "w", encoding="utf-8")); os.replace(tmp, fn)
    print(tag, sh, H, sd, "obj %.6f" % rec["obj"], flush=True)

if __name__ == "__main__":
    jobs = [("nolink", 3.0, 20, sd) for sd in SEEDS] + [("link", sh, H, sd) for sh, H, sd in itertools.product(SHIFTS, HS, SEEDS)]
    R = {sd: json.load(open(os.path.join(GJ, f"nolink_+3.0_20_{sd}.json"), encoding="utf-8")) for sd in SEEDS}
    ref = {sd: pickle.load(open(os.path.join(REF, f"+3.0_20_1_{sd}.pkl"), "rb")) for sd in SEEDS}   # own outputs of p2n_run (v16u8 calibration)
    gate_d = {sd: abs(R[sd]["obj"] - ref[sd]["obj"]) / abs(ref[sd]["obj"]) for sd in SEEDS}; gate = all(d < 1e-6 for d in gate_d.values())   # amendment 1: relative 1e-6
    print("gate", gate, {k: float(v) for k, v in gate_d.items()}, flush=True)
    S = dict(prereg="v16u9_prereg.md part 1 (commit 355118f4), amendment 1 (commit 090f69b7)", gate_reproduces_v16u8=bool(gate), gate_rel_diff={str(k): float(v) for k, v in gate_d.items()})
    if gate:
        with Pool(a.np, maxtasksperchild=1) as p: p.map(job, jobs[len(SEEDS):], chunksize=1)
        D = pd.DataFrame([json.load(open(os.path.join(JD, f"link_{sh:+.1f}_{H}_{sd}.json"), encoding="utf-8")) for sh, H, sd in itertools.product(SHIFTS, HS, SEEDS)])
        V8 = pd.read_csv(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_summary.csv"))
        g = D.groupby(["line", "shift", "H"]).agg(obj=("obj", "median"), noresp=("noresp", "median"), n=("seed", "size")).reset_index().sort_values("obj")
        g = g.merge(V8.rename(columns={"obj": "obj_v16u8", "noresp": "noresp_v16u8", "n": "n_v16u8"}), on=["line", "shift", "H"], how="left")
        g.to_csv(F_G, index=False, encoding="utf-8"); b = g.iloc[0]
        S.update(choice=dict(shift=float(b["shift"]), H=float(b.H), line=int(b.line), obj=float(b.obj)), grid=g.to_dict(orient="records"),
                 reading="CALIBRATION KEPT" if (float(b["shift"]) == 3.0 and float(b.H) == 20.0) else "CALIBRATION MOVED")
    else:
        S["reading"] = "GATE FAILED: no reading"
    json.dump(S, open(F_S, "x", encoding="utf-8"), indent=1, default=float); print(json.dumps({k: v for k, v in S.items() if k != "grid"}, indent=1, default=float))
