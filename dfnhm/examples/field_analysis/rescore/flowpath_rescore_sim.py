"""Flow-path test (FP), cross-hole rescoring of the gain-matched states, SIMULATION step (flowpath_prereg.md, tag flowpath-prereg-20261222).
Copy of rescore_ext_sim.py (same networks, pairs, rates, record lengths, Phase 3 code paths) with the states PRE and the full-sequence
gain-matched states G and GE, whose increments are read from out/flowpath/sim/<model>_r<seed>_inc.npz (written by flowpath_sim.py).
usage (from dfnhm/examples): python3 field_analysis/rescore/flowpath_rescore_sim.py mb|v15 <seed>  -> out/flowpath/rescore/sim/<model>_r<seed>.npz"""
import os, sys, json, numpy as np, pandas as pd
from scipy.spatial import cKDTree
MODEL, SEED = sys.argv[1], int(sys.argv[2]); EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
sys.path.insert(0, EX); os.chdir(EX)
OUT = os.path.join(EX, "out", "flowpath", "rescore", "sim"); os.makedirs(OUT, exist_ok=True); FN = os.path.join(OUT, f"{MODEL}_r{SEED}.npz")
assert not os.path.exists(FN), FN
PAIRS = pd.read_csv(os.path.join(EX, "out", "rescore", "pairs_needed.csv"))
sys.argv = ["p3_model.py", MODEL, "steps"]
import p3_model as PMOD
P3, PM = PMOD.P3, PMOD.PM
FAC = PMOD.FAC; R_EV = 1.0; LAMBDA = 5.0
mem = [m for m in P3.members(False) if int(m[0]) == SEED]; assert len(mem) == 1, f"network {SEED} not an admissible member"
sd, nm, x = mem[0]; fw = PM.forward(sd); W = fw.m.net.wells; u = fw.u; nb = ~np.asarray(u["bh"], bool); mid = np.asarray(u["mid"])
tree = cKDTree(mid)


INC = np.load(os.path.join(EX, "out", "flowpath", "sim", f"{MODEL}_r{SEED}_inc.npz"))
STATES = [("pre", np.zeros(len(mid))), ("G", INC["G"]), ("GE", INC["GE"])]
opened = {k: float(np.sum(np.asarray(u["l"])[v > 0])) for k, v in STATES}
out = {}
for st, inc in STATES:
    b, s, _ = P3.props(fw, x, inc); sol = fw.LT(fw.m, b=b, s=s)
    for (src, q), G in PAIRS.groupby(["source", "Qpre" if st == "pre" else "Qpost"]):
        if src not in W: continue
        obs = sorted({o for o in G.obs if o in W}); L = float((G.Lpre if st == "pre" else G.Lpost).max())
        Q = fw.PD.FAC * float(q) * fw.PD.MLMIN / fw.cc.H; t = np.asarray(fw.grid(1.0, L, 40)); xh = fw.fxh(fw.m, src, obs, Q, t, sol)
        tu = np.arange(1.0, np.floor(L) + 1.0)
        for o in obs: out[f"{st}|{src}|{o}|{q}"] = np.interp(tu, t, np.asarray(xh["dp_obs"][o]) / 1e3).astype(np.float32)
    print(MODEL, SEED, st, "done", flush=True)
np.savez_compressed(FN, **out, _meta=json.dumps(dict(model=MODEL, seed=int(sd), prereg_tag="flowpath-prereg-20261222", opened_length_m=opened)))
print("saved", FN, len(out), "records; opened length (m):", {k: round(v, 1) for k, v in opened.items()})
