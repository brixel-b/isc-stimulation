"""Pair-by-pair coupling test, SIMULATION step (pre-registration pairs_prereg.md, tag pairs-prereg-20261215, approved 15 Dec 19:17).
For one model and one network: pre-stimulation state and the full-sequence states of variants A and B (field-equivalent increments,
Phase 3 code paths), all 12 FLD3 sources at their field rates (Qpre for pre, Qpost for post) over the FLD3 window t*, receivers = all
FLD3 receivers present in the model. Records are interpolated to 1 Hz and reduced with the field amplitude A (median of the last 5 %
of [0, t*] minus median of the first 30 s). New script only; p3_model.py and the dfnhm library are not modified.
usage: python3 field_analysis/pairs_test/pairs_sim.py mb|v15 <seed>  -> out/pairs_test/<model>_r<seed>.json (never overwritten)"""
import os, sys, json, numpy as np, pandas as pd
MODEL, SEED = sys.argv[1], int(sys.argv[2]); EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
sys.path.insert(0, EX); os.chdir(EX)
OUT = os.path.join(EX, "out", "pairs_test"); os.makedirs(OUT, exist_ok=True); FN = os.path.join(OUT, f"{MODEL}_r{SEED}.json"); assert not os.path.exists(FN), FN
F = pd.read_csv(os.path.join(EX, "out", "fld3", "pairs.csv"))
sys.argv = ["p3_model.py", MODEL, "steps"]
import p3_model as PMOD
P3, PM = PMOD.P3, PMOD.PM
mem = [m for m in P3.members(False) if int(m[0]) == SEED]; assert len(mem) == 1, f"network {SEED} not an admissible member"
sd, nm, x = mem[0]; fw = PM.forward(sd); MK = {v: P3.masks(fw, v) for v in ("A", "B")}; W = fw.m.net.wells
def amp(t, dp, tstar):
    tu = np.arange(0.0, tstar + 0.5, 1.0); y = np.interp(tu, t, dp)
    return float(np.median(y[tu >= 0.95*tstar]) - np.median(y[tu <= 30]))
res = dict(model=MODEL, seed=int(sd), prereg_tag="pairs-prereg-20261215", excluded_receivers=sorted(set(F.obs) - set(W)), pairs={})
for st, inc in (("pre", np.zeros(len(fw.u["sid"]))), ("A", P3.increment(fw, MK["A"], "HS1")), ("B", P3.increment(fw, MK["B"], "HS1"))):
    b, s, _ = P3.props(fw, x, inc); sol = fw.LT(fw.m, b=b, s=s)
    for src, G in F.groupby("source"):
        if src not in W: continue
        obs = [o for o in G.obs if o in W]; tstar = float(G.tstar.iloc[0]); q = float(G.Qpre.iloc[0] if st == "pre" else G.Qpost.iloc[0])
        Q = fw.PD.FAC*q*fw.PD.MLMIN/fw.cc.H; t = np.asarray(fw.grid(1.0, tstar, 40)); xh = fw.fxh(fw.m, src, obs, Q, t, sol)
        for o in obs:
            res["pairs"].setdefault(f"{src}>{o}", {})[f"A_{st}"] = amp(t, np.asarray(xh["dp_obs"][o])/1e3, tstar)   # kPa
    print(MODEL, SEED, st, "done", flush=True)
json.dump(res, open(FN, "x"), indent=1); print("saved", FN)
