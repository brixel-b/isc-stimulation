"""Model rescoring, SIMULATION step (rescore_prereg.md, tag rescore-prereg-20261222, approved by Bernard 22 Dec 12:04; run 22 Dec after
Bernard adopted amendment 1 as the main input set, 16:31).
For one model and one network: the pre-stimulation state and the full-sequence (after HS1) states of variants A and B, built with the
Phase 3 code paths (p3_model.py, as pairs_sim.py). Every field pair used by the rescoring targets is simulated at its field rates
(Qpre in the pre state, Qpost in the post states) over its field record length:
  T1 (CS): the 19 usable CS pairs of amendment 1 (audit/inputs_amend1/cs_a1_quick.csv), lengths = the amendment-1 raw records;
  T2 (t50): the 46 primary pairs of XS H2 (out/xs_a1/pairs_xs.csv), length = the FLD3 window t* (out/fld3_a1/pairs.csv).
Records are evaluated on the solver's log grid (40 per decade) and interpolated to 1 Hz; pressures in kPa.
New script only; p3_model.py and the dfnhm library are not modified.
usage (from dfnhm/examples): python3 field_analysis/rescore/rescore_sim.py mb|v15 <seed>  -> out/rescore/sim/<model>_r<seed>.npz"""
import os, sys, json, numpy as np, pandas as pd
MODEL, SEED = sys.argv[1], int(sys.argv[2]); EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
ROOT = os.path.abspath(os.path.join(EX, "..", "..")); sys.path.insert(0, EX); os.chdir(EX)
OUT = os.path.join(EX, "out", "rescore", "sim"); os.makedirs(OUT, exist_ok=True); FN = os.path.join(OUT, f"{MODEL}_r{SEED}.npz")
assert not os.path.exists(FN), FN
PAIRS = pd.read_csv(os.path.join(EX, "out", "rescore", "pairs_needed.csv"))   # source, obs, Qpre, Qpost, Lpre, Lpost (s)
sys.argv = ["p3_model.py", MODEL, "steps"]
import p3_model as PMOD
P3, PM = PMOD.P3, PMOD.PM
mem = [m for m in P3.members(False) if int(m[0]) == SEED]; assert len(mem) == 1, f"network {SEED} not an admissible member"
sd, nm, x = mem[0]; fw = PM.forward(sd); MK = {v: P3.masks(fw, v) for v in ("A", "B")}; W = fw.m.net.wells
out = {}; missing = sorted({o for o in set(PAIRS.obs) | set(PAIRS.source) if o not in W})
for st, inc in (("pre", np.zeros(len(fw.u["sid"]))), ("A", P3.increment(fw, MK["A"], "HS1")), ("B", P3.increment(fw, MK["B"], "HS1"))):
    b, s, _ = P3.props(fw, x, inc); sol = fw.LT(fw.m, b=b, s=s)
    for (src, q), G in PAIRS.groupby(["source", "Qpre" if st == "pre" else "Qpost"]):
        if src not in W: continue
        obs = sorted({o for o in G.obs if o in W}); L = float((G.Lpre if st == "pre" else G.Lpost).max())
        Q = fw.PD.FAC * float(q) * fw.PD.MLMIN / fw.cc.H; t = np.asarray(fw.grid(1.0, L, 40)); xh = fw.fxh(fw.m, src, obs, Q, t, sol)
        tu = np.arange(1.0, np.floor(L) + 1.0)
        for o in obs:
            out[f"{st}|{src}|{o}|{q}"] = np.interp(tu, t, np.asarray(xh["dp_obs"][o]) / 1e3).astype(np.float32)
    print(MODEL, SEED, st, "done", flush=True)
np.savez_compressed(FN, **out, _meta=json.dumps(dict(model=MODEL, seed=int(sd), prereg_tag="rescore-prereg-20261222", missing_wells=missing)))
print("saved", FN, len(out), "records; wells not in model:", missing)
