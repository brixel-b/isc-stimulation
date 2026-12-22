"""Extended-opening rescoring, SIMULATION step (extended_opening_prereg.md, tag extopen-prereg-20261222, approved by Bernard 22 Dec 17:01).
As rescore_sim.py (same networks, pairs, rates, record lengths, Phase 3 code paths), with the full-sequence (after HS1) states of:
  E1_46  : opening on the sub-cells within 1 m of each stimulation's located events (events within 5 m of the section plane, projected
           as in P2M), 46 um field-equivalent (Phase 3 size);
  E1_80  : the same, 80 um field-equivalent (v5/v6 size);
  E1rot  : E1_46 with a rotated event cloud (P2M rotation number seed % 48), the location control;
  E2     : Phase 3 variant-A patch (R_NEAR 1.5 m) plus the opening along the stimulated zone decaying as exp(-(d - 1.5)/5 m) (v9 rule,
           lambda = 5 m not refitted), 46 um field-equivalent.
Increments combine over stimulations by their maximum, as Phase 3; boreholes never opened. New script only; nothing else modified.
usage (from dfnhm/examples): python3 field_analysis/rescore/rescore_ext_sim.py mb|v15 <seed>  -> out/rescore_ext/sim/<model>_r<seed>.npz"""
import os, sys, json, numpy as np, pandas as pd
from scipy.spatial import cKDTree
MODEL, SEED = sys.argv[1], int(sys.argv[2]); EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
sys.path.insert(0, EX); os.chdir(EX)
OUT = os.path.join(EX, "out", "rescore_ext", "sim"); os.makedirs(OUT, exist_ok=True); FN = os.path.join(OUT, f"{MODEL}_r{SEED}.npz")
assert not os.path.exists(FN), FN
PAIRS = pd.read_csv(os.path.join(EX, "out", "rescore", "pairs_needed.csv"))
sys.argv = ["p3_model.py", MODEL, "steps"]
import p3_model as PMOD
P3, PM = PMOD.P3, PMOD.PM
FAC = PMOD.FAC; R_EV = 1.0; LAMBDA = 5.0
mem = [m for m in P3.members(False) if int(m[0]) == SEED]; assert len(mem) == 1, f"network {SEED} not an admissible member"
sd, nm, x = mem[0]; fw = PM.forward(sd); W = fw.m.net.wells; u = fw.u; nb = ~np.asarray(u["bh"], bool); mid = np.asarray(u["mid"])
tree = cKDTree(mid)


def ev_mask(h, rot):
    real, rots = PM.projected_events(fw, [h]); P = rots[SEED % PM.NROT] if rot else real
    m = np.zeros(len(mid), bool)
    if len(P):
        for idx in tree.query_ball_point(P, R_EV): m[idx] = True
    return m & nb


def inc_events(db, rot):
    inc = np.zeros(len(mid))
    for h in P3.ORDER: inc = np.maximum(inc, np.where(ev_mask(h, rot), db, 0.0))
    return inc


def inc_zone():
    Z = fw.Z; r0, l0 = Z.R_NEAR, Z.LAM; inc = np.zeros(len(mid))
    try:
        Z.R_NEAR, Z.LAM = 1.5, LAMBDA
        for h in P3.ORDER: inc = np.maximum(inc, P3.DB * Z._v8_inc(fw.S, h, 1.0, "real"))
    finally:
        Z.R_NEAR, Z.LAM = r0, l0
    return np.where(nb, inc, 0.0)


STATES = [("pre", np.zeros(len(mid))), ("E1_46", inc_events(46e-6 * FAC, False)), ("E1_80", inc_events(80e-6 * FAC, False)),
          ("E1rot", inc_events(46e-6 * FAC, True)), ("E2", inc_zone())]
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
np.savez_compressed(FN, **out, _meta=json.dumps(dict(model=MODEL, seed=int(sd), prereg_tag="extopen-prereg-20261222", opened_length_m=opened)))
print("saved", FN, len(out), "records; opened length (m):", {k: round(v, 1) for k, v in opened.items()})
