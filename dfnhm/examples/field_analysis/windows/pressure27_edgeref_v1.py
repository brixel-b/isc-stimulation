"""Reference run for locating the closed-edge effect (25 Dec 2026, descriptive; Bernard 19:08 'mask all data after the start of boundary effects').
Network 27, same G1 pre-stimulation state and calibration as out/fig_pressure27_v8 (shift +3.0, H 20 m, line source, 160 m), but with the
fixed-pressure edge (P2N_BC=edge) instead of the closed edge. Before either edge is felt the two runs are identical, so the time at which
they separate is the start of the boundary effect in the model.
usage (from dfnhm/examples/field_analysis/windows): python3 pressure27_edgeref_v1.py -> out/pressure27_edgeref_v1/pressure_r27.json"""
import os, sys, json
import numpy as np
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", ".."))
CACHE = os.path.join(EX, "out", "pressure27_edgeref_v1"); FNc = os.path.join(CACHE, "pressure_r27.json"); assert not os.path.exists(FNc)
os.environ["P2N_BC"] = "edge"; sys.path[:0] = [WD, EX, os.path.dirname(EX)]
import p2n_core as C
SRCS = ["inj1p1", "inj1p4", "inj2p4"]; I = C.setup_env("v16u8", dict(M14_SHIFT=3.0, H=20.0, LINE=1), 160); M = C.Model(I, 27)
pairs = [p for p in M.pairs if p[0] in SRCS] + [(x, x) for x in SRCS]; sim = M.fw.simulate(np.zeros(9), np.zeros(9), 0.0, False, pairs)
out = {f"{s}>{o}": dict(t=list(map(float, t)), dp_per_q=list(map(float, np.asarray(dp) / M.q[s])), r=float(rr), q_mlmin=float(M.q[s])) for (s, o), (t, dp, Q, rr) in sim.items()}
os.makedirs(CACHE, exist_ok=True); json.dump(out, open(FNc, "x")); print("written", FNc, len(out))
