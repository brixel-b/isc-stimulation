"""v16 pre-check (23 Dec 2026; DESCRIPTIVE, no registration, no calibration). Modelling plan section 9, agreed by Bernard 10:02.
On the step-2 M-B networks 32 and 33 (80 m, best-fit element multipliers kept unchanged), rebuild the network transmissivity with:
  base : as calibrated (M14_EPS_LAMBDA 0.5 m, M14_SIG 1.9)
  A    : scatter drawn once per fracture (M14_EPS_LAMBDA = fracture)
  B    : along-fracture scatter reduced (M14_SIG 1.0, 0.5 m bins)
and report (i) the share of time-integrated flow per element group for the INJ1-1, INJ1-4, INJ2-4 field tests, and (ii) whether the S1
stimulation intervals stay less connected than the S3 ones: median d_int (widest-path bottleneck to the domain edge minus the network
critical-path T*, p2m_metrics M4) of S1 (HS2, HS3, HS8, HS1) vs S3 (HS4, HS5). Option C (damage-zone plateau) is not implemented yet.
usage (from dfnhm/examples/field_analysis/windows): python3 v16_precheck.py <variant> <seed>  -> out/v16_precheck/<variant>_r<seed>.json"""
import os, sys, json, glob, numpy as np
VAR, SEED = sys.argv[1], int(sys.argv[2])
if VAR == "A": os.environ["M14_EPS_LAMBDA"] = "fracture"
if VAR == "B": os.environ["M14_SIG"] = "1.0"
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); sys.path[:0] = [WD, EX, os.path.dirname(EX)]
OUT = os.path.join(EX, "out", "v16_precheck"); os.makedirs(OUT, exist_ok=True); FN = os.path.join(OUT, f"{VAR}_r{SEED}.json"); assert not os.path.exists(FN)
import p2n_core as C
O = os.path.join(EX, "out", "p2n", "mb"); cal = json.load(open(os.path.join(O, "2a_choice.json")))
I = C.setup_env("mb", cal, 80)
if VAR == "A": os.environ["M14_EPS_LAMBDA"] = "fracture"      # setup_env re-applies the M-B environment (M14_EPS_LAMBDA 0.5): override after it
if VAR == "B": os.environ["M14_SIG"] = "1.0"
b0 = min([json.load(open(f)) for f in glob.glob(os.path.join(O, "2b", f"fit_r{SEED}_s*.json"))], key=lambda r: r["cost"]); x = np.array(b0["x"])
M = C.Model(I, SEED); fw = M.fw; net = fw.m.net; u = fw.u; Z = fw.Z
assert (Z.M14_EPS_LAMBDA == np.inf) == (VAR == "A") and (abs(Z.M14_SIG - 1.0) < 1e-9) == (VAR == "B"), (Z.M14_EPS_LAMBDA, Z.M14_SIG)
b, s = fw.properties(x[:9], x[9:18], 0.0); sol = fw.LT(fw.m, b=b, s=s)
n = len(net.seg_len); ln = np.asarray(net.seg_len); bh = np.asarray(fw.S["bh"], bool); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j)
segel = np.full(n, -2)
for e in sorted(set(fw.el)):
    w = np.bincount(u["sid"], u["l"] * (fw.el == e), n); segel = np.where(w > 0.5 * ln, e, segel)
GRP = dict(background=segel == -1, dmg_S1=segel == 6, dmg_S3=segel == 7, traces=(segel >= 0) & (segel <= 5), S3_1=segel == 4)
T = b ** 3 / (12 * fw.m.fluid.mu); res = dict(variant=VAR, seed=SEED, M14_EPS_LAMBDA=str(Z.M14_EPS_LAMBDA), M14_SIG=Z.M14_SIG, flow={})
for src in ["inj1p1", "inj1p4", "inj2p4"]:
    q0, q1, dur = fw.src[src]; Q = fw.PD.FAC * q0 * fw.PD.MLMIN / fw.cc.H; t = np.asarray(fw.grid(1.0, dur, 12))
    _, rec = sol.run(t, q={net.wells[src]: Q}, record=list(sol.free)); P = np.zeros((len(t), len(net.nodes))); P[:, sol.free] = rec
    V = np.where(bh, 0.0, np.trapezoid(T[None, :] * np.abs(P[:, si] - P[:, sj]), t, axis=0)); sh = V / V.sum()
    res["flow"][src] = {g: float(sh[k & ~bh].sum()) for g, k in GRP.items()}
import p2m_metrics as P2M, perc_inv1 as P1, perc3_radial as P3R
si_, sj_, nn, a_to, a_seg, ptr = P2M._graph(net); tun = [int(k) for k in net.outer_nodes]
Tlog = np.log10(fw.m.fluid.rho_g * b ** 3 / (12 * fw.m.fluid.mu)); Tlog = np.where(bh, Tlog.max() + 5, Tlog)
W = {k: int(v) for k, v in net.wells.items()}; Tt = P1.crit(Tlog, si_, sj_, nn, [[v] for v in W.values()] + [tun]); dint = {}
for h, k in P2M.HSI.items():
    bw = P3R.widest(nn, ptr, a_to, Tlog[a_seg], W[k]); dint[h] = float(np.max(bw[tun])) - float(Tt)
res.update(d_int=dint, Tstar=float(Tt), S1_med=float(np.median([dint[h] for h in P2M.S1HS])), S3_med=float(np.median([dint[h] for h in P2M.S3HS])))
res["S1_less_connected"] = bool(res["S1_med"] < res["S3_med"])
json.dump(res, open(FN, "x"), indent=1); print(VAR, SEED, {k: {g: round(v, 3) for g, v in d.items()} for k, d in res["flow"].items()}, "S1", round(res["S1_med"], 2), "S3", round(res["S3_med"], 2))
