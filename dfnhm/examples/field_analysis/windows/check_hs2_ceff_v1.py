"""check_hs2_ceff_v1 (2 Jan 2027, DIAGNOSTIC, descriptive; follows check_hs2_v1): for cross-hole pairs NOT involving INJ1-1, does the HS2
step change the steady two-point pair conductance C_eff, or only the Theis-fitted cross-hole T? If C_eff barely moves while the fitted T
rises, the step-1 T gain of those pairs is a transient (storage / fitting) effect, not a change in flow capacity.
Networks 27, 59, 218, 247 (C1 step states). Steady solves gated as in bneck_checks (steady_qc, two-end balance <= 1e-3, max principle).
The network geometry is calibration-free; T per segment from the npz. Output out/check_hs2_ceff_v1/{pairs.csv,summary.json}.
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B check_hs2_ceff_v1.py"""
import os, sys, json
from pathlib import Path
import numpy as np, pandas as pd
WD = Path(__file__).resolve().parent; EX = WD.parents[1]; ROOT = EX.parents[1]; sys.path[:0] = [str(WD), str(EX), str(EX.parent), str(ROOT), str(EX / "field_analysis")]
os.environ.update(P2N_BC="noflow", IV_T0="refit_v2", OVR_SITESEC="sitesec_v17", LINK_FILE=str(EX / "out" / "link_inj2p4_v1.json"))
import p2n_core as C
from dfnhm import steady
from dfnhm.qc import TOL_STEADY
Q = EX / "out" / "scen_gk9_v30_seq" / "s+3.5_H20_L1" / "v16u8"; D = EX / "out" / "check_hs2_ceff_v1"; D.mkdir(exist_ok=False)
CALF = EX / "out" / "p2n_pp_v16u9_s2" / "2a_choice.json"; CAL = json.loads(CALF.read_text(encoding="utf-8"))
I = C.setup_env("v16u8", CAL, 160); rows, worst = [], 0.0
for sd in (27, 59, 218, 247):
    M = C.Model(I, sd); net = M.fw.m.net; z = np.load(Q / f"seg_{sd}.npz", allow_pickle=False)
    assert np.array_equal(np.asarray(net.seg_i), z["seg_i"]) and np.array_equal(np.asarray(net.seg_j), z["seg_j"])
    rg, mu = float(z["rho_g"]), float(z["mu"]); T0 = rg * z["b_pre"] ** 3 / (12 * mu); T1 = rg * z["b_after_HS2"] ** 3 / (12 * mu)
    nodes = {p: tuple(int(v) for v in nv) for p, nv in zip(z["pairs"].tolist(), z["pair_nodes"])}
    R = json.loads((Q / f"r{sd}.json").read_text(encoding="utf-8")); p0, p1 = R["states"]["pre"], R["states"]["after_HS2"]

    def ceff(T, s, t):
        p, o = steady.solve(net, T, [s, t], [1.0, 0.0], t_connect=1e-14)
        r = steady.steady_qc(net, T, p, [s, t], o, dir_vals=[1.0, 0.0], t_connect=1e-14)
        A, B = abs(float(o[s])), abs(float(o[t])); live = np.isfinite(p)
        exc = float(max(0.0, np.max(-p[live]), np.max(p[live] - 1.0))); bal = abs(A - B) / max(0.5 * (A + B), 1e-300)
        assert r["rel_residual"] <= TOL_STEADY and bal <= 1e-3 and exc <= 1e-8, (sd, s, t, r["rel_residual"], bal, exc)
        return 0.5 * (A + B), bal
    for p in p0:
        a, b = p.split(">")
        if "inj1p1" in (a, b) or not ("logT" in p0[p] and "logT" in p1.get(p, {})): continue
        u, v = nodes.get(f"{a}|{b}") or nodes[f"{b}|{a}"]
        c0, e0 = ceff(T0, u, v); c1, e1 = ceff(T1, u, v); worst = max(worst, e0, e1)
        rows.append(dict(seed=sd, pair=p, dT_fit=p1[p]["logT"] - p0[p]["logT"], dS_fit=p1[p]["logS"] - p0[p]["logS"], dlogCeff=float(np.log10(c1 / c0))))
P = pd.DataFrame(rows); P.to_csv(D / "pairs.csv", index=False)
S = dict(n=int(len(P)), median_dT_fit=float(P.dT_fit.median()), median_dS_fit=float(P.dS_fit.median()), median_dlogCeff=float(P.dlogCeff.median()),
         max_abs_dlogCeff=float(P.dlogCeff.abs().max()), frac_dlogCeff_gt_0p01=float((P.dlogCeff > 0.01).mean()), worst_two_end_balance=worst,
         per_network={int(k): dict(n=int(len(g)), dT_fit=float(g.dT_fit.median()), dS_fit=float(g.dS_fit.median()), dlogCeff=float(g.dlogCeff.median())) for k, g in P.groupby("seed")})
(D / "summary.json").open("x", encoding="utf-8").write(json.dumps(S, indent=1)); print(json.dumps(S, indent=1))
print(P.sort_values("dT_fit", ascending=False).head(12).round(4).to_string(index=False))
