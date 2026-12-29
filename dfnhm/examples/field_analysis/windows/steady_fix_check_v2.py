"""steady_fix_check_v2 (29 Dec 2026; v2 = v1 plus the solver with t_connect = 1e-14 (closed sealed segments removed) and
pressures solved relative to the lowest fixed value; v1 showed backward errors of 1e-15 but out-of-range heads persisting), verification of the steady-solver fix; audit 28 Dec M2, audit 29 Dec MA5 and m6): network 27,
states pre' and GK9o (out/scen_v27_store; numerically valid states even though their G part is affected by C1).
For the audit's three dipoles (flowchange_multi_v2 set-up: +1e4 Pa at a, 0 at c), its three edge-drained radial solves (xh_mean_v2
set-up: edge nodes at p0, well at p0 + 1e4) and three internal-source solves (well rate 50 mL/min, edges at p0): old flow.solve with
dfnhm.qc.steady_qc, new dfnhm.steady.solve with dfnhm.steady.steady_qc; max |dp| between them; out-of-range heads; L_h1/L_h10 as
xh_mean_v2 (without its NaN mask for the new solver).
usage (from dfnhm/examples): python3 -I -B field_analysis/windows/steady_fix_check_v2.py -> out/steady_fix_check_v2.json"""
import os, sys, json, numpy as np
EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); WD = os.path.join(EX, "field_analysis", "windows")
os.environ["P2N_BC"] = "noflow"; sys.path[:0] = [WD, EX, os.path.dirname(EX), os.path.join(EX, "field_analysis")]
FN = os.path.join(EX, "out", "steady_fix_check_v2.json"); assert not os.path.exists(FN)
import p2n_core as C
from dfnhm import flow, steady
from dfnhm.qc import steady_qc as qc_old, settings
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"), encoding="utf-8")); I = C.setup_env("v16u8", CAL, 160)
M = C.Model(I, 27); fw = M.fw; net = fw.m.net; mu = fw.m.fluid.mu; p0 = fw.m.p0; W = net.wells
X = np.asarray(net.nodes); n = len(X); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j); L = np.asarray(net.seg_len); bh = np.asarray(fw.S["bh"], bool)
lo, hi = X.min(0), X.max(0); edge = np.where((np.abs(X - lo) < 1e-6).any(1) | (np.abs(X - hi) < 1e-6).any(1))[0]
Z = np.load(os.path.join(EX, "out", "scen_v27_store", "v16u8", "seg_27.npz"))
def lh(p, a, b):
    h = (p - a) / (b - a); return float(L[~bh & (h[si] >= 0.01) & (h[sj] >= 0.01)].sum()), float(L[~bh & (h[si] >= 0.1) & (h[sj] >= 0.1)].sum())
cases = []
for st in ("pre", "GK9o"):
    T = Z[f"b_{st}"] ** 3 / (12 * mu)
    for a, c in (("inj1p1", "prp1p2"), ("inj2p4", "inj1p5"), ("inj1p4", "prp2p2")):
        cases.append((st, "dipole", f"{a}>{c}", T, np.array([W[a], W[c]]), np.array([1e4, 0.0]), None))
    for s in ("inj1p4", "inj1p1", "inj2p4"):
        cases.append((st, "radial", s, T, np.append(edge, W[s]), np.append(np.full(len(edge), p0), p0 + 1e4), None))
    for s in ("inj1p4", "inj1p1", "inj2p4"):
        q = np.zeros(n); q[W[s]] = 50 * fw.PD.MLMIN / fw.cc.H
        cases.append((st, "source", s, T, edge, np.full(len(edge), p0), q))
TC = 1e-14
out = dict(settings=settings(), t_connect=TC, cases=[])
for st in ("pre", "GK9o"):
    T = Z[f"b_{st}"] ** 3 / (12 * mu); cut = T <= TC
    out[f"{st}_segments_cut"] = dict(n=int(cut.sum()), n_total=int(len(T)), len_m=float(L[cut].sum()), len_total_m=float(L.sum()), T_max_cut=float(T[cut].max()) if cut.any() else None,
                                       T_min_kept=float(T[~cut].min()))
    print(st, out[f"{st}_segments_cut"], flush=True)
for st, kind, nm, T, dn, dv, q in cases:
    pa, oa = flow.solve(net, T, dn, dv, q=q); pb, ob = steady.solve(net, T, dn, dv, q=q, t_connect=TC)
    ra = qc_old(net, T, pa, dn, oa); rb = steady.steady_qc(net, T, pb, dn, ob, q=q, dir_vals=dv, t_connect=TC)
    ok = np.isfinite(pa) & np.isfinite(pb); r = dict(n_dropped_new=int((np.isfinite(pa) & ~np.isfinite(pb)).sum()), state=st, kind=kind, case=nm, old_qc=ra, new_qc=rb, max_abs_dp_Pa=float(np.max(np.abs(pa[ok] - pb[ok]))), n_live=int(ok.sum()))
    if kind != "source":
        a0, b0 = dv.min(), dv.max(); ha = (pa - a0) / (b0 - a0)
        r["old_n_out_of_range"] = int((ok & ((ha < -1e-9) | (ha > 1 + 1e-9))).sum())
        r["old_Lh1_Lh10_masked"] = lh(np.where((ha >= -1e-9) & (ha <= 1 + 1e-9), pa, np.nan), a0, b0); r["new_Lh1_Lh10"] = lh(pb, a0, b0)
    out["cases"].append(r)
    print(st, kind, nm, "old rr %.1e ok %s | new rr %.1e bal %.1e oor %s ok %s | max|dp| %.3g Pa" % (ra["rel_residual"], ra["ok"], rb["rel_residual"], rb["dir_balance"], rb.get("n_out_of_range"), rb["ok"], r["max_abs_dp_Pa"]), r.get("old_n_out_of_range"), r.get("old_Lh1_Lh10_masked"), r.get("new_Lh1_Lh10"), flush=True)
out["all_new_ok"] = all(c["new_qc"]["ok"] for c in out["cases"])
json.dump(out, open(FN, "x", encoding="utf-8"), indent=1, default=float); print("all new ok", out["all_new_ok"])
