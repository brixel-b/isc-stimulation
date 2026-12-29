"""v5 (29 Dec 2026): v4 on the post-audit states (out/scen_gk9_v28, pre' vs GK9o2m, bridges from K9o2); dipoles by the gated dfnhm.steady.solve (t_connect 1e-14, maximum-principle tolerance 1e-8, as xh_mean_v5); a pair whose wells are not connected in a state has no route in that state (as v2's rule for Q = 0); QC records in each g<seed>.json.
v4 (25 Dec): as v3 with 0.5 m cells (NG 106); v3 (0.25 m) too fine to read. Zone values unchanged.
v2 (25 Dec, fix after v1): a pair state with no flow between source and observer (an interval isolated in that state, e.g. INJ1-3
before stimulation in network 87: Q = 0, route shares ~1e286) gave that pair an unbounded weight; such a state now has no route (shares set
to 0 when the largest share exceeds 10), and shares are capped at 1.
Multi-realisation flow-change maps (25 Dec 2026, descriptive; definitions in the running log before computing): fig_flowchange27_v5 applied
to the 9 field-like networks (pre' vs GK9o, out/scen_gk9_v28). Per network: dipole routes per pair (w = max(q_pre, q_post)/Q >= 1e-2, boreholes
excluded), per-pair values (simulated onset dlog D_app, simulated Theis dlog D, field onset dlog D_app), zone means (S1, S3, background, bridges)
and 1 m grid sums over the 53 m view (segments sampled every 0.25 m).
usage (from dfnhm/examples/field_analysis/windows): python3 flowchange_multi_v5.py [--np 2] -> out/flowchange_multi_v5/{g<seed>.npz, summary.json}"""
import os, sys, json, argparse, numpy as np, pandas as pd
from multiprocessing import Pool
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); OUT = os.path.join(EX, "out", "flowchange_multi_v5")
A_ = argparse.ArgumentParser(); A_.add_argument("--np", type=int, default=2); a_ = A_.parse_args(); os.makedirs(OUT, exist_ok=True)
SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]; KEYS = ("sim_on", "sim_D", "field_on")
C0 = np.array([82.0, 92.5]); HALF = 26.5; DX = 0.5; NG = int(round(2 * HALF / DX)); X0 = C0 - HALF; DS = 0.05
def job(sd):
    fn = os.path.join(OUT, f"g{sd}.npz")
    if os.path.exists(fn): return json.load(open(fn[:-4] + ".json"))
    os.environ["P2N_BC"] = "noflow"; sys.path[:0] = [WD, EX, os.path.dirname(EX), os.path.join(EX, "field_analysis")]
    import p2n_core as C
    from dfnhm.flow import segment_flux, components
    from dfnhm import steady
    from dfnhm.qc import gate, TOL_STEADY, TOL_BAL
    QC = []
    def solve(net_, T, dn, dv):
        p, o = steady.solve(net_, T, dn, dv, t_connect=1e-14); r = steady.steady_qc(net_, T, p, dn, o, dir_vals=dv, t_connect=1e-14)
        v = np.asarray(dv, float); live = np.isfinite(p); exc = float(max(0.0, np.max(v.min() - p[live]), np.max(p[live] - v.max())) / (v.max() - v.min()))
        r.update(max_excursion=exc, ok=bool(r["rel_residual"] <= TOL_STEADY and r["dir_balance"] <= TOL_BAL and exc <= 1e-8)); QC.append(r); gate(r); return p, o
    CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"))); I = C.setup_env("v16u8", CAL, 160)
    M = C.Model(I, sd); fw = M.fw; net = fw.m.net; Zm = fw.Z; X = np.asarray(net.nodes); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j)
    Z = np.load(os.path.join(EX, "out", "scen_gk9_v28", "v16u8", f"seg_{sd}.npz")); assert np.array_equal(si, Z["seg_i"])
    bh = np.asarray(fw.S["bh"], bool); L = np.asarray(net.seg_len); mu = fw.m.fluid.mu; p0 = fw.m.p0
    fid = np.asarray(net.seg_fid); zone = np.asarray(net.fr.zone)[fid]; FN = list(Zm.FNAMES); zs = np.array([FN[z][:2] if 0 <= z < len(FN) else "bg" for z in zone])
    b0, b1 = Z["b_pre"], Z["b_GK9o2m"]; bridged = ((np.log10(Z["b_K9o2"]) - np.log10(b0)) > 0.3) & ~bh; zcat = np.where(bridged, "bridge", zs)
    T0, T1 = b0 ** 3 / (12 * mu), b1 ** 3 / (12 * mu)
    LAB = {}
    def dipole(T, a, c):
        key = id(T); LAB.setdefault(key, components(net, T > 1e-14))
        if LAB[key][a] != LAB[key][c]: return np.zeros(len(L))
        p, out = solve(net, T, np.array([a, c]), np.array([p0 + 1e4, p0])); q = segment_flux(net, T, p); q = np.where(np.isfinite(q), q, 0.0); sh = np.abs(q) / max(abs(out[a]), 1e-300)
        if not np.all(np.isfinite(sh)) or sh[~bh].max() > 10: return np.zeros(len(sh))
        return np.minimum(sh, 1.0)
    O = pd.read_csv(os.path.join(EX, "out", "onset", "pairs.csv")); O = O[np.isfinite(O.dlog_ton)]; FON = {(x, y): float(d) for x, y, d in zip(O.source, O.obs, O.dlog_ton)}
    R = json.load(open(os.path.join(EX, "out", "scen_gk9_v28", "v16u8", f"r{sd}.json"))); s0, s1 = R["states"]["pre"], R["states"]["GK9o2m"]
    acc = {k: [np.zeros(len(L)), np.zeros(len(L)), np.zeros(len(L), int)] for k in KEYS}; nP = {k: 0 for k in KEYS}
    for s_, o_ in sorted({tuple(k.split(">")) for k in s0} | set(FON)):
        if s_ not in net.wells or o_ not in net.wells: continue
        pk = f"{s_}>{o_}"; vals = {}
        t0, t1 = s0.get(pk, {}).get("ton_on"), s1.get(pk, {}).get("ton_on")
        if t0 and t1 and np.isfinite(t0) and np.isfinite(t1) and t0 > 0 and t1 > 0 and not (t0 <= 20 and t1 <= 20): vals["sim_on"] = float(np.log10(t0 / t1))
        if "logT" in s0.get(pk, {}) and "logT" in s1.get(pk, {}): vals["sim_D"] = float((s1[pk]["logT"] - s0[pk]["logT"]) - (s1[pk]["logS"] - s0[pk]["logS"]))
        if (s_, o_) in FON: vals["field_on"] = FON[(s_, o_)]
        if not vals: continue
        a, c = int(net.wells[s_]), int(net.wells[o_]); w = np.maximum(dipole(T0, a, c), dipole(T1, a, c)); use = (w >= 1e-2) & ~bh
        for k, v in vals.items(): acc[k][0][use] += w[use] * v; acc[k][1][use] += w[use]; acc[k][2][use] += 1; nP[k] += 1
    res = dict(seed=sd, pairs=nP, zones={}, qc=dict(n_solves=len(QC), all_ok=all(r["ok"] for r in QC), max_excursion=max([r["max_excursion"] for r in QC] or [0.0])))
    for z, lab in (("S1", "S1"), ("S3", "S3"), ("bg", "background"), ("bridge", "bridges")):
        res["zones"][lab] = {}
        for k in KEYS:
            m = (acc[k][2] > 0) & (zcat == z); wl = L[m] * acc[k][1][m]
            res["zones"][lab][k] = float(np.sum(L[m] * acc[k][0][m]) / np.sum(wl)) if wl.sum() > 0 else None
    # grid sums
    G = {}
    for k in KEYS:
        num = np.zeros((NG, NG)); den = np.zeros((NG, NG)); u = np.where(acc[k][2] > 0)[0]
        for e in u:
            pa, pb = X[si[e]][:2], X[sj[e]][:2]; ns = max(int(np.ceil(L[e] / DS)), 1); t = (np.arange(ns) + 0.5) / ns; P = pa + np.outer(t, pb - pa)
            ij = np.floor((P - X0) / DX).astype(int); ok = (ij >= 0).all(1) & (ij < NG).all(1); dl = L[e] / ns
            np.add.at(num, (ij[ok, 1], ij[ok, 0]), acc[k][0][e] * dl); np.add.at(den, (ij[ok, 1], ij[ok, 0]), acc[k][1][e] * dl)
        G[f"num_{k}"], G[f"den_{k}"] = num, den
    bg = np.zeros((NG, NG))
    for e in np.where(bridged)[0]:
        pa, pb = X[si[e]][:2], X[sj[e]][:2]; ns = max(int(np.ceil(L[e] / DS)), 1); t = (np.arange(ns) + 0.5) / ns; P = pa + np.outer(t, pb - pa)
        ij = np.floor((P - X0) / DX).astype(int); ok = (ij >= 0).all(1) & (ij < NG).all(1); np.add.at(bg, (ij[ok, 1], ij[ok, 0]), 1)
    np.savez(fn, bridge=bg, **G); json.dump(res, open(fn[:-4] + ".json", "x"), indent=1)
    print(sd, nP, {z: {k: (round(v, 3) if v is not None else None) for k, v in d.items()} for z, d in res["zones"].items()}, flush=True)
    return res
if __name__ == "__main__":
    with Pool(a_.np) as p: R = p.map(job, SEEDS, chunksize=1)
    SUM = dict(seeds=SEEDS, networks=R, zones={})
    for lab in ("S1", "S3", "background", "bridges"):
        SUM["zones"][lab] = {}
        for k in KEYS:
            v = np.array([r["zones"][lab][k] for r in R if r["zones"][lab][k] is not None], float)
            SUM["zones"][lab][k] = dict(median=float(np.median(v)), min=float(v.min()), max=float(v.max()), n=int(len(v))) if len(v) else None
    fs = os.path.join(OUT, "summary.json"); assert not os.path.exists(fs); json.dump(SUM, open(fs, "x"), indent=1)
    print(json.dumps(SUM["zones"], indent=0))
