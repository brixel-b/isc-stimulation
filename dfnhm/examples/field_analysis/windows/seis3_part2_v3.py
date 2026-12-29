"""seis3_part2_v3 = seis3_part2_v2, ALLEV rerun (29 Dec 2026, DESCRIPTIVE): identical to its parent except that the events are ALL catalogue events projected into the model plane (allev.all_events) instead of the near-section subset Z.EV, and the output folder is out/seis3_allev. seis3_part2_v2 (29 Dec 2026, seis3_prereg.md part 2 + addendum 1: sources isolated from the drained edge reported as SOURCE ISOLATED, not solved).
seis3_part2 (29 Dec 2026, seis3_prereg.md part 2, tag seis3-prereg-20261229 on d1c20cf0): does the modelled flow change lie near the
seismicity? Networks 27, 59, 87, 194, 199, 202, 218, 231, 247 x sources INJ1-1, INJ1-4, INJ2-4; states pre', GK9o2m (primary), G2 (control).
Steady injection at the source with the 160 m edge drained (fixed head), dfnhm.backbone.analyse (as fig_reroute27_v1) through the gated
steady solver of xh_mean_v5 (t_connect 1e-14, maximum-principle tolerance 1e-8); QC stored and gated.
Implementation details fixed here (not stated in the pre-registration, set before any output):
  - segment flow share q/Q = |q| / |Q| of analyse(...)['field']['q'], 0 for dead (not live) segments; borehole segments excluded.
  - 'too few' comparison segments in a joint bin = none; then the source bins are merged within that stimulated-interval bin (the
    stimulated-interval distance is never relaxed); if that bin has none either, the cell is reported as NO NULL and excluded.
  - draws with replacement only when a bin holds fewer candidates than needed (as seis2).
  - directly opened segments for sensitivity (a): GK9o2m log aperture rise > 0.1 against pre' OR K9o2 rise > 0.3 (state GK9o2m);
    G2 log aperture rise > 0.1 (state G2).
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B seis3_part2.py run <seeds>; python3 -I -B seis3_part2.py summary"""
import os, sys, json, numpy as np, pandas as pd
for k, v in dict(P2N_BC="noflow", OVR_SITESEC="sitesec_v16", IV_T0="refit_v2", OMP_NUM_THREADS="1").items(): os.environ[k] = v
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); sys.path[:0] = [WD, EX, os.path.dirname(EX)]
OUTD = os.path.join(EX, "out", "seis3_allev", "part2"); os.makedirs(OUTD, exist_ok=True)
SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]; SRCS = ["inj1p1", "inj1p4", "inj2p4"]; NDRAW = 2000; SEED = 20261229
def job(sd):
    fn = os.path.join(OUTD, f"r{sd}.json"); assert not os.path.exists(fn)
    import p2n_core as C
    from scipy.spatial import cKDTree
    from dfnhm.backbone import analyse
    import dfnhm.backbone as _bb
    from dfnhm import steady
    from dfnhm.qc import gate, TOL_STEADY, TOL_BAL, settings
    QC = []
    def _solve(net_, T, dn, dv, q=None):
        p, o = steady.solve(net_, T, dn, dv, q=q, t_connect=1e-14); r = steady.steady_qc(net_, T, p, dn, o, q=q, dir_vals=dv, t_connect=1e-14)
        v = np.asarray(dv, float); live = np.isfinite(p); exc = float(max(0.0, np.max(v.min() - p[live]), np.max(p[live] - v.max())) / (v.max() - v.min()))
        r.update(max_excursion=exc, ok=bool(r["rel_residual"] <= TOL_STEADY and r["dir_balance"] <= TOL_BAL and exc <= 1e-8)); QC.append(r); gate(r); return p, o
    _bb.solve = _solve
    CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"), encoding="utf-8")); I = C.setup_env("v16u8", CAL, 160)
    M = C.Model(I, sd); fw = M.fw; net = fw.m.net; X = np.asarray(net.nodes); lo, hi = X.min(0), X.max(0)
    edge = np.where((np.abs(X - lo) < 1e-6).any(1) | (np.abs(X - hi) < 1e-6).any(1))[0]; type(net).outer_nodes = property(lambda self: edge)
    Z = np.load(os.path.join(EX, "out", "scen_gk9_v28", "v16u8", f"seg_{sd}.npz")); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j); assert np.array_equal(si, Z["seg_i"])
    bh = np.asarray(fw.S["bh"], bool); mid = 0.5 * (X[si] + X[sj])
    EV = __import__("allev").all_events(fw.Z); dev = cKDTree(EV).query(mid)[0]
    INJ = np.array([fw.Z.XY[fw.Z.INJ[h]] for h in fw.Z.ORDER]); dinj = cKDTree(INJ).query(mid)[0]
    lb = lambda k: np.log10(Z[f"b_{k}"]) - np.log10(Z["b_pre"])
    direct = {"GK9o2m": ((lb("GK9o2m") > 0.1) | (lb("K9o2") > 0.3)) & ~bh, "G2": (lb("G2") > 0.1) & ~bh}
    rng = np.random.default_rng(SEED + sd); cells = []
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    def isolated(st, s0):   # addendum 1
        T = fw.m.fluid.rho_g * Z[f'b_{st}'] ** 3 / (12 * fw.m.fluid.mu); k = T >= 1e-14; n = len(X)
        _, lab = connected_components(coo_matrix((np.ones(k.sum()), (si[k], sj[k])), shape=(n, n)), directed=False); return not np.isin(lab[edge], lab[s0]).any()
    for src in SRCS:
        s0 = int(net.wells[src]); dsrc = np.hypot(*(mid - X[s0]).T); Qs = {}; ISO = {st: isolated(st, s0) for st in ("pre", "GK9o2m", "G2")}
        for st in ("pre", "GK9o2m", "G2"):
            if ISO[st]: continue
            A = analyse(fw.m, Z[f"b_{st}"], mode="radial", well=src); q = np.abs(A["field"]["q"]) / abs(A["Q"]); q[~A["field"]["live"]] = 0; Qs[st] = q
        for st in ("GK9o2m", "G2"):
            if ISO["pre"] or ISO[st]:
                for var in ("primary", "indirect_only", "thr0.5"): cells.append(dict(seed=sd, source=src, state=st, variant=var, note="SOURCE ISOLATED"))
                continue
            q0, q1 = Qs["pre"], Qs[st]; lr = np.log10(np.maximum(q1, 1e-30)) - np.log10(np.maximum(q0, 1e-30)); fl = np.maximum(q0, q1) > 1e-4
            for var, thr, excl in (("primary", 0.3, False), ("indirect_only", 0.3, True), ("thr0.5", 0.5, False)):
                keep = ~bh & fl & (~direct[st] if excl else True); ch = keep & (lr > thr); cmp_ = keep & (np.abs(lr) <= 0.05)
                rec = dict(seed=sd, source=src, state=st, variant=var, n_changed=int(ch.sum()), n_comparison=int(cmp_.sum()))
                if ch.sum() >= 5 and cmp_.sum() > 0:
                    bi, bs = np.floor(dinj).astype(int), np.floor(dsrc / 2).astype(int); obs = float(np.median(dev[ch])); groups = []; merged = 0; nonull = False
                    need = pd.Series(list(zip(bi[ch], bs[ch]))).value_counts()
                    for (b_i, b_s), k in need.items():
                        cand = np.flatnonzero(cmp_ & (bi == b_i) & (bs == b_s))
                        if len(cand) == 0:
                            cand = np.flatnonzero(cmp_ & (bi == b_i)); merged += int(k)
                        if len(cand) == 0: nonull = True; break
                        groups.append((cand, int(k)))
                    if nonull: rec["note"] = "NO NULL"
                    else:
                        nulls = np.array([np.median(dev[np.concatenate([rng.choice(c, k, replace=len(c) < k) for c, k in groups])]) for _ in range(NDRAW)])
                        rec.update(median_d_changed=obs, null_median=float(np.median(nulls)), p=float(np.mean(nulls <= obs)), n_merged_source_bins=merged,
                                   median_dinj_changed=float(np.median(dinj[ch])), median_dsrc_changed=float(np.median(dsrc[ch])))
                else: rec["note"] = "< 5 changed segments" if ch.sum() < 5 else "no comparison segments"
                cells.append(rec)
    json.dump(dict(seed=sd, cells=cells, n_events=int(len(EV)), qc=dict(settings=settings(), n_steady=len(QC), all_ok=all(r["ok"] for r in QC), max_excursion=max(r["max_excursion"] for r in QC),
                   max_rel_residual=max(r["rel_residual"] for r in QC))), open(fn, "x", encoding="utf-8"), indent=1, default=float)
    print(sd, "done", len(QC), "solves, all ok", all(r["ok"] for r in QC), flush=True)
def verdicts(D):
    inc = D[D.p.notna()]; out = dict(n_cells=int(len(D)), n_included=int(len(inc)))
    if not len(inc): out["cell_verdict"] = "NOT EVALUABLE"; out["network_verdict"] = "NOT EVALUABLE"; return out
    fn_, ff_ = float(np.mean(inc.p < 0.05)), float(np.mean(inc.p > 0.95)); out.update(frac_p_lt_005=fn_, frac_p_gt_095=ff_)
    out["cell_verdict"] = "NEAR" if fn_ >= 0.7 else ("AWAY" if ff_ >= 0.7 else "NO DIFFERENCE")
    nets = inc.groupby("seed"); nn = na = 0; nnet = 0
    for sd, g in nets:
        nnet += 1; nn += int((g.p < 0.05).sum() >= 2); na += int((g.p > 0.95).sum() >= 2)
    need = 0.78 * nnet; out.update(n_networks_included=nnet, n_networks_near=nn, n_networks_away=na)
    out["network_verdict"] = "NEAR" if nn >= need else ("AWAY" if na >= need else "NO DIFFERENCE")
    out["verdict"] = out["cell_verdict"] if out["cell_verdict"] == out["network_verdict"] else "NOT ROBUST"
    out["by_source"] = {s: dict(n=int((inc.source == s).sum()), n_p_lt_005=int((inc[inc.source == s].p < 0.05).sum()), n_p_gt_095=int((inc[inc.source == s].p > 0.95).sum()),
                              median_p=float(inc[inc.source == s].p.median())) for s in SRCS if (inc.source == s).any()}
    return out
def summary():
    fs = os.path.join(OUTD, "summary.json"); assert not os.path.exists(fs)
    R = [json.load(open(os.path.join(OUTD, f"r{sd}.json"), encoding="utf-8")) for sd in SEEDS]
    D = pd.DataFrame([c for r in R for c in r["cells"]]); D.to_csv(os.path.join(OUTD, "cells.csv"), index=False, encoding="utf-8")
    S = {}
    for var in ("primary", "indirect_only", "thr0.5"):
        S[var] = {st: verdicts(D[(D.state == st) & (D.variant == var)]) for st in ("GK9o2m", "G2")}
        g, c = S[var]["GK9o2m"].get("verdict"), S[var]["G2"].get("verdict")
        S[var]["combined"] = ("NEAR EVENTS, ALSO WITHOUT BRIDGES" if g == "NEAR" and c == "NEAR" else ("NEAR EVENTS ONLY WITH BRIDGES" if g == "NEAR" else g))
    S["qc"] = dict(all_ok=all(r["qc"]["all_ok"] for r in R), n_steady=sum(r["qc"]["n_steady"] for r in R), max_excursion=max(r["qc"]["max_excursion"] for r in R))
    json.dump(S, open(fs, "x", encoding="utf-8"), indent=1, default=float); print(json.dumps(S, indent=1, default=float)[:4000])
if __name__ == "__main__":
    if sys.argv[1] == "run":
        for sd in [int(x) for x in sys.argv[2].split(",")]: job(sd)
    else: summary()
