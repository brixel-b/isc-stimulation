"""bnd1 (29 Dec 2026, bnd1_prereg.md, commit f5b9c03e): drained (B) vs closed (A) outer boundary; late-time levelling.
  run <seeds>  -> out/bnd1/c<seed>.npz, qc_<seed>.json: variant B curves (xh_curves_v1 set-up, every 160 m edge node held at dp = 0)
  summary      -> out/bnd1/pairs.csv, summary.json: M1 late-time slope, M2 amplitude at t*, M3 onset check; variant A = out/xh_curves_v1
Implementation details fixed here before any output (not spelled out in the pre-registration):
  - t* = the common record length used for the model curves (fw.src t*, = FLD3 t*, the shorter of the two field records), so field and
    model share the window in both epochs.
  - FLD3 sigma (pre_sigma, post_sigma; kPa) is the noise sigma of the epoch; field dp at t*/10 = the 31 s running median there.
  - slopes are fitted on the curves sampled at 20 log-spaced times in the window (field: 31 s running median; model: interpolated).
  - M3: the scen_v28 ON rule (on_onset, copied) on 1 s resampled model curves, theta = 3 max(pre_sigma/Qpre, post_sigma/Qpost).
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B bnd1.py run 27,59,...; python3 -I -B bnd1.py summary"""
import os, sys, json, glob, numpy as np, pandas as pd
for k, v in dict(P2N_BC="noflow", OVR_SITESEC="sitesec_v16", IV_T0="refit_v2", SITE_DX="0.25", TIME_SCHEME="trbdf2", OMP_NUM_THREADS="1").items(): os.environ[k] = v
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
sys.path[:0] = [WD, EX, os.path.dirname(EX)]
OUTD = os.path.join(EX, "out", "bnd1"); os.makedirs(OUTD, exist_ok=True)
SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]; SRCS = ["inj1p1", "inj1p4", "inj2p4"]; STATES = ["pre", "GK9o2m"]
def run(sd):
    fz, fq = os.path.join(OUTD, f"c{sd}.npz"), os.path.join(OUTD, f"qc_{sd}.json"); assert not os.path.exists(fz) and not os.path.exists(fq)
    import p2n_core as C
    from dfnhm.qc import transient_qc, settings, gate
    from dfnhm.flow import L_MIN
    CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"), encoding="utf-8")); I = C.setup_env("v16u8", CAL, 160)
    M = C.Model(I, sd); fw = M.fw; net = fw.m.net; X = np.asarray(net.nodes); lo, hi = X.min(0), X.max(0)
    edge = np.where((np.abs(X - lo) < 1e-6).any(1) | (np.abs(X - hi) < 1e-6).any(1))[0]; type(net).outer_nodes = property(lambda self: edge)   # variant B: drained edge
    Z = np.load(os.path.join(EX, "out", "scen_gk9_v28", "v16u8", f"seg_{sd}.npz")); assert np.array_equal(np.asarray(net.seg_i), Z["seg_i"])
    obs_all = [w for w in net.wells if w.startswith(("inj", "prp", "sbh"))]; D = {}; QC = {}
    for st in STATES:
        sol = fw.LT(fw.m, b=Z[f"b_{st}"], s=Z[f"s_{st}"]); assert len(sol.free) == len(X) - len(edge); qcs = []
        for src in SRCS:
            q0, q1, dur = fw.src[src]; q = q0 if st == "pre" else q1; Q = fw.PD.FAC * q * fw.PD.MLMIN / fw.cc.H
            t = np.asarray(fw.grid(1.0, dur, 12)); obs = [o for o in obs_all if o != src]; xh = fw.fxh(fw.m, src, obs, Q, t, sol)
            D[f"{st}|{src}|t"] = t; D[f"{st}|{src}|q_mL_min"] = np.array(q); D[f"{st}|{src}|{src}"] = np.asarray(xh["dp_well"]) / 1e3
            for o in obs: D[f"{st}|{src}|{o}"] = np.asarray(xh["dp_obs"][o]) / 1e3
            r = transient_qc(sol, t, {int(net.wells[src]): Q}); r.update(src=src, n_steps=int(len(t)), t_max=float(t[-1])); qcs.append(r)
        QC[st] = gate(*qcs)
    with open(fz, "xb") as h: np.savez(h, **D)
    json.dump(dict(seed=sd, variant="B drained edge", n_edge_nodes=int(len(edge)), qc=dict(settings=settings(), SITE_DX=os.environ["SITE_DX"], L_MIN=float(L_MIN), scheme=os.environ["TIME_SCHEME"],
                   time_grid=dict(t_min=1.0, per_decade=12, t_max="t* per source"), transient=QC)), open(fq, "x", encoding="utf-8"), indent=1, default=float)
    print(sd, "done; edge nodes", len(edge), "max mass err", max(r["rel_mass_error"] for v in QC.values() for r in v), flush=True)
ON_K, ON_HOLD, ON_SMOOTH, ON_BASE = 3.0, 60, 60, 10
def _rmed(x, n): return pd.Series(x).rolling(n, center=True, min_periods=1).median().values
def on_onset(t, x, Q, theta, tstar):   # copied from scen_v28 (= field_analysis/onset/onset.py), unchanged
    m = t <= tstar; t, x = t[m], np.nan_to_num(x[m], nan=np.nanmedian(x[m])); s = _rmed(x, ON_SMOOTH)
    p = (s - np.median(s[t <= ON_BASE])) / Q; above = (p > theta).astype(int)
    if len(above) < ON_HOLD: return np.nan
    c = np.convolve(above, np.ones(ON_HOLD, int), "valid"); j = np.where(c == ON_HOLD)[0]
    return float(t[j[0]]) if len(j) else np.inf
def slope(t, y, a, b):
    tt = np.geomspace(a, b, 20); yy = np.interp(tt, t, y)
    if np.any(~np.isfinite(yy)) or np.any(yy <= 0): return np.nan
    return float(np.polyfit(np.log10(tt), np.log10(yy), 1)[0])
def summary():
    fs = os.path.join(OUTD, "summary.json"); assert not os.path.exists(fs)
    P = pd.read_csv(os.path.join(EX, "out", "fld3", "pairs.csv"), encoding="utf-8"); P = P[P.source.isin(SRCS) & (P.class_3 == "both")]
    O = pd.read_csv(os.path.join(EX, "out", "onset", "pairs.csv"), encoding="utf-8").set_index(["source", "obs"])
    RAW = {"pre": os.path.join(ROOT, "isc_in", "src", "data", "pre_cri", "preCri", "01_raw files"), "post": os.path.join(ROOT, "isc_in", "src", "data", "post_cri", "postCri", "01_raw files")}
    A = {sd: np.load(os.path.join(EX, "out", "xh_curves_v1", f"c{sd}.npz")) for sd in SEEDS}; B = {sd: np.load(os.path.join(OUTD, f"c{sd}.npz")) for sd in SEEDS}
    def field(camp, src, test, obs):
        suf = "" if camp == "pre" else "_" + test.split("_")[-1]
        for kind in ("inj", "mon"):
            f = os.path.join(RAW[camp], src, f"cri_{src}_{kind}{suf}_bu.txt")
            if os.path.exists(f):
                d = pd.read_csv(f, sep="\t", encoding="utf-8"); c = obs[:4] + "_" + obs[4:]
                if c in d.columns: return d.e_time.values.astype(float), _rmed(d[c].values.astype(float), 31)
        return None, None
    rows = []
    for r in P.itertuples():
        for camp, st in (("pre", "pre"), ("post", "GK9o2m")):
            tf, yf = field(camp, r.source, r.post_test, r.obs)
            if tf is None: continue
            tstar = float(A[27][f"{st}|{r.source}|t"][-1]); ton = float(O.loc[(r.source, r.obs), f"ton_{camp}"]) if (r.source, r.obs) in O.index else np.nan
            sig = float(r.pre_sigma if camp == "pre" else r.post_sigma); q = float(r.Qpre if camp == "pre" else r.Qpost)
            a = max(10 * ton if np.isfinite(ton) else np.inf, tstar / 10); rec = dict(source=r.source, obs=r.obs, epoch=camp, tstar=tstar, t_on=ton, a=a)
            if not np.isfinite(a) or np.log10(tstar / a) < 0.5: rec["excluded"] = "late window < 0.5 decade or no onset"; rows.append(rec); continue
            if np.interp(tstar / 10, tf, yf) < 3 * sig: rec["excluded"] = "field dp < 3 sigma at t*/10"; rows.append(rec); continue
            sf = slope(tf, yf, a, tstar); ff = float(np.interp(tstar, tf, yf)); rec.update(s_field=sf, dp_field_tstar=ff)
            th = ON_K * max(r.pre_sigma / r.Qpre, r.post_sigma / r.Qpost)
            for var, CU in (("A", A), ("B", B)):
                ss, amp, tons = [], [], []
                for sd in SEEDS:
                    key = f"{st}|{r.source}|{r.obs}"
                    if key not in CU[sd]: continue
                    t = CU[sd][f"{st}|{r.source}|t"]; y = CU[sd][key]; s_ = slope(t, y, a, tstar)
                    if np.isfinite(s_): ss.append(s_); amp.append(abs(np.log10(max(np.interp(tstar, t, y), 1e-12) / ff)))
                    t1 = np.arange(0.0, np.floor(tstar) + 1.0); x1 = np.interp(t1, np.r_[0.0, t[t > 0]], np.r_[0.0, y[t > 0]]); tons.append(on_onset(t1, x1, q, th, tstar))
                    rec[f"s_{var}_{sd}"] = s_ if np.isfinite(s_) else np.nan; rec[f"ton_{var}_{sd}"] = tons[-1]
                rec[f"n_{var}"] = len(ss); rec[f"s_{var}"] = float(np.median(ss)) if len(ss) >= 5 else np.nan; rec[f"amp_{var}"] = float(np.median(amp)) if len(ss) >= 5 else np.nan
                rec[f"ton_{var}"] = float(np.median([x for x in tons if np.isfinite(x)])) if sum(np.isfinite(tons)) >= 5 else np.nan
            rows.append(rec)
    D = pd.DataFrame(rows); D.to_csv(os.path.join(OUTD, "pairs.csv"), index=False, encoding="utf-8"); S = {}
    for camp in ("pre", "post"):
        U = D[(D.epoch == camp) & D.s_field.notna() if "s_field" in D else (D.epoch == camp)]; U = U[U.s_A.notna() & U.s_B.notna()]
        eA = (U.s_A - U.s_field).abs(); eB = (U.s_B - U.s_field).abs(); better = 0; netrows = {}
        for sd in SEEDS:
            ea = (U[f"s_A_{sd}"] - U.s_field).abs().median(); eb = (U[f"s_B_{sd}"] - U.s_field).abs().median(); netrows[sd] = dict(A=float(ea), B=float(eb)); better += int(eb < ea)
        mB = float(eB.median()); v = "REPRODUCES THE LATE-TIME LEVELLING" if (mB <= 0.15 and better >= 7) else ("NO IMPROVEMENT" if better <= 2 else "PARTIAL")
        Vt = U[U.ton_A.notna() & U.ton_B.notna() & np.isfinite(U.ton_A) & np.isfinite(U.ton_B)]
        S[camp] = dict(n_pairs=int(len(U)), n_excluded=int((D.epoch == camp).sum() - len(U)), median_abs_dslope_A=float(eA.median()), median_abs_dslope_B=mB,
                       median_s_field=float(U.s_field.median()), median_s_A=float(U.s_A.median()), median_s_B=float(U.s_B.median()), networks_B_better=better, per_network=netrows, M1=v,
                       M2_median_abs_logratio_A=float(U.amp_A.median()), M2_median_abs_logratio_B=float(U.amp_B.median()),
                       M2="IMPROVED" if U.amp_A.median() - U.amp_B.median() >= 0.3 else "NOT IMPROVED",
                       M3_median_abs_dlog_ton=float(np.median(np.abs(np.log10(Vt.ton_B / Vt.ton_A)))) if len(Vt) else None, M3_n=int(len(Vt)))
    order = {"NO IMPROVEMENT": 0, "PARTIAL": 1, "REPRODUCES THE LATE-TIME LEVELLING": 2}
    S["M1_overall"] = min((S["pre"]["M1"], S["post"]["M1"]), key=lambda x: order[x])
    S["M3"] = "EARLY TIME UNCHANGED" if all(S[c]["M3_median_abs_dlog_ton"] is not None and S[c]["M3_median_abs_dlog_ton"] <= 0.05 for c in ("pre", "post")) else "EARLY TIME AFFECTED"
    # pre->post model onset change under A and B (pairs with both epochs)
    for var in ("A", "B"):
        w = D.pivot_table(index=["source", "obs"], columns="epoch", values=f"ton_{var}"); w = w.dropna()
        S[f"model_onset_change_{var}"] = float(np.median(np.log10(w["pre"] / w["post"]))) if len(w) else None
    S["qc"] = dict(all_ok=all(all(r["ok"] for v in json.load(open(f, encoding="utf-8"))["qc"]["transient"].values() for r in v) for f in glob.glob(os.path.join(OUTD, "qc_*.json"))),
                   max_mass_err=max(r["rel_mass_error"] for f in glob.glob(os.path.join(OUTD, "qc_*.json")) for v in json.load(open(f, encoding="utf-8"))["qc"]["transient"].values() for r in v))
    json.dump(S, open(fs, "x", encoding="utf-8"), indent=1, default=float); print(json.dumps({k: (v if not isinstance(v, dict) else {kk: vv for kk, vv in v.items() if kk != "per_network"}) for k, v in S.items()}, indent=1, default=float))
if __name__ == "__main__":
    if sys.argv[1] == "run":
        for sd in [int(x) for x in sys.argv[2].split(",")]: run(sd)
    else: summary()
