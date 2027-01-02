"""bneck_checks_v7 (2 Jan 2027; bneck_checks_amend5.md) = v6 + the check-3 column d_off renamed dist_off before the check-4 merge; merged
table written to pairs_v7.csv. v6 docstring follows.
bneck_checks_v6 (2 Jan 2027; bneck_checks_amend4.md) = v5 + onset mode skips and lists pair-states absent from the check-3 rows (QC-excluded);
amendment 4 listed in the summary. v5 docstring follows.
bneck_checks_v5 (2 Jan 2027; bneck_checks_amend3.md) = v4 + pair-states whose steady solves fail the gate are excluded and listed
(qc_excluded) instead of stopping the run. v4 docstring follows.
bneck_checks_v4 (2 Jan 2027; bneck_checks_amend2.md) = bneck_checks_v3 + pairs connected only by the step: step share undefined, flagged
"connection_created" (no pre-step solve). v3 docstring follows.
bneck_checks_v3 (2 Jan 2027; v16u10_prereg.md stage 1b item 4) = bneck_checks_v2 with the calibration file, step states and path maps as
arguments (--cal-file, --states, --pathmaps; networks from the path-map summary unless --seeds), provenance stored. Checks, thresholds and
definitions unchanged (bneck_checks_prereg.md + amend1). Check on C0: rows must equal bneck_checks_v1's (check_bneck_v3.py).
usage (from dfnhm/examples/field_analysis/windows):
  python3 -I -B bneck_checks_v3.py steady --cal-file <choice.json> --states <step states folder> --pathmaps <pathmaps_v2 folder> --out <abs folder> --np N
  python3 -I -B bneck_checks_v3.py summary ... (same arguments)
--- bneck_checks_v2 docstring follows ---
bneck_checks_v2.py (2 Jan 2027; bneck_checks_prereg.md + bneck_checks_amend1.md: pair-states whose pathmaps bottleneck has T < 1e-14 are
listed as disconnected and skipped). v1 docstring follows.
bneck_checks_v1.py (2 Jan 2027; bneck_checks_prereg.md): four checks of the bottleneck (maximin) diagnostic on v16u9.
Check 1 breadth of log T; check 2 share of the two-point steady flow through the bottleneck; check 3 response of C_eff to T x 10 on the
bottleneck vs the path's median segment vs a nearby off-path segment; check 4 response of the pair's onset to the same perturbations.
Pairs, states and bottlenecks are read from out/pathmaps_v1 and out/scen_gk9_v29_seq (nothing re-selected).
usage (from dfnhm/examples/field_analysis/windows):
  python3 -I -B bneck_checks_v1.py steady --np N [--out DIR]   checks 1-3 -> DIR/steady_<seed>.json
  python3 -I -B bneck_checks_v1.py onset  --np N [--out DIR]   check 4    -> DIR/onset_<seed>.json
  python3 -I -B bneck_checks_v1.py summary [--out DIR]         readings   -> DIR/pairs.csv, DIR/summary.json
DIR defaults to out/bneck_checks_v1 (absolute path required if given). Each network runs in its own process."""
import os, sys, json, argparse
from pathlib import Path
import numpy as np

WD = Path(__file__).resolve().parent; EX = WD.parents[1]; ROOT = EX.parents[1]
sys.path[:0] = [str(WD), str(EX), str(EX.parent), str(ROOT), str(EX / "field_analysis")]
A = argparse.ArgumentParser(); A.add_argument("mode", choices=["steady", "onset", "summary"]); A.add_argument("--np", type=int, default=2)
A.add_argument("--out", required=True); A.add_argument("--seeds", default=""); A.add_argument("--cal-file", required=True); A.add_argument("--states", required=True)
A.add_argument("--pathmaps", required=True); a = A.parse_args()
_rp = lambda p: (Path(p) if Path(p).is_absolute() else EX / "out" / p).resolve()
CALF, SQ, PM = _rp(a.cal_file), _rp(a.states) / "v16u8", _rp(a.pathmaps)
OUT = Path(a.out); assert OUT.is_absolute(), OUT; OUT.mkdir(parents=True, exist_ok=True)
SEEDS = [int(s) for s in a.seeds.split(",")] if a.seeds else sorted(int(k) for k in json.loads((PM / "summary.json").read_text(encoding="utf-8"))["per_network"]); ORDER = ["HS2", "HS4", "HS5", "HS3", "HS8", "HS1"]; STATES = ["pre"] + [f"after_{h}" for h in ORDER]
ENVV = dict(P2N_BC="noflow", IV_T0="refit_v2", OVR_SITESEC="sitesec_v17", LINK_FILE=str(EX / "out" / "link_inj2p4_v1.json"))
T_OPEN = 1e-14; FAC = 10.0


def setup(sd):
    os.environ.update(ENVV)
    import p2n_core as C
    CAL = json.loads(CALF.read_text(encoding="utf-8")); I = C.setup_env("v16u8", CAL, 160)
    _rc = json.loads((SQ / f"r{sd}.json").read_text(encoding="utf-8"))["cal"]; assert (float(_rc["M14_SHIFT"]), float(_rc["H"]), int(_rc["LINE"])) == (float(CAL["M14_SHIFT"]), float(CAL["H"]), int(CAL["LINE"])), ("states built at", _rc)
    M = C.Model(I, sd); fw = M.fw; net = fw.m.net
    assert "sitesec_v17" in fw.Z.__name__, fw.Z.__name__
    Zs = np.load(SQ / f"seg_{sd}.npz"); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j); assert np.array_equal(Zs["seg_i"], si)
    Pz = np.load(PM / f"paths_{sd}.npz", allow_pickle=False); assert np.array_equal(Pz["seg_i"], si)
    S = json.loads((PM / "summary.json").read_text(encoding="utf-8"))["per_network"][str(sd)]
    import rebuild_io_v2 as RIO
    prov = RIO.provenance([CALF, SQ / f"seg_{sd}.npz", SQ / f"r{sd}.json", PM / "summary.json", PM / f"paths_{sd}.npz"],
                          dict(M14_SHIFT=float(CAL["M14_SHIFT"]), H=float(CAL["H"]), LINE=int(CAL["LINE"])), cal_file=str(CALF), states=str(SQ), networks=[sd])
    return C, M, fw, net, Zs, Pz, S, si, sj, dict(CAL=CAL, provenance=prov)


def records(fw, S):
    """one record per pair-state: (hs, tag, state name, source, responder, bottleneck segment)"""
    out = []
    for k, h in enumerate(ORDER):
        for tag, stt in (("before", STATES[k]), ("after", STATES[k + 1])):
            d = S[f"{h}_{tag}"]
            for resp, b in d["bottlenecks"].items():
                out.append(dict(hs=h, tag=tag, state=stt, src=d["source"], resp=resp, seg_bn=int(b["seg"]), logT_bn_pathmaps=float(b["logT"])))
    return out


def controls(r, lT, bh, Pz, X, si, sj, open_nb, path_segs):
    """median path segment and off-path control (bneck_checks_prereg.md, check 3)"""
    ps = np.array(sorted(path_segs), int); ps = ps[~bh[ps]]
    o = ps[np.lexsort((ps, np.round(lT[ps], 9)))]; med = int(o[(len(o) - 1) // 2])
    used = Pz[f"path_{r['hs']}_{r['tag']}"].astype(bool); kb = r["seg_bn"]
    mid = 0.5 * (X[si] + X[sj]); d = np.linalg.norm(mid[:, :2] - mid[kb, :2], axis=1); dl = np.abs(lT - lT[kb])
    cand = np.flatnonzero(open_nb & ~used & (d <= 5.0) & (dl <= 0.5)); cand = cand[cand != kb]
    off = int(cand[np.lexsort((cand, np.round(d[cand], 9), np.round(dl[cand], 9)))][0]) if len(cand) else None
    return med, off


def path_of(r, lT, bh, si, sj, n, wells):
    """maximin path between source and responder (the pathmaps_v1 rule), as a list of segments incl. boreholes"""
    wc = np.where(bh, lT.max() + 5, lT); od = np.lexsort((np.arange(len(wc)), -np.round(wc, 9))); par = np.arange(n); adj = [[] for _ in range(n)]

    def f(x):
        while par[x] != x: par[x] = par[par[x]]; x = par[x]
        return x
    for e in od:
        u, v = f(si[e]), f(sj[e])
        if u == v: continue
        par[u] = v; adj[si[e]].append((sj[e], e)); adj[sj[e]].append((si[e], e))
    a0, a1 = wells[r["src"]], wells[r["resp"]]; prev = {a0: (-1, -1)}; st = [a0]
    while st:
        x = st.pop()
        for y, e in adj[x]:
            if y not in prev: prev[y] = (x, e); st.append(y)
    es, x = [], a1
    while x != a0: x, e = prev[x]; es.append(e)
    nb = [e for e in es if not bh[e]]; kmin = min(nb, key=lambda e: (round(float(wc[e]), 9), e))
    return es, int(kmin)


def run_steady(sd):
    C, M, fw, net, Zs, Pz, S, si, sj, info = setup(sd)
    from dfnhm import steady
    from dfnhm.flow import conductance
    from dfnhm.qc import gate, settings, TOL_STEADY
    fo = OUT / f"steady_{sd}.json"; assert not fo.exists(), fo
    rg, mu = fw.m.fluid.rho_g, fw.m.fluid.mu; X = np.asarray(net.nodes); n = len(X); bh = np.asarray(Zs["bh"], bool)
    wells = {o: int(net.wells[o]) for o in net.wells}; QC = []

    def solve(T, s, t):
        dn, dv = [s, t], [1.0, 0.0]
        p, o = steady.solve(net, T, dn, dv, t_connect=T_OPEN); r = steady.steady_qc(net, T, p, dn, o, dir_vals=dv, t_connect=T_OPEN)
        live = np.isfinite(p); exc = float(max(0.0, np.max(0.0 - p[live]), np.max(p[live] - 1.0)))
        A_, B_ = abs(float(o[s])), abs(float(o[t])); ce = 0.5 * (A_ + B_)
        c = conductance(net, T); q = c * (np.nan_to_num(p[si]) - np.nan_to_num(p[sj])); q[~(live[si] & live[sj])] = 0.0
        inc = np.flatnonzero((si == s) | (sj == s)); qs = abs(float(np.sum(np.where(si[inc] == s, q[inc], -q[inc]))))
        r.update(max_excursion=exc, ceff_rel_err=abs(A_ - B_) / ce, segflux_vs_ceff=abs(qs - A_) / A_,
                 ok=bool(r["rel_residual"] <= TOL_STEADY and r["dir_balance"] <= 1e-3 and r.get("out_vs_flux", 0) <= 1e-3 and exc <= 1e-8
                         and abs(A_ - B_) / ce <= 1e-3 and abs(qs - A_) / A_ <= 1e-3))
        QC.append({k: (float(v) if isinstance(v, (np.floating, float)) else v) for k, v in r.items() if k in
                   ("rel_residual", "dir_balance", "out_vs_flux", "max_excursion", "ceff_rel_err", "segflux_vs_ceff", "ok")})
        gate(r); return ce, p, q

    lTs = {st: np.log10(rg * Zs[f"b_{st}"] ** 3 / (12 * mu)) for st in STATES}
    breadth = {}
    for st in STATES:
        m = (lTs[st] >= np.log10(T_OPEN)) & ~bh; q10, q90 = np.percentile(lTs[st][m], [10, 90]); breadth[st] = dict(q10=float(q10), q90=float(q90), range=float(q90 - q10))
    rows, disc, qc_excl = [], [], []
    for r in records(fw, S):
        if r["logT_bn_pathmaps"] < np.log10(T_OPEN): disc.append(r); continue     # amendment 1
        nq0 = len(QC)   # amendment 3: a pair-state whose solves fail the gate is excluded and listed with its QC values
        try:
            b0 = np.asarray(Zs[f"b_{r['state']}"], float); T0 = rg * b0 ** 3 / (12 * mu); lT = np.log10(T0)
            es, kb = path_of(r, lT, bh, si, sj, n, wells); assert kb == r["seg_bn"], (sd, r, kb)      # same bottleneck as pathmaps_v1
            nbp = np.array([e for e in es if not bh[e]], int); pr = np.percentile(lT[nbp], [10, 90])
            open_nb = (lT >= np.log10(T_OPEN)) & ~bh
            med, off = controls(r, lT, bh, Pz, X, si, sj, open_nb, es)
            s, t = wells[r["src"]], wells[r["resp"]]
            ce, p, q = solve(T0, s, t)
            dp = np.abs(np.nan_to_num(p[si]) - np.nan_to_num(p[sj]))
            rec = dict(r, seed=sd, logT_bn=float(lT[kb]), n_path=len(es), n_path_nobh=int(len(nbp)), path_q10=float(pr[0]), path_q90=float(pr[1]),
                       path_range=float(pr[1] - pr[0]), logCeff=float(np.log10(ce)), f_bn=float(abs(q[kb]) / ce),
                       dp_bn_over_path_median=float(dp[kb] / np.median(dp[nbp])) if np.median(dp[nbp]) > 0 else None,
                       seg_med=med, logT_med=float(lT[med]), seg_off=off, logT_off=(float(lT[off]) if off is not None else None),
                       d_off=(float(np.linalg.norm((0.5 * (X[si[off]] + X[sj[off]]) - 0.5 * (X[si[kb]] + X[sj[kb]]))[:2])) if off is not None else None))
            for lab, e in (("bn", kb), ("med", med), ("off", off)):
                if e is None: rec[f"S_{lab}"] = None; continue
                T1 = T0.copy(); T1[e] *= FAC; c1, _, _ = solve(T1, s, t); rec[f"S_{lab}"] = float(np.log10(c1) - np.log10(ce))
            if r["tag"] == "after":                                   # check 2, descriptive: share of the step's change in log C_eff carried by the path
                kprev = STATES[ORDER.index(r["hs"])]; Tb = rg * np.asarray(Zs[f"b_{kprev}"], float) ** 3 / (12 * mu)
                from dfnhm.paths_graph import Forest
                if not Forest(si, sj, np.log10(Tb), bh).connected(s, t):                      # amendment 2: connection created by the step
                    rec.update(connection_created=True, dlogC_step=None, dlogC_path_only=None, share_path=None)
                else:
                    cb, _, _ = solve(Tb, s, t); Tm = Tb.copy(); Tm[es] = T0[es]; cm, _, _ = solve(Tm, s, t); dtot = np.log10(ce) - np.log10(cb)
                    rec.update(connection_created=False, dlogC_step=float(dtot), dlogC_path_only=float(np.log10(cm) - np.log10(cb)),
                               share_path=(float((np.log10(cm) - np.log10(cb)) / dtot) if abs(dtot) >= 0.05 else None))
            rows.append(rec)
        except RuntimeError as err:
            qc_excl.append(dict(r, seed=sd, gate_message=str(err)[-600:], failed=[q for q in QC[nq0:] if not q.get("ok", True)])); del QC[nq0:]
    json.dump(dict(seed=sd, breadth=breadth, rows=rows, disconnected=disc, qc_excluded=qc_excl, info=info,
                   qc=dict(n_solves=len(QC), all_ok=all(q["ok"] for q in QC), worst={k: max(q[k] for q in QC) for k in QC[0] if k != "ok"},
                           scheme="steady (dfnhm.steady.solve)", t_connect=T_OPEN, tol_steady=TOL_STEADY, settings=settings())),
              open(fo, "x", encoding="utf-8"), indent=1, default=float)
    print(sd, "steady done", len(rows), "pair-states", len(QC), "solves", flush=True)


def run_onset(sd):
    C, M, fw, net, Zs, Pz, S, si, sj, info = setup(sd)
    from dfnhm.qc import transient_qc, gate, settings
    fo = OUT / f"onset_{sd}.json"; assert not fo.exists(), fo
    st_rows = {(r["hs"], r["tag"], r["resp"]): r for r in json.loads((OUT / f"steady_{sd}.json").read_text(encoding="utf-8"))["rows"]}
    rg, mu = fw.m.fluid.rho_g, fw.m.fluid.mu; QC, rows, skipped, done_src = [], [], [], set()

    def onset(b, s_, src, resp):
        fw.properties = lambda *args, **kw: (b, s_); M.pairs = [(src, resp)]
        f = M.features(np.zeros(2 * C.NE))[(src, resp)]; return f["log_ton"] if f["resp"] else np.nan

    for r in records(fw, S):
        if r["logT_bn_pathmaps"] < np.log10(T_OPEN): continue     # amendment 1
        key = (r["hs"], r["tag"], r["resp"])
        if key not in st_rows: skipped.append(dict(r, reason="not in check-3 rows")); continue     # amendment 4
        sr = st_rows[key]
        if (r["src"], r["resp"]) not in M.sig or r["src"] not in M.q: skipped.append(dict(r, reason="pair not in field pair table")); continue
        b0 = np.asarray(Zs[f"b_{r['state']}"], float); s0 = np.asarray(Zs[f"s_{r['state']}"], float)
        if (r["src"], r["state"]) not in done_src:                                           # transient QC on the source's base run
            sol = fw.LT(fw.m, b=b0, s=s0); q0, q1, dur = fw.src[r["src"]]; Q = fw.PD.FAC * q0 * fw.PD.MLMIN / fw.cc.H; tt = np.asarray(fw.grid(1.0, dur, 12))
            qc = transient_qc(sol, tt, {int(net.wells[r["src"]]): Q}); qc.update(src=r["src"], state=r["state"]); QC.append(qc); gate(qc); done_src.add((r["src"], r["state"]))
        t0 = onset(b0, s0, r["src"], r["resp"]); rec = dict(r, seed=sd, log_ton=float(t0))
        for lab in ("bn", "med", "off"):
            e = r["seg_bn"] if lab == "bn" else sr[f"seg_{lab}"]
            if e is None or not np.isfinite(t0): rec[f"d_{lab}"] = None; continue
            b1 = b0.copy(); b1[e] *= FAC ** (1.0 / 3.0); t1 = onset(b1, s0, r["src"], r["resp"]); rec[f"d_{lab}"] = float(t1 - t0) if np.isfinite(t1) else None
        rows.append(rec)
    json.dump(dict(seed=sd, rows=rows, skipped=skipped, info=info,
                   qc=dict(n_sources=len(QC), all_ok=all(bool(q["ok"]) for q in QC), worst_rel_mass_error=max(float(q["rel_mass_error"]) for q in QC) if QC else None,
                           time_grid=dict(t_min=1.0, per_decade=12), settings=settings())),
              open(fo, "x", encoding="utf-8"), indent=1, default=float)
    print(sd, "onset done", len(rows), "pair-states,", len(skipped), "skipped", flush=True)


def summary():
    import pandas as pd
    from scipy.stats import spearmanr
    st = [json.loads((OUT / f"steady_{s}.json").read_text(encoding="utf-8")) for s in SEEDS]
    D = pd.DataFrame([r for j in st for r in j["rows"]]).rename(columns={"d_off": "dist_off"})     # amendment 5
    on = [OUT / f"onset_{s}.json" for s in SEEDS]
    if all(p.exists() for p in on):
        O = pd.DataFrame([r for p in on for r in json.loads(p.read_text(encoding="utf-8"))["rows"]])
        D = D.merge(O[["seed", "hs", "tag", "resp", "log_ton", "d_bn", "d_med", "d_off"]], on=["seed", "hs", "tag", "resp"], how="left")
    D.to_csv(OUT / "pairs_v7.csv", index=False)
    br = {f"{j['seed']}:{k}": v["range"] for j in st for k, v in j["breadth"].items()}
    c1 = dict(reading="BROAD" if min(br.values()) >= 2.0 else "NOT BROAD", network_ranges=br, failing=[k for k, v in br.items() if v < 2.0],
              path_range_median=float(D.path_range.median()))
    c2 = dict(median_f=float(D.f_bn.median()), median_f_before=float(D[D.tag == "before"].f_bn.median()), median_f_after=float(D[D.tag == "after"].f_bn.median()),
              n=int(len(D))); c2["reading"] = "FUNNELLED" if c2["median_f"] >= 0.8 else "NOT FUNNELLED"
    sp = D.share_path.dropna() if "share_path" in D else []; c2["descriptive_share_path_median"] = float(sp.median()) if len(sp) else None; c2["n_share"] = int(len(sp))
    per = {int(s): dict(bn=float(g.S_bn.median()), med=float(g.S_med.median()), off=float(g.S_off.dropna().median()) if g.S_off.notna().any() else None) for s, g in D.groupby("seed")}
    wins = sum(1 for v in per.values() if v["off"] is not None and v["bn"] > v["med"] and v["bn"] > v["off"])
    c3 = dict(median_S_bn=float(D.S_bn.median()), median_S_med=float(D.S_med.median()), median_S_off=float(D.S_off.dropna().median()),
              n_off_missing=int(D.S_off.isna().sum()), per_network=per, networks_bn_above_both=wins)
    c3["reading"] = "BOTTLENECK CONTROLS" if c3["median_S_bn"] > 0.5 and wins >= 3 else "NOT"
    out = dict(amendments=["bneck_checks_amend1.md", "bneck_checks_amend2.md", "bneck_checks_amend3.md", "bneck_checks_amend4.md", "bneck_checks_amend5.md"], n_qc_excluded=int(sum(len(j.get("qc_excluded", [])) for j in st)),
               qc_excluded=[dict(seed=x["seed"], hs=x["hs"], tag=x["tag"], resp=x["resp"]) for j in st for x in j.get("qc_excluded", [])], n_connection_created=int(D.get("connection_created", pd.Series(dtype=bool)).fillna(False).astype(bool).sum()), n_disconnected=int(sum(len(j.get("disconnected", [])) for j in st)),
               disconnected=[dict(seed=j["seed"], hs=r["hs"], tag=r["tag"], resp=r["resp"], logT_bn=r["logT_bn_pathmaps"]) for j in st for r in j.get("disconnected", [])],
               prereg="bneck_checks_prereg.md", check1=c1, check2=c2, check3=c3,
               descriptive=dict(dp_bn_over_path_median=float(D.dp_bn_over_path_median.dropna().median())),
               qc=dict(steady_all_ok=all(j["qc"]["all_ok"] for j in st)))
    if "d_bn" in D:
        E = D.dropna(subset=["d_bn"]); rho = spearmanr(E.d_bn, E.S_bn).correlation if len(E) > 2 else None
        c4 = dict(median_abs_d_bn=float(E.d_bn.abs().median()), median_abs_d_med=float(D.d_med.dropna().abs().median()),
                  median_abs_d_off=float(D.d_off.dropna().abs().median()), spearman_d_S=(float(rho) if rho is not None else None), n=int(len(E)),
                  n_skipped=int(sum(len(json.loads(p.read_text(encoding="utf-8"))["skipped"]) for p in on)))
        c4["reading"] = "TIMING FOLLOWS" if (c4["median_abs_d_bn"] > c4["median_abs_d_med"] and c4["median_abs_d_bn"] > c4["median_abs_d_off"]
                                              and rho is not None and rho <= -0.5) else "NOT"
        out["check4"] = c4; out["qc"]["onset_all_ok"] = all(json.loads(p.read_text(encoding="utf-8"))["qc"]["all_ok"] for p in on)
    fs = OUT / "summary.json"; assert not fs.exists(), fs
    json.dump(out, open(fs, "x", encoding="utf-8"), indent=1, default=float); print(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    if a.mode == "summary": summary(); sys.exit()
    from multiprocessing import Pool
    job = run_steady if a.mode == "steady" else run_onset
    with Pool(min(a.np, len(SEEDS)), maxtasksperchild=1) as p: p.map(job, SEEDS, chunksize=1)
