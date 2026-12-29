"""cp_upscale_v3 (29 Dec 2026; amendment 2: two-point balance limit 1e-3, C_eff = mean of |source|,|target| flux with their relative difference stored; amendment 1: gate on the pre-registered max-principle tolerance 1e-8, not steady_qc's 1e-9 count; outputs out/cp_upscale_v2): critical-path upscaling test, pre-registered in cp_upscale_prereg.md (commit 1dac09c2, written before this script).
Per network (python3 -I -B cp_upscale.py <seed> ...): for the 38 pairs (stimulated interval -> K9o2 target, scen_v28 k9 records) and the states
pre' and GK9o2m (out/scen_gk9_v28):
  C_eff  two-point steady conductance: head 1 at the source well node, 0 at the target well node, no-flow outer boundary, gated steady solver
         (dfnhm.steady.solve, t_connect 1e-14, steady_qc + maximum principle 1e-8); C_eff = net outflow of the source node. S2: outer edge drained
         (bounding-box nodes at head 0, as bnd1).
  graph  segments with T >= 1e-14 (boreholes as conduits), maximum spanning tree, ties by rounded log T then segment id (critbond_v2):
         T_c (critical bond of the widest path) and the arithmetic, geometric, harmonic means of T over the widest path's segments.
         S1: weights T/max(L, L_MIN) (dfnhm.flow.conductance). S3: graph cut 1e-16.
  local  mean over the segments incident to the source well node of (log T after - log T before).
  Descriptive extras (not in the pre-registration, labelled desc_): path means without borehole segments; local gain without borehole segments.
QC record (key qc) with every solve, gated; dfnhm.qc.settings(). -> out/cp_upscale/p<seed>.json
Stats (python3 -I -B cp_upscale.py stats): H1, H2, H3 and S1-S3 as pre-registered -> out/cp_upscale/pairs.csv, summary.json"""
import os, sys, json, numpy as np
for k, v in dict(P2N_BC="noflow", OVR_SITESEC="sitesec_v16", IV_T0="refit_v2").items(): os.environ[k] = v
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); sys.path[:0] = [WD, EX, os.path.dirname(EX)]
OUTD = os.path.join(EX, "out", "cp_upscale_v3"); os.makedirs(OUTD, exist_ok=True)
SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]


def run_seed(sd):
    import networkx as nx
    import p2n_core as C
    from dfnhm import steady
    from dfnhm.flow import conductance
    from dfnhm.qc import gate, settings, TOL_STEADY, TOL_BAL
    fo = os.path.join(OUTD, f"p{sd}.json"); assert not os.path.exists(fo)
    CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"), encoding="utf-8")); I = C.setup_env("v16u8", CAL, 160)
    M = C.Model(I, sd); fw = M.fw; net = fw.m.net; si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j)
    X = np.asarray(net.nodes); lo, hi = X.min(0), X.max(0); edge = np.where((np.abs(X - lo) < 1e-6).any(1) | (np.abs(X - hi) < 1e-6).any(1))[0]
    Z = np.load(os.path.join(EX, "out", "scen_gk9_v28", "v16u8", f"seg_{sd}.npz")); assert np.array_equal(si, Z["seg_i"]); bh = np.asarray(fw.S["bh"], bool)
    R = json.load(open(os.path.join(EX, "out", "scen_gk9_v28", "v16u8", f"r{sd}.json"), encoding="utf-8"))
    T = {k: fw.m.fluid.rho_g * Z[f"b_{k}"] ** 3 / (12 * fw.m.fluid.mu) for k in ("pre", "GK9o2m")}
    QC = []

    def solve(Tk, s, t, drained):
        dn = [s, t] + ([int(e) for e in edge if e not in (s, t)] if drained else []); dv = [1.0] + [0.0] * (len(dn) - 1)
        p, o = steady.solve(net, Tk, dn, dv, t_connect=1e-14); r = steady.steady_qc(net, Tk, p, dn, o, dir_vals=dv, t_connect=1e-14)
        v = np.asarray(dv); live = np.isfinite(p); exc = float(max(0.0, np.max(v.min() - p[live]), np.max(p[live] - v.max())) / (v.max() - v.min()))
        r.update(max_excursion=exc, ok_steady_qc_1e9=r["ok"], ok=bool(r["rel_residual"] <= TOL_STEADY and r["dir_balance"] <= 1e-3 and r.get("out_vs_flux", 0) <= 1e-3 and exc <= 1e-8)); a, b = abs(float(o[s])), abs(float(o[t])); r["drained"] = drained; r["ceff_rel_err"] = 0.0 if drained else abs(a - b) / (0.5 * (a + b)); QC.append(r); gate(r); return a if drained else 0.5 * (a + b)   # drained edge (S2): C_eff = source outflow (the edge takes part of it)

    def graph(w, tmin, Tk):
        G = nx.Graph()
        for e in np.flatnonzero(Tk >= tmin):
            a, b = int(si[e]), int(sj[e])
            if a != b and (not G.has_edge(a, b) or w[e] > G[a][b]["w"]): G.add_edge(a, b, w=float(w[e]), seg=int(e))
        return G

    def widest(G, s, t, w):
        if not (s in G and t in G and nx.has_path(G, s, t)): return None
        Tm = nx.maximum_spanning_tree(G, weight="w"); p = nx.shortest_path(Tm, s, t); es = np.array([Tm[a][b]["seg"] for a, b in zip(p[:-1], p[1:])])
        kc = min(es, key=lambda e: (round(float(np.log10(w[e])), 9), e)); return es, kc

    def gq(w, es, kc, Tk):
        x = w[es]; xn = w[es[~bh[es]]] if (~bh[es]).any() else x
        return dict(logTc=float(np.log10(w[kc])), log_arith=float(np.log10(x.mean())), log_geo=float(np.log10(x).mean()), log_harm=float(np.log10(1 / np.mean(1 / x))),
                    desc_log_arith_nobh=float(np.log10(xn.mean())), desc_log_geo_nobh=float(np.log10(xn).mean()), desc_log_harm_nobh=float(np.log10(1 / np.mean(1 / xn))),
                    n_path=int(len(es)), n_path_bh=int(bh[es].sum()), crit_is_bh=bool(bh[kc]))
    G = {(st, var): graph(*(lambda Tk: {"P": (Tk, 1e-14), "S1": (conductance(net, Tk), 1e-14), "S3": (Tk, 1e-16)}[var])(T[st]), T[st])
         for st in T for var in ("P", "S1", "S3")}
    rows = []
    for hs, kv in R["k9"].items():
        if not kv.get("target"): continue
        s, t = int(net.wells[fw.Z.INJ[hs]]), int(net.wells[kv["target"]])
        inc = np.flatnonzero((si == s) | (sj == s)); dl = np.log10(T["GK9o2m"][inc]) - np.log10(T["pre"][inc])
        rec = dict(seed=sd, hs=hs, source=fw.Z.INJ[hs], target=kv["target"], local_gain=float(dl.mean()), n_incident=int(len(inc)), n_incident_bh=int(bh[inc].sum()),
                   desc_local_gain_nobh=float(dl[~bh[inc]].mean()) if (~bh[inc]).any() else None)
        for st, tag in (("pre", "pre"), ("GK9o2m", "post")):
            for var in ("P", "S1", "S3"):
                w = {"P": T[st], "S1": conductance(net, T[st]), "S3": T[st]}[var]; r = widest(G[(st, var)], s, t, w)
                rec[f"{tag}_{var}_connected"] = r is not None
                if r is not None:
                    for k, v in gq(w, *r, T[st]).items(): rec[f"{tag}_{var}_{k}"] = v
            if rec[f"{tag}_P_connected"]:
                rec[f"{tag}_logCeff"] = float(np.log10(solve(T[st], s, t, False))); rec[f"{tag}_S2_logCeff"] = float(np.log10(solve(T[st], s, t, True)))
        rows.append(rec)
    json.dump(dict(seed=sd, rows=rows, qc=dict(n_solves=len(QC), all_ok=all(q["ok"] for q in QC), worst_rel_residual=max(q["rel_residual"] for q in QC),
                                               worst_balance=max(q["dir_balance"] for q in QC), worst_excursion=max(q["max_excursion"] for q in QC), worst_ceff_rel_err=max(q["ceff_rel_err"] for q in QC),
                                               scheme="steady (dfnhm.steady.solve)", t_connect=1e-14, tol_steady=TOL_STEADY, tol_bal=1e-3, settings=settings())),
              open(fo, "x", encoding="utf-8"), indent=1, default=float)
    print(sd, "done", len(rows), "pairs", len(QC), "solves", flush=True)


def stats():
    import pandas as pd
    from scipy.stats import spearmanr
    fs, fp = os.path.join(OUTD, "summary.json"), os.path.join(OUTD, "pairs.csv"); assert not os.path.exists(fs)
    J = [json.load(open(os.path.join(OUTD, f"p{s}.json"), encoding="utf-8")) for s in SEEDS]; assert all(j["qc"]["all_ok"] for j in J)
    D = pd.DataFrame([r for j in J for r in j["rows"]]); D.to_csv(fp, index=False, encoding="utf-8"); rng = np.random.default_rng(20261229)

    def long(var, ckey):
        L = []
        for tag in ("pre", "post"):
            d = D[D[f"{tag}_P_connected"] & D[f"{tag}_{var}_connected"]]
            L.append(pd.DataFrame(dict(seed=d.seed, y=d[f"{tag}_{ckey}"], Tc=d[f"{tag}_{var}_logTc"], arith=d[f"{tag}_{var}_log_arith"],
                                       geo=d[f"{tag}_{var}_log_geo"], harm=d[f"{tag}_{var}_log_harm"])))
        return pd.concat(L, ignore_index=True)

    def boot(L, f):
        out = []
        for _ in range(2000):
            ss = rng.choice(SEEDS, len(SEEDS), replace=True); out.append(f(pd.concat([L[L.seed == s] for s in ss], ignore_index=True)))
        return [float(np.nanpercentile(out, 2.5)), float(np.nanpercentile(out, 97.5))]
    slope = lambda L: float(np.polyfit(L.Tc, L.y, 1)[0])

    def lono(L, col):
        e = []
        for s in SEEDS:
            tr, te = L[L.seed != s], L[L.seed == s]
            if len(te): a, b = np.polyfit(tr[col], tr.y, 1); e.extend((te.y - (a * te[col] + b)).tolist())
        return float(np.sqrt(np.mean(np.square(e))))

    def h12(var, ckey):
        L = long(var, ckey); rho = float(spearmanr(L.Tc, L.y)[0]); sl = slope(L); ci = boot(L, slope)
        h1 = "SUPPORTED" if rho >= 0.7 and ci[0] <= 1 <= ci[1] else ("PARTLY" if rho >= 0.7 else "NOT SUPPORTED")
        rm = {c: lono(L, c) for c in ("Tc", "arith", "geo", "harm")}; best = min(rm, key=rm.get)
        return dict(n=int(len(L)), rho=rho, slope=sl, slope_ci95=ci, H1=h1, lono_rmse=rm, best=best, H2="SUPPORTED" if best == "Tc" else "NOT SUPPORTED")

    def h3(var, ckey):
        d = D[D.pre_P_connected & D[f"pre_{var}_connected"] & D[f"post_{var}_connected"]]
        dC = d[f"post_{ckey}"] - d[f"pre_{ckey}"]; dT = d[f"post_{var}_logTc"] - d[f"pre_{var}_logTc"]
        r1, r2 = float(spearmanr(dC, dT)[0]), float(spearmanr(dC, d.local_gain)[0]); r3 = float(spearmanr(dC, d.desc_local_gain_nobh.astype(float))[0])
        return dict(n=int(len(d)), rho_dC_dTc=r1, rho_dC_local=r2, desc_rho_dC_local_nobh=r3, median_dlogC=float(dC.median()), median_dlogTc=float(dT.median()),
                    H3="SUPPORTED" if r1 >= 0.5 and r1 > r2 else "NOT SUPPORTED")
    S = dict(primary=dict(**h12("P", "logCeff"), **{"H3_" + k: v for k, v in h3("P", "logCeff").items()}),
             S1_TL_weights=dict(**h12("S1", "logCeff"), **{"H3_" + k: v for k, v in h3("S1", "logCeff").items()}),
             S2_drained_edge=dict(**h12("P", "S2_logCeff"), **{"H3_" + k: v for k, v in h3("P", "S2_logCeff").items()}),
             S3_cut_1e16=dict(**h12("S3", "logCeff"), **{"H3_" + k: v for k, v in h3("S3", "logCeff").items()}),
             excluded=D[~D.pre_P_connected][["seed", "hs", "source", "target"]].to_dict("records"),
             qc=dict(n_solves=sum(j["qc"]["n_solves"] for j in J), worst_rel_residual=max(j["qc"]["worst_rel_residual"] for j in J),
                     worst_balance=max(j["qc"]["worst_balance"] for j in J), worst_excursion=max(j["qc"]["worst_excursion"] for j in J)))
    json.dump(S, open(fs, "x", encoding="utf-8"), indent=1, default=float); print(json.dumps(S, indent=1, default=float))


if __name__ == "__main__":
    if sys.argv[1] == "stats": stats()
    else:
        for a in sys.argv[1:]: run_seed(int(a))
