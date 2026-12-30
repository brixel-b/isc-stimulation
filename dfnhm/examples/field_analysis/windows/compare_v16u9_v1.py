"""compare_v16u9_v1 (30 Dec 2026; DESCRIPTIVE first look, Bernard 08:49): v16u9 (v16u8 + the inj2p4 S3.1-S3.2 linking fracture,
out/scen_gk9_v29_link) against v16u8 (out/scen_gk9_v28), same calibration, states and features, 9 networks. No re-calibration.
A. QC of every v16u9 record: transient mass balance (all sources, all states: ok flags and max relative error), pre' conditioning
   (max |dev| over intervals), matching convergence of G2 and GK9o2m (converged, max |err|, flags), K9o2 bridges found.
B. Per pair and state (pre; GK9o2m = primary post): response, onset (ton_on), windowed log T, log S, flow dimension n.
   Changes v16u9 - v16u8 for pairs with inj2p4 as source or observer and for all other pairs.
C. Fit to the field (out/windows/pairs.csv): response agreement (pre_class / post_class RESPONDS) and onset misfit
   |log10 t_model - log10 t_field| (pairs responding in both; field onset ton_pre / ton_post), median over networks and pairs;
   windowed log T and log S misfit where both are fitted. Reported for inj2p4 pairs and for all pairs.
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B compare_v16u9_v1.py -> out/compare_v16u9_v1/*"""
import os, json, hashlib, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", ".."))
OUT = os.path.join(EX, "out", "compare_v16u9_v1"); os.makedirs(OUT, exist_ok=True)
F_P, F_Q, F_S = (os.path.join(OUT, f) for f in ("pairs.csv", "qc.csv", "summary.json"))
for f in (F_P, F_Q, F_S): assert not os.path.exists(f), f
SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]; STATES = ["pre", "GK9o2m"]; W = "inj2p4"
D8, D9 = (os.path.join(EX, "out", d, "v16u8") for d in ("scen_gk9_v28", "scen_gk9_v29_link"))
FP = pd.read_csv(os.path.join(EX, "out", "windows", "pairs.csv"), encoding="utf-8").set_index(["source", "obs"])
qrows, prow = [], []
for sd in SEEDS:
    r8 = json.load(open(os.path.join(D8, f"r{sd}.json"), encoding="utf-8")); r9 = json.load(open(os.path.join(D9, f"r{sd}.json"), encoding="utf-8"))
    tq = r9["qc"]["transient"]
    for st, lst in tq.items():
        qrows.append(dict(seed=sd, state=st, n_solves=len(lst), all_ok=all(x["ok"] for x in lst), max_rel_mass_error=max(abs(x["rel_mass_error"]) for x in lst),
                          scheme=";".join(sorted({x["scheme"] for x in lst}))))
    cond = {k: v.get("dev") for k, v in r9["conditioning"].items() if isinstance(v, dict) and v.get("dev") is not None}
    gm = {k: (r9["gm"][k] or {}) for k in ("G2", "GK9o2m")}
    qrows.append(dict(seed=sd, state="conditioning", max_abs_dev=max(abs(x) for x in cond.values()) if cond else None, inj2p4=json.dumps(r9["conditioning"].get(W)),
                      inj2p4_v16u8=json.dumps(r8["conditioning"].get(W))))
    for k, g in gm.items():
        qrows.append(dict(seed=sd, state=f"match_{k}", converged=g.get("converged"), max_abs_err=max((abs(v) for v in (g.get("err") or {}).values()), default=None),
                          flags=json.dumps(g.get("flags")), settings=json.dumps(r9["qc"]["settings"]), link_sha256=r9["qc"].get("link_sha256")))
    for st in STATES:
        s8, s9 = r8["states"][st], r9["states"][st]
        for key in sorted(set(s8) | set(s9)):
            a, b = s8.get(key, {}), s9.get(key, {}); src, obs = key.split(">")
            fp = FP.loc[(src, obs)] if (src, obs) in FP.index else None
            camp = "pre" if st == "pre" else "post"
            rec = dict(seed=sd, state=st, source=src, obs=obs, inj2p4=(W in (src, obs)), resp8=a.get("resp"), resp9=b.get("resp"),
                       ton8=a.get("ton_on"), ton9=b.get("ton_on"), logT8=a.get("logT"), logT9=b.get("logT"), logS8=a.get("logS"), logS9=b.get("logS"), n8=a.get("n"), n9=b.get("n"),
                       field_class=(fp[f"{camp}_class"] if fp is not None else None), field_ton=(fp[f"ton_{camp}"] if fp is not None else None),
                       field_logT=(fp[f"logT_{camp}"] if fp is not None else None), field_logS=(fp[f"logS_{camp}"] if fp is not None else None))
            prow.append(rec)
Q = pd.DataFrame(qrows); Q.to_csv(F_Q, index=False, encoding="utf-8")
P = pd.DataFrame(prow)
for c in ("ton8", "ton9", "field_ton"): P[c] = pd.to_numeric(P[c], errors="coerce").replace([np.inf, -np.inf], np.nan)
for v in ("8", "9"):
    ok = P[f"resp{v}"].fillna(False).astype(bool) & (P.field_class == "RESPONDS") & (P[f"ton{v}"] > 0) & (P.field_ton > 0)
    P[f"onset_misfit{v}"] = np.where(ok, np.abs(np.log10(P[f"ton{v}"].where(ok)) - np.log10(P.field_ton.where(ok))), np.nan)
    P[f"agree{v}"] = np.where(P.field_class.notna(), P[f"resp{v}"].fillna(False).astype(bool) == (P.field_class == "RESPONDS"), np.nan)
    for q in ("logT", "logS"):
        P[f"{q}_misfit{v}"] = np.abs(pd.to_numeric(P[f"{q}{v}"], errors="coerce") - pd.to_numeric(P[f"field_{q}"], errors="coerce"))
P["dlogton"] = np.log10(P.ton9.where(P.ton9 > 0)) - np.log10(P.ton8.where(P.ton8 > 0))
for q in ("logT", "logS", "n"): P[f"d{q}"] = pd.to_numeric(P[f"{q}9"], errors="coerce") - pd.to_numeric(P[f"{q}8"], errors="coerce")
P.to_csv(F_P, index=False, encoding="utf-8")
def med(x): x = pd.to_numeric(x, errors="coerce").dropna(); return dict(n=int(len(x)), median=float(x.median()) if len(x) else None, q25=float(x.quantile(.25)) if len(x) else None, q75=float(x.quantile(.75)) if len(x) else None)
summ = {}
for st in STATES:
    for grp, m in (("inj2p4_pairs", P.inj2p4), ("other_pairs", ~P.inj2p4)):
        U = P[(P.state == st) & m]; Fd = U[U.field_class.notna()]
        summ[f"{st}|{grp}"] = dict(n_pair_networks=int(len(U)), n_with_field=int(len(Fd)),
            responses=dict(v16u8=int(U.resp8.fillna(False).astype(bool).sum()), v16u9=int(U.resp9.fillna(False).astype(bool).sum()),
                           changed=int((U.resp8.fillna(False).astype(bool) != U.resp9.fillna(False).astype(bool)).sum())),
            field_agreement=dict(v16u8=float(pd.to_numeric(Fd.agree8).mean()) if len(Fd) else None, v16u9=float(pd.to_numeric(Fd.agree9).mean()) if len(Fd) else None),
            onset_misfit=dict(v16u8=med(Fd.onset_misfit8), v16u9=med(Fd.onset_misfit9)),
            logT_misfit=dict(v16u8=med(Fd.logT_misfit8), v16u9=med(Fd.logT_misfit9)), logS_misfit=dict(v16u8=med(Fd.logS_misfit8), v16u9=med(Fd.logS_misfit9)),
            change=dict(dlogton=med(U.dlogton), dlogT=med(U.dlogT), dlogS=med(U.dlogS), dn=med(U.dn)))
TQ = Q[Q.state.isin(["pre", "G2", "K9o2", "GK9o2m", "GK9o2"])]
qc_sum = dict(all_transient_ok=bool(TQ.all_ok.all()), max_rel_mass_error=float(TQ.max_rel_mass_error.max()), n_records=int(len(TQ)),
              max_conditioning_dev=float(pd.to_numeric(Q[Q.state == "conditioning"].max_abs_dev).max()),
              matching=Q[Q.state.str.startswith("match_")][["seed", "state", "converged", "max_abs_err", "flags"]].to_dict(orient="records"))
S = dict(kind="DESCRIPTIVE first look (Bernard 30 Dec 08:49): v16u9 vs v16u8, same calibration", qc=qc_sum, summary=summ,
         inputs={p: hashlib.sha256(open(os.path.join(EX, p), "rb").read()).hexdigest() for p in ["out/windows/pairs.csv"] + [f"out/{d}/v16u8/r{sd}.json" for d in ("scen_gk9_v28", "scen_gk9_v29_link") for sd in SEEDS]})
json.dump(S, open(F_S, "x", encoding="utf-8"), indent=1, default=float)
print(json.dumps({"qc": {k: v for k, v in qc_sum.items() if k != "matching"}, "summary": summ}, indent=1, default=float))
