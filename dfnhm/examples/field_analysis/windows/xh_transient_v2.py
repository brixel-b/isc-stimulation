"""xh_transient_v2 (28 Dec 2026, DESCRIPTIVE; Bernard 09:06): xh_transient_v1 extended to every source with field cross-hole tests
(INJ1-1..INJ1-5, INJ2-3, INJ2-4, INJ2-5, PRP1-1, PRP1-2, PRP1-3, PRP2-2 as available in the model runs); definitions unchanged. Also counts,
per source, field pairs with Theis both, model pairs with Theis both (>= 3 networks) and their overlap.
Model: the scenario runs already simulate every field cross-hole test transiently (closed 160 m edge, field rates Qpre/Qpost incl.
INJ1-1 50 -> 200 mL/min, Theis fits inside the field fit windows, onset on rate-normalised pressure): out/scen_gk9_v26/v16u8/r<seed>.json,
states pre (pre') and GK9o (new interval gains + K9o bridges), 9 field-like networks; out/scen_gk9_v25 (old gains) for comparison.
Per pair and network: dlogT, dlogS (Theis), dlogD = dlogT - dlogS, onset dlogD_app = log10(t_on pre / t_on post) (both finite, > 0,
not both <= 20 s). Per pair: median over networks (kept if >= 3 networks), with min-max.
Field: Theis per pair from out/windows/pairs.csv (theis_pre_ok and theis_post_ok, finite logT/logS); onset from out/onset/pairs.csv.
Outputs: out/xh_transient_v1/pairs.csv (pair level), summary.json (per source: pooled medians model vs field, number of pairs,
sign agreement, Spearman rho; v25 vs v26 per-pair max |difference|).
usage (from dfnhm/examples/field_analysis/windows): python3 xh_transient_v2.py"""
import os, json, numpy as np, pandas as pd
from scipy.stats import spearmanr
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); OUT = os.path.join(EX, "out", "xh_transient_v2")
os.makedirs(OUT, exist_ok=True); assert not os.path.exists(os.path.join(OUT, "summary.json"))
SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]; SRC = ["inj1p1", "inj1p2", "inj1p3", "inj1p4", "inj1p5", "inj2p3", "inj2p4", "inj2p5", "prp1p1", "prp1p2", "prp1p3", "prp2p2"]
W = pd.read_csv(os.path.join(EX, "out", "windows", "pairs.csv")); W = W[W.theis_pre_ok.astype(bool) & W.theis_post_ok.astype(bool)]
W = W[np.isfinite(W.logT_pre) & np.isfinite(W.logT_post) & np.isfinite(W.logS_pre) & np.isfinite(W.logS_post)]
FT = {f"{s}>{o}": dict(dT=b - a, dS=d - c) for s, o, a, b, c, d in zip(W.source, W.obs, W.logT_pre, W.logT_post, W.logS_pre, W.logS_post)}
O = pd.read_csv(os.path.join(EX, "out", "onset", "pairs.csv")); O = O[np.isfinite(O.dlog_ton)]; FO = {f"{s}>{o}": float(d) for s, o, d in zip(O.source, O.obs, O.dlog_ton)}
def model(ver):
    rec = {}
    for sd in SEEDS:
        r = json.load(open(os.path.join(EX, "out", f"scen_gk9_{ver}", "v16u8", f"r{sd}.json"))); p0, p1 = r["states"]["pre"], r["states"]["GK9o"]
        for p in p0:
            if p.split(">")[0] not in SRC: continue
            a, b = p0[p], p1.get(p, {}); v = {}
            if "logT" in a and "logT" in b: v.update(dT=b["logT"] - a["logT"], dS=b["logS"] - a["logS"]); v["dD"] = v["dT"] - v["dS"]
            ta, tb = a.get("ton_on"), b.get("ton_on")
            if ta and tb and np.isfinite(ta) and np.isfinite(tb) and ta > 0 and tb > 0 and not (ta <= 20 and tb <= 20): v["on"] = float(np.log10(ta / tb))
            for k, x in v.items(): rec.setdefault((p, k), []).append(x)
    return rec
M6, M5 = model("v26"), model("v25"); rows = []
pairs = sorted({p for p, _ in M6} | {p for p in FT if p.split(">")[0] in SRC} | {p for p in FO if p.split(">")[0] in SRC})
for p in pairs:
    r = dict(pair=p, source=p.split(">")[0], obs=p.split(">")[1])
    for k in ("dT", "dS", "dD", "on"):
        x = M6.get((p, k), []); r[f"m_{k}"] = float(np.median(x)) if len(x) >= 3 else np.nan; r[f"m_{k}_lo"] = float(np.min(x)) if len(x) >= 3 else np.nan
        r[f"m_{k}_hi"] = float(np.max(x)) if len(x) >= 3 else np.nan; r[f"m_{k}_n"] = len(x)
        x5 = M5.get((p, k), []); r[f"m25_{k}"] = float(np.median(x5)) if len(x5) >= 3 else np.nan
    f = FT.get(p); r["f_dT"], r["f_dS"] = (f["dT"], f["dS"]) if f else (np.nan, np.nan); r["f_dD"] = r["f_dT"] - r["f_dS"]; r["f_on"] = FO.get(p, np.nan)
    rows.append(r)
T = pd.DataFrame(rows); T.to_csv(os.path.join(OUT, "pairs.csv"), index=False, encoding="utf-8")
S = {"definitions": __doc__.split("Outputs:")[0], "sources": {}}
for src in SRC + ["all"]:
    U = T if src == "all" else T[T.source == src]; S["sources"][src] = {}
    for k in ("dT", "dS", "dD", "on"):
        V = U[np.isfinite(U[f"m_{k}"]) & np.isfinite(U[f"f_{k}"])]
        S["sources"][src][k] = dict(n=int(len(V)), n_field=int(np.isfinite(U[f"f_{k}"]).sum()), n_model=int(np.isfinite(U[f"m_{k}"]).sum()), model_median=float(V[f"m_{k}"].median()) if len(V) else None, field_median=float(V[f"f_{k}"].median()) if len(V) else None,
                                     sign_agree=int((np.sign(V[f"m_{k}"]) == np.sign(V[f"f_{k}"])).sum()), rho=float(spearmanr(V[f"m_{k}"], V[f"f_{k}"]).correlation) if len(V) >= 4 else None,
                                     v25_v26_max_absdiff=float(np.nanmax(np.abs(U[f"m_{k}"] - U[f"m25_{k}"]))) if np.isfinite(U[f"m_{k}"] - U[f"m25_{k}"]).any() else None)
json.dump(S, open(os.path.join(OUT, "summary.json"), "x"), indent=1)
for src in SRC + ["all"]:
    print(src, {k: {m: (round(v, 3) if isinstance(v, float) else v) for m, v in d.items()} for k, d in S["sources"][src].items()})
